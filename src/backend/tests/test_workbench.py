"""Integration coverage for web workflows and their database/file boundaries."""
import copy
import io
import json
import tempfile
from pathlib import Path
from unittest.mock import patch
from zipfile import ZipFile

from django.core.files.base import ContentFile
from django.test import TestCase, override_settings
from rest_framework.test import APIClient

from backend.models import (
    Recipe, RecipeStirAction, Project, Batch, Target, Method, Reaction,
    ActionSession, StirAction, Product, Reactant, OTProject, OTBatchProtocol, OTScript, OTSession,
)
from backend.management.commands.load_recipe_json import _load_recipe
from backend.recipegenerator.parsers import create_template_from_recipe


class WorkbenchTests(TestCase):
    @classmethod
    def setUpTestData(cls):
        cls.document = json.loads((Path(__file__).parent / "fixtures/amidation_standard.json").read_text())
        cls.document["created_by"] = "Test chemist"
        cls.recipe, _, _ = _load_recipe(cls.document, 1, None)
        cls.project = Project.objects.create(name="Workbench test")
        cls.batch = Batch.objects.create(project_id=cls.project, batchtag="Screen")
        cls.target = Target.objects.create(batch_id=cls.batch, smiles="CC(=O)N", name="target", concentration=10, volume=100, mols=1e-6, mass=0.05)
        cls.method = Method.objects.create(target_id=cls.target, nosteps=1)
        cls.reaction = Reaction.objects.create(method_id=cls.method, reactionclass="Amidation", number=1)

    def setUp(self):
        self.client = APIClient()

    def post(self, url, data):
        response = self.client.post(f"/api/{url}/", data, format="json")
        return response

    def screen(self, rows=None, template=None):
        template = template or create_template_from_recipe("Amidation").to_dict()
        return self.post("screening/preview", {"template": template, "rows": rows or [{"recipe_name": "screen-1"}]})

    def test_recipe_roundtrip_preserves_metadata_and_stir_speed(self):
        RecipeStirAction.objects.filter(session__recipe=self.recipe).update(stirring_speed="vigorous")
        response = self.client.get(f"/api/recipes/{self.recipe.pk}/")
        self.assertEqual(response.status_code, 200)
        document = response.data["document"]
        self.assertEqual(document["created_by"], "Test chemist")
        response = self.post("recipes/import", {"documents": [document], "dry_run": False, "update": True})
        self.assertEqual(response.status_code, 200, response.data)
        created = Recipe.objects.get(pk=response.data["recipes"][0]["id"])
        self.assertEqual(created.version, 2)
        self.assertEqual(created.parent_id, self.recipe.pk)
        self.assertTrue(RecipeStirAction.objects.filter(session__recipe=created, stirring_speed="vigorous").exists())

    def test_import_defaults_to_dry_run_and_never_mutates(self):
        document = {**self.document, "name": "new"}
        before = Recipe.objects.count()
        response = self.post("recipes/import", {"documents": [document]})
        self.assertEqual(response.status_code, 200, response.data)
        self.assertTrue(response.data["dry_run"])
        self.assertEqual(Recipe.objects.count(), before)

    def test_generated_recipe_metadata_and_session_labels_import_without_changing_procedure(self):
        from backend.workbench_serializers import recipe_document

        document = copy.deepcopy(self.document)
        document.update(name="generated-format", template="screen-source", base="Missing class.standard")
        for index, session in enumerate(document["action_sessions"]):
            session["session_number"] = 50 - index * 2
            for number, action in enumerate(session["actions"]):
                action["action_number"] = 100 - number
        source = copy.deepcopy(document)
        before = Recipe.objects.count()
        preview = self.post("recipes/import", {"documents": [document]})
        self.assertEqual(preview.status_code, 200, preview.data)
        self.assertEqual(Recipe.objects.count(), before)
        self.assertTrue(any("provenance" in notice for notice in preview.data["notices"]))
        self.assertTrue(any("list order" in notice for notice in preview.data["notices"]))

        saved = self.post("recipes/import", {"documents": [document], "dry_run": False})
        self.assertEqual(saved.status_code, 200, saved.data)
        recipe = Recipe.objects.get(pk=saved.data["recipes"][0]["id"])
        self.assertIsNone(recipe.parent_id)  # base is metadata, not inheritance.
        self.assertEqual(list(recipe.action_sessions.values_list("session_number", flat=True)),
                         list(range(1, len(document["action_sessions"]) + 1)))
        exported = self.client.get(f"/api/recipes/{recipe.pk}/").data["document"]
        self.assertNotIn("template", exported)
        self.assertNotIn("base", exported)
        exported["name"] = self.recipe.name
        self.assertEqual(exported, recipe_document(self.recipe))
        self.assertEqual(document, source)

    def test_generated_recipe_compatibility_still_rejects_unknown_fields(self):
        for nested in [False, True]:
            with self.subTest(nested=nested):
                document = copy.deepcopy(self.document)
                document.update(template="screen", base="Amidation.standard")
                if nested:
                    document["action_sessions"][0].update(session_number=1, session_numbr=1)
                else:
                    document["templat"] = "misspelt"
                response = self.post("recipes/import", {"documents": [document], "update": True})
                self.assertEqual(response.status_code, 400)
                self.assertEqual(Recipe.objects.count(), 1)

    def test_generated_recipe_metadata_and_labels_are_validated(self):
        for key, value in [("template", {}), ("base", []), ("session_number", 0), ("session_number", "later")]:
            with self.subTest(key=key, value=value):
                document = copy.deepcopy(self.document)
                if key == "session_number":
                    document["action_sessions"][0][key] = value
                else:
                    document[key] = value
                response = self.post("recipes/import", {"documents": [document], "update": True})
                self.assertEqual(response.status_code, 400)
                self.assertEqual(Recipe.objects.count(), 1)

    def test_existing_legacy_time_units_roundtrip_without_rewriting_source_versions(self):
        for legacy, expected in [("seconds", "s"), ("minutes", "m"), ("hours", "h")]:
            with self.subTest(unit=legacy):
                source = RecipeStirAction.objects.filter(session__recipe=self.recipe)
                source.update(duration=1.5, duration_unit=legacy)
                response = self.client.get(f"/api/recipes/{self.recipe.pk}/")
                self.assertEqual(response.status_code, 200)
                document = response.data["document"]
                stirs = [action for session in document["action_sessions"] for action in session["actions"] if action["type"] == "stir"]
                self.assertTrue(stirs)
                self.assertTrue(all(action["duration_unit"] == expected and action["duration"] == 1.5 for action in stirs))
                preview = self.post("recipes/import", {"documents": [document], "update": True})
                self.assertEqual(preview.status_code, 200, preview.data)
                self.assertTrue(all(unit == legacy for unit in source.values_list("duration_unit", flat=True)))
                self.assertEqual(Recipe.objects.count(), 1)

    def test_json_import_accepts_legacy_time_names_but_rejects_unknown_units(self):
        for index, (legacy, expected) in enumerate([(" SECONDS ", "s"), ("min", "m"), ("Hours", "h")]):
            document = copy.deepcopy(self.document)
            document["name"] = f"legacy-unit-{index}"
            for session in document["action_sessions"]:
                for action in session["actions"]:
                    if action["type"] == "stir":
                        action.update(duration=1.5, duration_unit=legacy)
            result = self.post("recipes/import", {"documents": [document], "dry_run": False})
            self.assertEqual(result.status_code, 200, result.data)
            saved = RecipeStirAction.objects.filter(session__recipe_id=result.data["recipes"][0]["id"])
            self.assertTrue(all(action.duration == 1.5 and action.duration_unit == expected for action in saved))
        document["action_sessions"][2]["actions"][0]["duration_unit"] = "days"
        self.assertEqual(self.post("recipes/import", {"documents": [document], "update": True}).status_code, 400)

    def test_screens_from_legacy_bases_keep_duration_values_and_canonical_units(self):
        for legacy, expected in [("seconds", "s"), ("minutes", "m"), ("hours", "h")]:
            with self.subTest(unit=legacy):
                RecipeStirAction.objects.filter(session__recipe=self.recipe).update(duration=1.5, duration_unit=legacy)
                template = create_template_from_recipe("Amidation").to_dict()
                variable = next(key for key, value in template["variables"].items() if value["path"] == "duration")
                preview = self.screen([{"recipe_name": f"legacy-{legacy}", variable: 2.5}], template)
                self.assertEqual(preview.status_code, 200, preview.data)
                stirs = [action for session in preview.data["documents"][0]["action_sessions"] for action in session["actions"] if action["type"] == "stir"]
                self.assertEqual([action["duration"] for action in stirs], [2.5, 1.5])
                self.assertTrue(all(action["duration_unit"] == expected for action in stirs))
                saved = self.post("screening/save", {"preview_token": preview.data["preview_token"]})
                self.assertEqual(saved.status_code, 200, saved.data)
                actions = RecipeStirAction.objects.filter(session__recipe_id=saved.data["recipes"][0]["id"])
                self.assertTrue(all(action.duration_unit == expected for action in actions))
                self.assertTrue(RecipeStirAction.objects.filter(session__recipe=self.recipe, duration_unit=legacy).exists())

    def test_screen_time_unit_variables_accept_legacy_names(self):
        template = create_template_from_recipe("Amidation").to_dict()
        action_id = next(value["action_id"] for value in template["variables"].values() if value["path"] == "duration")
        template["variables"]["time_unit"] = {"action_id": action_id, "path": "duration_unit"}
        result = self.screen([{"recipe_name": "minutes-screen", "time_unit": "minutes"}], template)
        self.assertEqual(result.status_code, 200, result.data)
        self.assertEqual(result.data["documents"][0]["action_sessions"][2]["actions"][0]["duration_unit"], "m")

    def test_legacy_and_json_loaders_store_canonical_time_units(self):
        from backend.management.commands.ingest_recipes import _ingest_one_recipe
        from backend.recipebuilder.encodedrecipes import encoded_recipes
        legacy_class = encoded_recipes["Amidation"]
        recipe, _, _ = _ingest_one_recipe("Imported legacy amidation", "standard", legacy_class["recipes"]["standard"], legacy_class["intramolecular"])
        stirs = RecipeStirAction.objects.filter(session__recipe=recipe)
        self.assertTrue(stirs.exists())
        self.assertEqual(set(stirs.values_list("duration_unit", flat=True)), {"h"})
        document = copy.deepcopy(self.document)
        document["name"] = "json-loader-hours"
        document["action_sessions"][2]["actions"][0].update(duration=1.5, duration_unit="hours")
        recipe, _, _ = _load_recipe(document, 1, None)
        stir = RecipeStirAction.objects.get(session__recipe=recipe, session__session_number=3)
        self.assertEqual((stir.duration, stir.duration_unit), (1.5, "h"))

    def test_live_depiction_keeps_complex_query_constraints_in_legend(self):
        response = self.post("chemistry/depict", {"kind": "reaction", "structures": self.document["reaction_smarts"]})
        drawing = response.data["drawings"][0]
        nitrogen = next(entry for entry in drawing["legend"] if "#7" in entry["smarts"])
        self.assertIn("H count 1, 2, 3", nitrogen["description"])
        self.assertIn("class='note'", drawing["svg"])

    def test_import_existing_requires_explicit_versioning(self):
        response = self.post("recipes/import", {"documents": [self.document], "dry_run": False})
        self.assertEqual(response.status_code, 409)
        self.assertEqual(Recipe.objects.count(), 1)

    def test_import_is_atomic_for_invalid_later_document(self):
        invalid = copy.deepcopy(self.document)
        invalid["action_sessions"][0]["actions"][0]["amount"] = "invalid"
        response = self.post("recipes/import", {"documents": [{**self.document, "name": "valid"}, invalid], "dry_run": False})
        self.assertEqual(response.status_code, 400)
        self.assertEqual(Recipe.objects.count(), 1)

    def test_invalid_nested_documents_are_client_errors(self):
        for bad in [[], None, {"foo": 2}, {**self.document, "action_sessions": [1]}]:
            with self.subTest(bad=bad):
                response = self.post("recipes/import", {"documents": [bad]})
                self.assertEqual(response.status_code, 400)

    def test_invalid_actions_rejected(self):
        for changes in [{"amount": -1}, {"quantity_unit": "litres"}, {"from_plate_role_index": 0}, {"unknown": 1}]:
            doc = copy.deepcopy(self.document)
            doc["action_sessions"][0]["actions"][0].update(changes)
            response = self.post("recipes/import", {"documents": [doc], "update": True})
            self.assertEqual(response.status_code, 400, response.data)

    def test_import_rejects_duplicate_identity(self):
        response = self.post("recipes/import", {"documents": [self.document, self.document], "update": True})
        self.assertEqual(response.status_code, 400)

    def test_recipe_versions_are_read_only(self):
        self.assertEqual(self.client.patch(f"/api/recipes/{self.recipe.pk}/", {"name": "changed"}).status_code, 405)
        self.assertEqual(self.client.delete(f"/api/recipes/{self.recipe.pk}/").status_code, 405)

    def test_screen_auto_template_has_unique_action_locations(self):
        template = create_template_from_recipe("Amidation")
        count = sum(session.add_actions.count() + session.stir_actions.count() + session.extract_actions.count() + session.mix_actions.count() for session in self.recipe.action_sessions.all())
        self.assertEqual(len(template.action_ids), count)

    def test_live_depictions_draw_reaction_and_materials_without_writing(self):
        before = Recipe.objects.count()
        for kind, structures in [
            ("reaction", self.document["reaction_smarts"]),
            ("smarts", ["[#6:1](=[#8:2])-[#8]", "[N;H1,H2]"]),
            ("smiles", ["CCO", "c1ccccc1"]),
        ]:
            with self.subTest(kind=kind):
                response = self.post("chemistry/depict", {"kind": kind, "structures": structures})
                self.assertEqual(response.status_code, 200, response.data)
                self.assertEqual(len(response.data["drawings"]), len(structures))
                for drawing in response.data["drawings"]:
                    self.assertIn("<svg", drawing["svg"])
                    self.assertIn("</svg>", drawing["svg"])
        self.assertEqual(Recipe.objects.count(), before)

    def test_live_depictions_isolate_invalid_lines_and_limit_input(self):
        response = self.post("chemistry/depict", {"kind": "reaction", "structures": ["[bad", self.document["reaction_smarts"][0]]})
        self.assertEqual(response.status_code, 200)
        self.assertIn("error", response.data["drawings"][0])
        self.assertIn("svg", response.data["drawings"][1])
        for body in [{"kind": "unknown", "structures": ["CCO"]},
                     {"kind": "smiles", "structures": []},
                     {"kind": "smarts", "structures": ["C"] * 21},
                     {"kind": "smarts", "structures": ["C" * 10001]}]:
            with self.subTest(body=str(body)[:80]):
                self.assertEqual(self.post("chemistry/depict", body).status_code, 400)

    def test_project_schemes_draw_molecules_with_implicit_hydrogens_without_media(self):
        from rdkit.Chem import rdChemReactions
        from backend.depictions import depict_structure

        # Inspect the actual molecules passed through the API's real parser.
        # Exact SVG coordinates can vary with RDKit's reaction-layout metadata.
        parse = rdChemReactions.ReactionFromSmarts
        reactions = []

        def capture(*args, **kwargs):
            reaction = parse(*args, **kwargs)
            reactions.append(reaction)
            return reaction

        depict_structure.cache_clear()
        with tempfile.TemporaryDirectory() as media, override_settings(MEDIA_ROOT=media), \
                patch("backend.depictions.rdChemReactions.ReactionFromSmarts", side_effect=capture):
            response = self.post("chemistry/depict", {
                "kind": "reaction-smiles", "structures": ["CC(=O)O.CN>>CNC(C)=O"],
            })
            self.assertEqual(response.status_code, 200, response.data)
            drawing = response.data["drawings"][0]
            self.assertIn("<svg", drawing["svg"])
            self.assertEqual(drawing["legend"], [])
            self.assertEqual(list(Path(media).rglob("*")), [])
        reaction = reactions[0]
        acid = reaction.GetReactantTemplate(0)
        amine = reaction.GetReactantTemplate(1)
        product = reaction.GetProductTemplate(0)
        for molecule in [acid, amine, product]:
            molecule.UpdatePropertyCache(strict=False)
            self.assertTrue(all(not atom.HasQuery() for atom in molecule.GetAtoms()))
        self.assertEqual(acid.GetAtomWithIdx(3).GetTotalNumHs(), 1)
        self.assertEqual(amine.GetAtomWithIdx(1).GetTotalNumHs(), 2)
        self.assertEqual(product.GetAtomWithIdx(1).GetTotalNumHs(), 1)

    def test_project_scheme_errors_are_isolated_from_valid_reactions(self):
        response = self.post("chemistry/depict", {
            "kind": "reaction-smiles", "thumbnail": True,
            "structures": ["[bad", "CCO>>", "CCO>>CC=O"],
        })
        self.assertEqual(response.status_code, 200, response.data)
        drawings = response.data["drawings"]
        self.assertIn("error", drawings[0])
        self.assertIn("error", drawings[1])
        self.assertIn("<svg", drawings[2]["svg"])
        self.assertEqual(drawings[2]["legend"], [])

    def test_live_depictions_reject_oversized_molecules(self):
        response = self.post("chemistry/depict", {"kind": "smarts", "structures": ["C" * 1001]})
        self.assertIn("error", response.data["drawings"][0])

    def test_material_thumbnails_have_their_own_size_without_changing_full_previews(self):
        for kind, text in [("smiles", "CCN"), ("smarts", "[#7;H1,H2]")]:
            with self.subTest(kind=kind):
                thumbnail = self.post("chemistry/depict", {"kind": kind, "structures": [text], "thumbnail": True})
                full = self.post("chemistry/depict", {"kind": kind, "structures": [text]})
                self.assertEqual(thumbnail.status_code, 200)
                self.assertIn("viewBox='0 0 240 140'", thumbnail.data["drawings"][0]["svg"])
                self.assertIn("viewBox='0 0 600 180'", full.data["drawings"][0]["svg"])

    def test_visual_screen_numeric_and_text_overrides_preserve_other_conditions(self):
        template = create_template_from_recipe("Amidation").to_dict()
        template["variables"]["solvent_choice"] = {"action_id": "add_reactant_1", "path": "solvent"}
        response = self.screen([
            {"recipe_name": f"visual-{index}", "add_reactant_1_equiv": equivalent, "solvent_choice": solvent}
            for index, (equivalent, solvent) in enumerate([(1, "DMF"), (1.5, "MeCN"), (3, "DMSO")])
        ], template)
        self.assertEqual(response.status_code, 200, response.data)
        for doc, equivalent, solvent in zip(response.data["documents"], [1, 1.5, 3], ["DMF", "MeCN", "DMSO"]):
            action = doc["action_sessions"][0]["actions"][0]
            self.assertEqual(action["amount"], equivalent)
            self.assertEqual(action["solvent"], solvent)
            self.assertEqual(action["quantity_unit"], self.document["action_sessions"][0]["actions"][0]["quantity_unit"])
        self.assertEqual(Recipe.objects.count(), 1)

    def test_screen_preview_does_not_write(self):
        response = self.screen()
        self.assertEqual(response.status_code, 200, response.data)
        self.assertEqual(Recipe.objects.count(), 1)
        self.assertTrue(response.data["preview_token"])

    def test_screen_saves_exact_preview_even_if_base_changes(self):
        response = self.screen([{"recipe_name": "screen-1", "add_reactant_1_equiv": 2}])
        self.assertEqual(response.status_code, 200, response.data)
        preview_doc = response.data["documents"][0]
        _load_recipe(self.document, 2, self.recipe)
        result = self.post("screening/save", {"preview_token": response.data["preview_token"], "created_by": "Alice"})
        self.assertEqual(result.status_code, 200, result.data)
        saved = Recipe.objects.get(pk=result.data["recipes"][0]["id"])
        self.assertEqual(saved.parent_id, self.recipe.pk)
        self.assertEqual(saved.created_by, "Alice")
        self.assertEqual(saved.action_sessions.first().add_actions.first().equivalents, preview_doc["action_sessions"][0]["actions"][0]["amount"])

    def test_screen_exclusions(self):
        response = self.screen([{"recipe_name": "one"}, {"recipe_name": "two"}])
        result = self.post("screening/save", {"preview_token": response.data["preview_token"], "exclude": [0]})
        self.assertEqual(result.status_code, 200, result.data)
        self.assertEqual([recipe["name"] for recipe in result.data["recipes"]], ["two"])
        self.assertFalse(Recipe.objects.filter(name="one").exists())

    def test_screen_rejects_forged_token(self):
        self.assertEqual(self.post("screening/save", {"preview_token": "forged"}).status_code, 400)

    def test_screen_rejects_expired_preview(self):
        import time
        preview = self.screen().data
        with patch("django.core.signing.time.time", return_value=time.time() + 3601):
            response = self.post("screening/save", {"preview_token": preview["preview_token"]})
        self.assertEqual(response.status_code, 400)

    def test_invalid_chemical_patterns_are_rejected(self):
        doc = copy.deepcopy(self.document)
        doc["reaction_smarts"] = ["[not-a-reaction"]
        self.assertEqual(self.post("recipes/import", {"documents": [doc], "update": True}).status_code, 400)

    def test_invalid_excel_is_a_client_error(self):
        from django.core.files.uploadedfile import SimpleUploadedFile
        response = self.client.post("/api/screening/preview/", {
            "template": json.dumps(create_template_from_recipe("Amidation").to_dict()),
            "design_file": SimpleUploadedFile("bad.xlsx", b"invalid excel"),
        }, format="multipart")
        self.assertEqual(response.status_code, 400)

    def test_screen_rejects_missing_duplicate_and_empty_names(self):
        for rows in [[{"bad": 1}], [{"recipe_name": ""}], [{"recipe_name": "same"}, {"recipe_name": "same"}]]:
            self.assertEqual(self.screen(rows).status_code, 400)

    def test_screen_warns_for_unknown_columns(self):
        response = self.screen([{"recipe_name": "one", "typo": 12}])
        self.assertEqual(response.status_code, 200, response.data)
        self.assertIn("typo", response.data["warnings"][0])

    def test_csv_and_excel_design_uploads(self):
        import pandas as pd
        from django.core.files.uploadedfile import SimpleUploadedFile
        template = create_template_from_recipe("Amidation").to_dict()
        excel = io.BytesIO()
        pd.DataFrame([{"recipe_name": "excel-one"}]).to_excel(excel, index=False)
        for name, content in [("design.csv", b"recipe_name\ncsv-one\n"), ("design.xlsx", excel.getvalue())]:
            file = SimpleUploadedFile(name, content)
            response = self.client.post("/api/screening/preview/", {"template": json.dumps(template), "design_file": file}, format="multipart")
            self.assertEqual(response.status_code, 200, response.data)

    def test_reordering_preserves_unmapped_actions_and_variable_identity(self):
        template = {"name": "test", "base": "Amidation.standard", "action_ids": {
            "acid": {"session": 1, "actionnumber": 1}, "reagent": {"session": 1, "actionnumber": 2}},
            "session_ids": {"reaction": 1}, "variables": {"acid_equiv": {"action_id": "acid", "path": "equivalents"}},
            "order_presets": {"reverse": {"action_orders": {"reaction": ["reagent", "acid"]}}}}
        response = self.screen([{"recipe_name": "reordered", "acid_equiv": 7, "order_preset": "reverse", "reaction_action_order": "acid,reagent"}], template)
        self.assertEqual(response.status_code, 200, response.data)
        actions = response.data["documents"][0]["action_sessions"][0]["actions"]
        self.assertEqual(len(actions), 6)
        self.assertEqual(actions[0]["material_smarts"], self.document["action_sessions"][0]["actions"][0]["material_smarts"])
        self.assertEqual(actions[0]["amount"], 7)
        self.assertEqual(actions[1]["amount"], 1.2)

    def test_batch_empty_and_nonempty_summary(self):
        for batch in [self.batch, Batch.objects.create(project_id=self.project, batchtag="empty")]:
            self.assertEqual(self.client.get(f"/api/batches/{batch.pk}/workbench/").status_code, 200)

    def test_batch_scale_recalculates_and_clears_actions(self):
        ActionSession.objects.create(reaction_id=self.reaction, sessionnumber=1, type="reaction")
        response = self.post(f"batches/{self.batch.pk}/configure", {"operation": "scale", "concentration": 20, "volume": 200})
        self.assertEqual(response.status_code, 200, response.data)
        self.target.refresh_from_db()
        self.assertEqual(self.target.concentration, 20)
        self.assertEqual(self.target.volume, 200)
        self.assertFalse(ActionSession.objects.filter(reaction_id=self.reaction).exists())

    def test_batch_change_rejects_existing_protocols(self):
        otproject = OTProject.objects.create(project_id=self.project, name="Protocol")
        OTBatchProtocol.objects.create(otproject_id=otproject, batch_id=self.batch, celery_taskid="test")
        response = self.post(f"batches/{self.batch.pk}/configure", {"operation": "reset_actions"})
        self.assertEqual(response.status_code, 409)

    def test_batch_recipe_switch_and_class_validation(self):
        alternate, _, _ = _load_recipe({**self.document, "name": "alternative"}, 1, self.recipe)
        response = self.post(f"batches/{self.batch.pk}/configure", {"operation": "recipe", "recipe_id": alternate.pk, "reaction_class": "Amidation", "current_recipe": "standard"})
        self.assertEqual(response.status_code, 200, response.data)
        self.reaction.refresh_from_db()
        self.assertEqual(self.reaction.recipe, "alternative")
        response = self.post(f"batches/{self.batch.pk}/configure", {"operation": "recipe", "recipe_id": alternate.pk, "reaction_class": "Wrong", "current_recipe": "standard"})
        self.assertEqual(response.status_code, 400)

    def test_batch_rejects_invalid_scale(self):
        for payload in [{"operation": "scale"}, {"operation": "scale", "concentration": 0, "volume": 100}]:
            self.assertEqual(self.post(f"batches/{self.batch.pk}/configure", payload).status_code, 400)

    def test_structure_processing_reports_rows_and_salts(self):
        response = self.post("chemistry/properties", {"smiles": ["CCO.[Na+]", "invalid"], "desalt": True, "smarts": "[#8]"})
        self.assertEqual(response.status_code, 200, response.data)
        self.assertEqual(response.data[0]["smiles"], "CCO")
        self.assertTrue(response.data[0]["matches_smarts"])
        self.assertEqual(response.data[0]["removed_fragments"], ["[Na+]"])
        self.assertIn("error", response.data[1])

    @patch("backend.createmodels.MCuleAPI")
    def test_calculate_real_actions_before_generating_protocols(self, _api):
        Product.objects.create(reaction_id=self.reaction, smiles="CC(=O)NC")
        Reactant.objects.create(reaction_id=self.reaction, smiles="CC(=O)O")
        Reactant.objects.create(reaction_id=self.reaction, smiles="CN")
        response = self.post(f"reactions/{self.reaction.pk}/calculate", {})
        self.assertEqual(response.status_code, 200, response.data)
        self.assertEqual(self.reaction.actionsessions.count(), 6)
        self.assertTrue(StirAction.objects.filter(reaction_id=self.reaction).exists())
        self.assertEqual(self.post(f"reactions/{self.reaction.pk}/calculate", {}).status_code, 409)

    def test_runtime_edits_are_scoped_validated_and_preserve_identity(self):
        session = ActionSession.objects.create(reaction_id=self.reaction, sessionnumber=1, type="stir")
        stir = StirAction.objects.create(reaction_id=self.reaction, actionsession_id=session, number=1, duration=1, temperature=25)
        url = f"/api/reactions/{self.reaction.pk}/procedure/"
        response = self.client.get(url)
        fields = next(item["fields"] for item in response.data if item["key"] == "stir")
        self.assertTrue(any(field["key"] == "durationunit" and field["choices"] for field in fields))
        response = self.client.patch(url, {"resource": "stir", "id": stir.pk, "values": {"temperature": -10}}, format="json")
        self.assertEqual(response.status_code, 200, response.data)
        stir.refresh_from_db()
        self.assertEqual(stir.temperature, -10)
        for values in [{"number": 3}, {"reaction_id": 123}, {"duration": -1}, {"durationunit": "days"}]:
            response = self.client.patch(url, {"resource": "stir", "id": stir.pk, "values": values}, format="json")
            self.assertEqual(response.status_code, 400, response.data)
        other = Reaction.objects.create(method_id=self.method, reactionclass="Amidation", number=2)
        response = self.client.patch(f"/api/reactions/{other.pk}/procedure/", {"resource": "stir", "id": stir.pk, "values": {"temperature": 40}}, format="json")
        self.assertEqual(response.status_code, 404)
        otproject = OTProject.objects.create(project_id=self.project, name="Protocol")
        OTBatchProtocol.objects.create(otproject_id=otproject, batch_id=self.batch, celery_taskid="test")
        response = self.client.patch(url, {"resource": "stir", "id": stir.pk, "values": {"temperature": 40}}, format="json")
        self.assertEqual(response.status_code, 409)

    def test_generation_fills_missing_reactions_and_preserves_existing_actions(self):
        from backend.tasks.ot_protocol import create_ot_script
        self.method.otchem = True
        self.method.save()
        ActionSession.objects.create(reaction_id=self.reaction, sessionnumber=1, type="reaction")
        missing = Reaction.objects.create(method_id=self.method, reactionclass="Amidation", number=2)
        with patch("backend.tasks.ot_protocol.CreateEncodedActionModels") as calculate, \
                patch("backend.tasks.ot_protocol._process_reaction_step_sessions"), \
                patch("backend.tasks.ot_protocol.ZipOTBatchProtocol") as zip_protocol:
            zip_protocol.return_value.errors = []
            create_ot_script.apply(kwargs={"batchids": [self.batch.pk], "protocol_name": "Partial"}).get()
        self.assertEqual(calculate.call_count, 1)
        self.assertEqual(calculate.call_args.kwargs["reaction_id"], missing.pk)
        self.assertEqual(self.reaction.actionsessions.count(), 1)

    def test_zip_visualizations_belong_to_selected_protocol(self):
        from backend.tasks.ot_protocol import ZipOTBatchProtocol
        with tempfile.TemporaryDirectory() as directory:
            otproject = OTProject.objects.create(project_id=self.project, name="Protocol")
            protocol = OTBatchProtocol.objects.create(otproject_id=otproject, batch_id=self.batch, celery_taskid="test")
            session = OTSession.objects.create(otbatchprotocol_id=protocol, reactionstep=1)
            OTScript.objects.create(otsession_id=session, otscript="otscripts/owned.py")
            folder = Path(directory) / "session_visualizations"
            folder.mkdir()
            (folder / "owned-session.html").write_text("owned")
            (folder / "other-session.html").write_text("other")
            writer = ZipOTBatchProtocol.__new__(ZipOTBatchProtocol)
            writer.mediaroot = directory
            writer.otbatchprotocolobj = protocol
            content = io.BytesIO()
            with ZipFile(content, "w") as archive:
                writer._add_session_visualizations(archive)
            with ZipFile(content) as archive:
                self.assertEqual(archive.namelist(), ["sessionvisualizations/owned-session.html"])

    def test_structure_processing_rejects_invalid_pattern(self):
        self.assertEqual(self.post("chemistry/properties", {"smiles": ["CCO"], "smarts": "[bad"}).status_code, 400)

    def test_combinations_predicts_amide(self):
        response = self.post("chemistry/combinations", {"recipe_id": self.recipe.pk, "reactants_1": ["CC(=O)O"], "reactants_2": ["CN"]})
        self.assertEqual(response.status_code, 200, response.data)
        self.assertTrue(response.data[0]["product_SMILES"])

    def test_archive_access_is_limited_to_selected_protocol(self):
        with tempfile.TemporaryDirectory() as directory, override_settings(MEDIA_ROOT=directory):
            otproject = OTProject.objects.create(project_id=self.project, name="Protocol")
            protocol = OTBatchProtocol.objects.create(otproject_id=otproject, batch_id=self.batch, celery_taskid="test")
            content = io.BytesIO()
            with ZipFile(content, "w") as archive:
                archive.writestr("sessionvisualizations/test.html", "<html>Test</html>")
                archive.writestr("scripts/run.py", "print('test')")
            protocol.zipfile.save("test.zip", ContentFile(content.getvalue()))
            base = f"/api/otbatchprotocols/{protocol.pk}"
            response = self.client.get(f"{base}/artifacts/")
            self.assertEqual(len(response.data["files"]), 2)
            response = self.client.get(f"{base}/artifact/", {"name": "sessionvisualizations/test.html"})
            self.assertEqual(response.status_code, 200)
            self.assertEqual(response["Content-Security-Policy"], "sandbox allow-scripts; frame-ancestors 'self'")
            self.assertEqual(response["X-Frame-Options"], "SAMEORIGIN")
            self.assertEqual(self.client.get(f"{base}/artifact/", {"name": "../../settings.py"}).status_code, 400)

    def test_cleanup_only_removes_listed_orphans(self):
        empty = OTProject.objects.create(project_id=self.project, name="empty")
        preserved = OTProject.objects.create(project_id=self.project, name="preserved")
        active = OTProject.objects.create(project_id=self.project, name="active")
        OTBatchProtocol.objects.create(otproject_id=active, batch_id=self.batch, celery_taskid="test")
        result = self.post("maintenance/orphan-protocols", {"ids": [empty.pk, active.pk]})
        self.assertEqual(result.status_code, 200)
        self.assertFalse(OTProject.objects.filter(pk=empty.pk).exists())
        self.assertEqual(OTProject.objects.filter(pk__in=[preserved.pk, active.pk]).count(), 2)

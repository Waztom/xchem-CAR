"""Reaction editing changes the intended chemistry scope and preserves archives."""
import copy
import json
from pathlib import Path

from django.test import TestCase
from rest_framework.test import APIClient

from backend.management.commands.load_recipe_json import _load_recipe
from backend.models import ActionSession, Batch, Method, OTBatchProtocol, OTProject, Product, Project, Reactant, Reaction, Target


class ProjectEditorTests(TestCase):
    @classmethod
    def setUpTestData(cls):
        cls.document = json.loads((Path(__file__).parent / "fixtures/amidation_standard.json").read_text())
        cls.recipe, _, _ = _load_recipe(cls.document, 1, None)
        cls.project = Project.objects.create(name="Project editor")
        cls.batch = Batch.objects.create(project_id=cls.project, batchtag="Batch")
        cls.target = Target.objects.create(batch_id=cls.batch, smiles="CC(=O)N", name="Target A", concentration=10, volume=100, mols=1e-6, mass=0.05)
        cls.other_target = Target.objects.create(batch_id=cls.batch, smiles="CC(=O)N", name="Target B", concentration=10, volume=100, mols=1e-6, mass=0.05)
        cls.method = Method.objects.create(target_id=cls.target, nosteps=2)
        cls.other_method = Method.objects.create(target_id=cls.other_target, nosteps=1)
        cls.reaction = Reaction.objects.create(method_id=cls.method, reactionclass="Amidation", number=1)
        cls.second = Reaction.objects.create(method_id=cls.method, reactionclass="Amidation", number=2)
        cls.other = Reaction.objects.create(method_id=cls.other_method, reactionclass="Amidation", number=1)
        Product.objects.create(reaction_id=cls.reaction, smiles="CC(=O)N")
        Reactant.objects.create(reaction_id=cls.reaction, smiles="CC(=O)O")
        Reactant.objects.create(reaction_id=cls.reaction, smiles="N")

    def setUp(self):
        self.client = APIClient()
        self.url = f"/api/reactions/{self.reaction.pk}/settings/"
        for reaction in [self.reaction, self.second, self.other]:
            ActionSession.objects.create(reaction_id=reaction, type="reaction", sessionnumber=1)

    def patch(self, values):
        return self.client.patch(self.url, values, format="json")

    def generated(self):
        project = OTProject.objects.create(project_id=self.project, name="Existing")
        return OTBatchProtocol.objects.create(otproject_id=project, batch_id=self.batch, celery_taskid="existing", equipment_configuration={"revision": 7})

    def alternate(self, **changes):
        document = {**copy.deepcopy(self.document), "name": "alternative", **changes}
        return _load_recipe(document, 1, self.recipe)[0]

    def test_inspection_includes_scale_structures_recipe_and_control(self):
        response = self.client.get(self.url)
        self.assertEqual(response.status_code, 200, response.data)
        self.assertEqual(response.data["target"]["id"], self.target.pk)
        self.assertEqual(response.data["recipe"]["id"], self.recipe.pk)
        self.assertEqual(response.data["products"], ["CC(=O)N"])
        self.assertFalse(response.data["is_control"])

    def test_control_only_edit_preserves_calculated_actions_and_generated_snapshot(self):
        protocol = self.generated()
        response = self.patch({"is_control": True})
        self.assertEqual(response.status_code, 200, response.data)
        self.reaction.refresh_from_db()
        protocol.refresh_from_db()
        self.assertTrue(self.reaction.is_control)
        self.assertEqual(ActionSession.objects.count(), 3)
        self.assertEqual(protocol.equipment_configuration, {"revision": 7})
        self.assertEqual(self.reaction.recipe, "standard")

    def test_scale_change_updates_only_target_and_clears_its_whole_pathway(self):
        response = self.patch({"concentration": 20, "volume": 125.5})
        self.assertEqual(response.status_code, 200, response.data)
        self.target.refresh_from_db()
        self.other_target.refresh_from_db()
        self.assertAlmostEqual(self.target.mols, 20e-3 * 125.5e-6)
        self.assertGreater(self.target.mass, 0)
        self.assertEqual(self.other_target.volume, 100)
        self.assertFalse(ActionSession.objects.filter(reaction_id__method_id=self.method).exists())
        self.assertTrue(ActionSession.objects.filter(reaction_id=self.other).exists())

    def test_recipe_change_only_assigns_selected_reaction_and_invalidates_its_method(self):
        recipe = self.alternate()
        response = self.patch({"recipe_id": recipe.pk})
        self.assertEqual(response.status_code, 200, response.data)
        self.reaction.refresh_from_db()
        self.second.refresh_from_db()
        self.assertEqual(self.reaction.recipe, "alternative")
        self.assertEqual(self.second.recipe, "standard")
        self.assertEqual(ActionSession.objects.count(), 1)

    def test_chemistry_locked_after_generation_and_mixed_edit_is_atomic(self):
        self.generated()
        response = self.patch({"volume": 200, "is_control": True})
        self.assertEqual(response.status_code, 409)
        self.reaction.refresh_from_db()
        self.target.refresh_from_db()
        self.assertFalse(self.reaction.is_control)
        self.assertEqual(self.target.volume, 100)
        self.assertEqual(ActionSession.objects.count(), 3)

    def test_invalid_fields_and_nonpositive_scale_are_rejected_without_writes(self):
        for payload in [{"volume": 0}, {"concentration": -1}, {"smiles": "C"}, {"image": "x"}, {}, {"reaction_class": "Other"}]:
            with self.subTest(payload=payload):
                self.assertEqual(self.patch(payload).status_code, 400)
        self.assertEqual(ActionSession.objects.count(), 3)

    def test_old_recipe_version_and_class_mismatch_are_rejected(self):
        _load_recipe(copy.deepcopy(self.document), 2, self.recipe)
        self.assertEqual(self.patch({"recipe_id": self.recipe.pk}).status_code, 400)
        recipe = self.alternate(reaction_class="Other")
        self.assertEqual(self.patch({"recipe_id": recipe.pk}).status_code, 400)
        self.assertEqual(ActionSession.objects.count(), 3)

    def test_nonfinite_and_overflowing_scales_are_rejected_atomically(self):
        for payload in ['{"volume": 1e309}', '{"volume": 1e308, "concentration": 1e308}']:
            response = self.client.generic("PATCH", self.url, payload, content_type="application/json")
            self.assertEqual(response.status_code, 400, response.data)
        self.target.refresh_from_db()
        self.assertEqual(self.target.volume, 100)
        self.assertEqual(ActionSession.objects.count(), 3)

    def test_class_change_requires_matching_existing_transformation(self):
        recipe = self.alternate(reaction_class="Other")
        response = self.patch({"reaction_class": "Other", "recipe_id": recipe.pk})
        self.assertEqual(response.status_code, 200, response.data)
        self.assertEqual(response.data["reaction_class"], "Other")

    def test_incompatible_class_does_not_change_reaction_or_actions(self):
        recipe = self.alternate(reaction_class="Other", reaction_smarts=["[C:1]>>[N:1]"])
        response = self.patch({"reaction_class": "Other", "recipe_id": recipe.pk, "is_control": True})
        self.assertEqual(response.status_code, 400, response.data)
        self.reaction.refresh_from_db()
        self.assertEqual(self.reaction.reactionclass, "Amidation")
        self.assertFalse(self.reaction.is_control)
        self.assertEqual(ActionSession.objects.count(), 3)

"""Web entry points for workflows previously available only in the container."""
import io
import json
from zipfile import ZipFile, BadZipFile

import pandas as pd
from django.core import signing
from django.core.management import call_command
from django.db import IntegrityError, transaction
from django.http import HttpResponse
from django.shortcuts import get_object_or_404
from rest_framework import serializers, viewsets
from rest_framework.decorators import action
from rest_framework.exceptions import APIException, ValidationError
from rest_framework.response import Response

from .models import Recipe, Reaction, OTBatchProtocol, OTProject
from .management.commands.load_recipe_json import _load_recipe
from .recipegenerator import RecipeGenerator, RecipeTemplate
from .recipegenerator.exceptions import RecipeGeneratorError
from .recipegenerator.parsers import create_template_from_recipe
from .workbench_serializers import RecipeDocumentSerializer, RecipeSummarySerializer, recipe_document
from .project_api import ProjectReactionMixin

PREVIEW_SALT = "car.recipe-screen.v1"
MAX_ROWS = 500


class Conflict(APIException):
    status_code = 409
    default_detail = "The data changed. Refresh the preview and try again."


def validate_document(data):
    serializer = RecipeDocumentSerializer(data=data)
    serializer.is_valid(raise_exception=True)
    return dict(serializer.validated_data)


def save_document(data, parent=None, update=True):
    latest = Recipe.objects.filter(reaction_class=data["reaction_class"], name=data["name"]).order_by("-version").first()
    if latest and not update:
        raise Conflict("This recipe already exists. Enable 'Create new version' to import it.")
    recipe, _, _ = _load_recipe(data, (latest.version + 1) if latest else 1, parent or latest)
    return RecipeSummarySerializer(recipe).data


class RecipeViewSet(viewsets.ReadOnlyModelViewSet):
    queryset = Recipe.objects.prefetch_related("action_sessions").all()
    serializer_class = RecipeSummarySerializer
    filterset_fields = ["reaction_class", "name"]

    def retrieve(self, request, *args, **kwargs):
        recipe = self.get_object()
        return Response({**RecipeSummarySerializer(recipe).data, "document": recipe_document(recipe)})

    @action(detail=False, methods=["post"], url_path="import")
    def import_documents(self, request):
        class ImportRequest(serializers.Serializer):
            documents = RecipeDocumentSerializer(many=True, allow_empty=False, max_length=MAX_ROWS)
            dry_run = serializers.BooleanField(default=True)
            update = serializers.BooleanField(default=False)
        serializer = ImportRequest(data=request.data)
        serializer.is_valid(raise_exception=True)
        data = serializer.validated_data
        docs = data["documents"]
        notices = []
        if any("template" in doc or "base" in doc for doc in docs):
            notices.append("The template/base provenance fields are not stored or used to inherit recipe settings. "
                           "Move any provenance you want to retain into Description or References.")
        if any("session_number" in session for doc in docs for session in doc["action_sessions"]):
            notices.append("Sessions and actions execute in list order. Their numbers are reassigned consecutively on import.")
        identities = [(doc["reaction_class"], doc["name"]) for doc in docs]
        if len(set(identities)) != len(identities):
            raise ValidationError("Each imported recipe must have a distinct class and name.")
        try:
            with transaction.atomic():
                result = [save_document(doc, update=data["update"]) for doc in docs]
                if data["dry_run"]:
                    transaction.set_rollback(True)
        except IntegrityError:
            raise Conflict()
        return Response({"recipes": result, "dry_run": data["dry_run"], "notices": notices})

    @action(detail=False, methods=["post"])
    def ingest(self, request):
        class IngestRequest(serializers.Serializer):
            reaction_class = serializers.CharField(required=False, allow_blank=True)
            dry_run = serializers.BooleanField(default=True)
        serializer = IngestRequest(data=request.data)
        serializer.is_valid(raise_exception=True)
        values = serializer.validated_data
        output = io.StringIO()
        with transaction.atomic():
            call_command("ingest_recipes", reaction_class=values.get("reaction_class") or None,
                         dry_run=values["dry_run"], wipe=False, stdout=output)
        return Response({"summary": output.getvalue(), "dry_run": values["dry_run"]})

    @action(detail=True, methods=["get"])
    def template(self, request, pk=None):
        recipe = self.get_object()
        # Generator's public contract resolves the latest version by name.
        latest = Recipe.objects.filter(reaction_class=recipe.reaction_class, name=recipe.name).order_by("-version").first()
        if recipe.pk != latest.pk:
            raise ValidationError("Select the latest recipe version to create a screening template.")
        template = create_template_from_recipe(recipe.reaction_class, recipe.name)
        return Response(template.to_dict())


class ScreeningViewSet(viewsets.ViewSet):
    @action(detail=False, methods=["post"])
    def preview(self, request):
        try:
            raw_template = request.data.get("template", {})
            if isinstance(raw_template, str):
                raw_template = json.loads(raw_template)
            template = RecipeTemplate.from_dict(raw_template)
            generator = RecipeGenerator(template)
            if "design_file" in request.FILES:
                file = request.FILES["design_file"]
                if file.size > 5 * 1024 * 1024:
                    raise ValidationError("Design file must be at most 5 MB.")
                if file.name.lower().endswith(".xlsx"):
                    frame = pd.read_excel(file, nrows=MAX_ROWS + 1)
                elif file.name.lower().endswith(".csv"):
                    frame = pd.read_csv(file, nrows=MAX_ROWS + 1)
                else:
                    raise ValidationError("Upload a CSV or XLSX design matrix.")
            else:
                rows = request.data.get("rows")
                if not isinstance(rows, list) or not rows or len(rows) > MAX_ROWS:
                    raise ValidationError(f"Provide between 1 and {MAX_ROWS} design rows.")
                frame = pd.DataFrame(rows)
            if frame.empty or len(frame) > MAX_ROWS:
                raise ValidationError(f"Provide between 1 and {MAX_ROWS} design rows.")
            frame.columns = [str(column).strip() for column in frame.columns]
            if "recipe_name" not in frame or frame["recipe_name"].isna().any():
                raise ValidationError("Every design row needs a recipe_name.")
            names = frame["recipe_name"].astype(str).str.strip()
            if (names == "").any() or names.duplicated().any():
                raise ValidationError("Recipe names must be non-empty and unique within a screen.")
            frame["recipe_name"] = names
            unknown = sorted(set(frame.columns) - set(generator.get_required_columns()) - {
                "recipe_name", "experiment_id", "notes", "description", "batch", "plate", "well", "row", "column",
            })
            generated = generator.from_dataframe(frame, recipe_name_column="recipe_name")
            base = template.get_recipe()
            docs = [validate_document(generator._to_load_format(item, template.get_reaction_class(), base, "", ""))
                    for item in generated]
        except (RecipeGeneratorError, ValueError, TypeError, KeyError, AttributeError, BadZipFile, Recipe.DoesNotExist) as exc:
            raise ValidationError(str(exc))
        token = signing.dumps({"documents": docs, "parent": base.pk}, salt=PREVIEW_SALT, compress=True)
        return Response({"documents": docs, "preview_token": token,
                         "warnings": [f"Unknown column '{column}' was ignored." for column in unknown]})

    @action(detail=False, methods=["post"])
    def save(self, request):
        class SaveRequest(serializers.Serializer):
            preview_token = serializers.CharField()
            exclude = serializers.ListField(child=serializers.IntegerField(min_value=0), default=list)
            created_by = serializers.CharField(max_length=255, allow_blank=True, default="")
            description = serializers.CharField(allow_blank=True, default="")
        serializer = SaveRequest(data=request.data)
        serializer.is_valid(raise_exception=True)
        data = serializer.validated_data
        try:
            preview = signing.loads(data["preview_token"], salt=PREVIEW_SALT, max_age=3600)
        except signing.BadSignature:
            raise ValidationError("Preview expired or is invalid. Generate a fresh preview.")
        parent = get_object_or_404(Recipe, pk=preview["parent"])
        excluded = set(data["exclude"])
        if any(index >= len(preview["documents"]) for index in excluded):
            raise ValidationError("Invalid excluded row.")
        included = [doc for index, doc in enumerate(preview["documents"]) if index not in excluded]
        if not included:
            raise ValidationError("Select at least one recipe to save.")
        try:
            with transaction.atomic():
                result = []
                for doc in included:
                    doc.update(created_by=data["created_by"], description=data["description"])
                    result.append(save_document(validate_document(doc), parent=parent))
        except IntegrityError:
            raise Conflict()
        return Response({"recipes": result})


class BatchWorkbenchMixin:
    @action(detail=True, methods=["get"])
    def workbench(self, request, pk=None):
        from .db_utils import get_reactants_to_buy
        batch = self.get_object()
        reactions = Reaction.objects.filter(method_id__target_id__batch_id=batch)
        return Response({"reaction_groups": list(reactions.order_by("reactionclass", "recipe").values("reactionclass", "recipe").distinct()),
                         "targets": list(batch.targets.values("id", "name", "concentration", "volume", "mass", "mols")),
                         "reactions": list(reactions.values("id", "reactionclass", "recipe", "number", "method_id", "method_id__target_id__name")),
                         "reactants_to_buy": sorted(get_reactants_to_buy([batch.pk]))})

    @action(detail=True, methods=["post"])
    def configure(self, request, pk=None):
        from .db_utils import update_target_mols
        class ConfigureRequest(serializers.Serializer):
            operation = serializers.ChoiceField(choices=["scale", "recipe", "ot_compatible", "reset_actions"])
            concentration = serializers.FloatField(min_value=0.000001, required=False)
            volume = serializers.FloatField(min_value=0.000001, required=False)
            reaction_class = serializers.CharField(required=False)
            current_recipe = serializers.CharField(required=False)
            recipe_id = serializers.PrimaryKeyRelatedField(queryset=Recipe.objects.all(), required=False)
        serializer = ConfigureRequest(data=request.data)
        serializer.is_valid(raise_exception=True)
        data = serializer.validated_data
        batch = self.get_object()
        operation = data["operation"]
        required = {"scale": ("concentration", "volume"), "recipe": ("reaction_class", "current_recipe", "recipe_id")}
        for field in required.get(operation, ()):
            if field not in data:
                raise ValidationError({field: "This field is required."})
        # Existing protocol artifacts are snapshots. Require an explicit new batch
        # so the protocol task cannot silently reuse scripts for changed chemistry.
        if operation != "ot_compatible" and OTBatchProtocol.objects.filter(batch_id=batch).exists():
            raise Conflict("This batch has generated protocols. Clone it into a new sub-batch before changing its chemistry.")
        with transaction.atomic():
            reactions = Reaction.objects.filter(method_id__target_id__batch_id=batch)
            if operation == "scale":
                update_target_mols(batch.pk, data["concentration"], data["volume"])
            elif operation == "recipe":
                recipe = data["recipe_id"]
                if recipe.reaction_class != data["reaction_class"]:
                    raise ValidationError("The selected recipe belongs to a different reaction class.")
                latest = Recipe.objects.filter(reaction_class=recipe.reaction_class, name=recipe.name).order_by("-version").first()
                if latest.pk != recipe.pk:
                    raise ValidationError("Select the latest recipe version.")
                reactions = reactions.filter(reactionclass=data["reaction_class"], recipe=data["current_recipe"])
                count = reactions.update(recipe=recipe.name, recipe_id=None)
                if not count:
                    raise ValidationError("No reactions match this class and current recipe.")
            elif operation == "ot_compatible":
                count = batch.targets.count()
                from .models import Method
                Method.objects.filter(target_id__batch_id=batch).update(otchem=True)
                return Response({"updated_targets": count})
            from .models import ActionSession
            count, _ = ActionSession.objects.filter(reaction_id__in=reactions).delete()
        return Response({"updated": True, "cleared_action_objects": count})


class ChemistryViewSet(viewsets.ViewSet):
    @action(detail=False, methods=["post"])
    def depict(self, request):
        from .depictions import depict_structure

        class DepictionRequest(serializers.Serializer):
            kind = serializers.ChoiceField(choices=["reaction", "reaction-smiles", "smarts", "smiles"])
            thumbnail = serializers.BooleanField(default=False)
            structures = serializers.ListField(
                child=serializers.CharField(max_length=10000), max_length=20, allow_empty=False,
            )

        serializer = DepictionRequest(data=request.data)
        serializer.is_valid(raise_exception=True)
        data = serializer.validated_data
        drawings = []
        for text in data["structures"]:
            try:
                drawings.append(depict_structure(text, data["kind"], data["thumbnail"]))
            except (ValueError, RuntimeError):
                drawings.append({"error": "Unable to draw this structure. Check the " +
                                 ("reaction SMARTS" if data["kind"] == "reaction" else data["kind"].upper()) + "."})
        return Response({"drawings": drawings})

    @action(detail=False, methods=["post"])
    def properties(self, request):
        from .chem_utils import canon_smiles, strip_salts, get_mws, get_molecular_formula, get_inchi_key, match_smarts
        class PropertyRequest(serializers.Serializer):
            smiles = serializers.ListField(child=serializers.CharField(max_length=5000), allow_empty=False, max_length=MAX_ROWS)
            desalt = serializers.BooleanField(default=False)
            smarts = serializers.CharField(required=False, allow_blank=True)
        serializer = PropertyRequest(data=request.data)
        serializer.is_valid(raise_exception=True)
        data = serializer.validated_data
        if data.get("smarts"):
            from rdkit import Chem
            if Chem.MolFromSmarts(data["smarts"]) is None:
                raise ValidationError({"smarts": "Invalid SMARTS pattern."})
        results = []
        for index, smiles in enumerate(data["smiles"]):
            try:
                canonical = canon_smiles(smiles)
                if not canonical:
                    raise ValueError("Invalid SMILES")
                removed = []
                if data["desalt"]:
                    canonical, _, removed = strip_salts(canonical, return_details=True)
                result = {"row": index + 1, "input": smiles, "smiles": canonical,
                          "formula": get_molecular_formula([canonical])[0], "mw": get_mws([canonical])[0],
                          "inchikey": get_inchi_key(canonical), "removed_fragments": removed}
                if data.get("smarts"):
                    result["matches_smarts"] = match_smarts(canonical, data["smarts"])
                results.append(result)
            except Exception as exc:
                results.append({"row": index + 1, "input": smiles, "error": str(exc)})
        return Response(results)

    @action(detail=False, methods=["post"])
    def combinations(self, request):
        from rdkit import Chem
        from .chem_utils import canon_smiles, combi_chem, check_reactant_smarts
        class CombinationRequest(serializers.Serializer):
            recipe_id = serializers.PrimaryKeyRelatedField(queryset=Recipe.objects.all())
            reactants_1 = serializers.ListField(child=serializers.CharField(), max_length=MAX_ROWS)
            reactants_2 = serializers.ListField(child=serializers.CharField(), max_length=MAX_ROWS)
        serializer = CombinationRequest(data=request.data)
        serializer.is_valid(raise_exception=True)
        data = serializer.validated_data
        left, right = data["reactants_1"], data["reactants_2"]
        if not (left or right) or max(1, len(left)) * max(1, len(right)) > MAX_ROWS:
            raise ValidationError(f"Enter reactants yielding between 1 and {MAX_ROWS} combinations.")
        for smiles in left + right:
            if not canon_smiles(smiles):
                raise ValidationError(f"Invalid reactant SMILES: {smiles}")
        recipe = data["recipe_id"]
        if not recipe.reaction_smarts:
            raise ValidationError("The selected recipe has no reaction SMARTS for product prediction.")
        results = []
        for pair in combi_chem(left, right):
            products = check_reactant_smarts(pair, recipe.reaction_smarts)
            results.append({"reactant_1_SMILES": pair[0], "reactant_2_SMILES": pair[1],
                            "product_SMILES": Chem.MolToSmiles(products[0]) if products else None,
                            "reaction_class": recipe.reaction_class, "reaction_recipe": recipe.name})
        return Response(results)


class ReactionWorkbenchMixin(ProjectReactionMixin):
    @action(detail=True, methods=["post"])
    def calculate(self, request, pk=None):
        from .createmodels import CreateEncodedActionModels
        from .exceptions import ModelCreationError, ChemistryError
        from .recipe_utils import get_recipe_intramolecular
        reaction = self.get_object()
        if OTBatchProtocol.objects.filter(batch_id=reaction.method_id.target_id.batch_id).exists():
            raise Conflict("Clone this batch before recalculating a generated procedure.")
        if reaction.actionsessions.exists():
            raise Conflict("Calculated actions already exist. Reset batch actions before recalculating.")
        reactants = list(reaction.reactants.values_list("smiles", flat=True))
        try:
            with transaction.atomic():
                CreateEncodedActionModels(
                    reaction_class=reaction.reactionclass, recipe_name=reaction.recipe,
                    intramolecular=get_recipe_intramolecular(reaction.reactionclass, reaction.recipe) and len(reactants) == 1,
                    target_id=reaction.method_id.target_id_id, reaction_id=reaction.pk,
                    reactant_pair_smiles=reactants,
                )
        except (ModelCreationError, ChemistryError, Recipe.DoesNotExist) as exc:
            raise ValidationError(str(exc))
        return Response({"calculated": True})

    @action(detail=True, methods=["get", "patch"])
    def procedure(self, request, pk=None):
        import math
        from .serializers import (ActionSessionSerializer, AddActionSerializer,
                                  StirActionSerializer, ExtractActionSerializer, MixActionSerializer)
        reaction = self.get_object()
        resources = {"sessions": ("Sessions", ActionSessionSerializer), "add": ("Add actions", AddActionSerializer),
                     "stir": ("Stir actions", StirActionSerializer), "extract": ("Extract actions", ExtractActionSerializer),
                     "mix": ("Mix actions", MixActionSerializer)}
        protected = {"id", "reaction_id", "actionsession_id", "number", "sessionnumber"}
        if request.method == "PATCH":
            resource = request.data.get("resource")
            if resource not in resources:
                raise ValidationError("Unknown procedure resource.")
            cls = resources[resource][1]
            values = request.data.get("values")
            if not isinstance(values, dict) or set(values) & protected or set(values) - set(cls().fields):
                raise ValidationError("Edit action parameters only; identifiers and execution order are read-only.")
            if OTBatchProtocol.objects.filter(batch_id=reaction.method_id.target_id.batch_id).exists():
                raise Conflict("This reaction has generated protocols. Clone the batch before editing its procedure.")
            record_id = serializers.IntegerField(min_value=1).run_validation(request.data.get("id"))
            instance = get_object_or_404(cls.Meta.model, pk=record_id, reaction_id=reaction)
            serializer = cls(instance, data=values, partial=True)
            serializer.is_valid(raise_exception=True)
            for key, value in serializer.validated_data.items():
                if isinstance(value, float) and not math.isfinite(value):
                    raise ValidationError({key: "Must be finite."})
                if isinstance(value, (int, float)) and not isinstance(value, bool) and key != "temperature" and value <= 0:
                    raise ValidationError({key: "Must be greater than zero."})
            serializer.save()
            return Response(serializer.data)
        result = []
        for key, (label, cls) in resources.items():
            fields = []
            for name, field in cls().fields.items():
                if name in protected:
                    continue
                kind = "boolean" if isinstance(field, serializers.BooleanField) else "number" if isinstance(field, (serializers.FloatField, serializers.IntegerField)) else "text"
                fields.append({"key": name, "type": kind, "nullable": field.allow_null,
                               "choices": list(field.choices) if hasattr(field, "choices") else None})
            records = cls(cls.Meta.model.objects.filter(reaction_id=reaction).order_by("pk"), many=True).data
            result.append({"key": key, "label": label, "fields": fields, "records": records})
        return Response(result)


class ProtocolArtifactsMixin:
    @action(detail=True, methods=["get"])
    def artifacts(self, request, pk=None):
        protocol = self.get_object()
        files = []
        if protocol.zipfile:
            try:
                with protocol.zipfile.open("rb") as source, ZipFile(source) as archive:
                    files = [item.filename for item in archive.infolist() if not item.is_dir()]
            except (OSError, BadZipFile):
                raise ValidationError("The protocol archive is unavailable or invalid.")
        return Response({"files": files})

    @action(detail=True, methods=["get"])
    def artifact(self, request, pk=None):
        protocol = self.get_object()
        name = request.query_params.get("name", "")
        if not protocol.zipfile:
            raise ValidationError("No archive has been generated yet.")
        try:
            with protocol.zipfile.open("rb") as source, ZipFile(source) as archive:
                info = archive.getinfo(name)
                if info.is_dir() or info.file_size > 25 * 1024 * 1024:
                    raise ValidationError("This artifact cannot be previewed. Download the archive instead.")
                content = archive.read(info)
        except (KeyError, OSError, BadZipFile):
            raise ValidationError("Artifact not found in this protocol archive.")
        # No extraction to disk, and HTML runs only within its isolated origin.
        response = HttpResponse(content, content_type="text/html; charset=utf-8" if name.endswith(".html") else "text/plain; charset=utf-8")
        response["Content-Security-Policy"] = "sandbox allow-scripts; frame-ancestors 'self'"
        response["X-Frame-Options"] = "SAMEORIGIN"
        response["X-Content-Type-Options"] = "nosniff"
        return response


class MaintenanceViewSet(viewsets.ViewSet):
    @action(detail=False, methods=["get", "post"], url_path="orphan-protocols")
    def orphan_protocols(self, request):
        orphans = OTProject.objects.filter(otbatchprotocol__isnull=True)
        if request.method == "GET":
            return Response(list(orphans.values("id", "name", "init_date")))
        class CleanupRequest(serializers.Serializer):
            ids = serializers.ListField(child=serializers.IntegerField(min_value=1), allow_empty=False)
        serializer = CleanupRequest(data=request.data)
        serializer.is_valid(raise_exception=True)
        deleted, _ = orphans.filter(pk__in=serializer.validated_data["ids"]).delete()
        return Response({"deleted": deleted})

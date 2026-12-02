"""Project-scoped reaction inspection and validated parameter edits."""
import math

from django.db import transaction
from rest_framework import serializers
from rest_framework.decorators import action
from rest_framework.exceptions import ValidationError
from rest_framework.response import Response

from .models import ActionSession, OTBatchProtocol, Recipe, Reaction, Target
from .workbench_serializers import StrictSerializer


class ReactionSettingsSerializer(StrictSerializer):
    reaction_class = serializers.CharField(max_length=255, required=False)
    recipe_id = serializers.PrimaryKeyRelatedField(queryset=Recipe.objects.all(), required=False)
    concentration = serializers.FloatField(min_value=0.000001, required=False)
    volume = serializers.FloatField(min_value=0.000001, required=False)
    is_control = serializers.BooleanField(required=False)

    def validate(self, attrs):
        if not attrs:
            raise ValidationError("Provide a setting to update.")
        for key in ("concentration", "volume"):
            if key in attrs and not math.isfinite(attrs[key]):
                raise ValidationError({key: "Must be finite."})
        if "reaction_class" in attrs and "recipe_id" not in attrs:
            raise ValidationError({"recipe_id": "Select a recipe for this reaction class."})
        return attrs


def validate_recipe_chemistry(reaction, recipe):
    """Changing classification must retain the existing chemical transformation."""
    from rdkit import Chem
    from .chem_utils import check_reactant_smarts

    reactants = list(reaction.reactants.values_list("smiles", flat=True))
    products = set(reaction.products.values_list("smiles", flat=True))
    if not reactants or not products or not recipe.reaction_smarts:
        raise ValidationError({"recipe_id": "This class change needs existing reactants, products and recipe SMARTS."})
    try:
        predicted = check_reactant_smarts(tuple(reactants), recipe.reaction_smarts) or []
        canonical = {Chem.MolToSmiles(Chem.MolFromSmiles(smiles)) for smiles in products}
        matches = any(Chem.MolToSmiles(mol) in canonical for mol in predicted if mol is not None)
    except (ValueError, RuntimeError, TypeError):
        matches = False
    if not matches:
        raise ValidationError({"recipe_id": "This recipe does not reproduce the existing reaction product. Structure editing is not available here."})


def reaction_settings_document(reaction):
    target = reaction.method_id.target_id
    recipe = Recipe.objects.filter(reaction_class=reaction.reactionclass, name=reaction.recipe).order_by("-version").first()
    return {
        "id": reaction.pk, "reaction_class": reaction.reactionclass,
        "recipe_name": reaction.recipe,
        "recipe": {"id": recipe.pk, "name": recipe.name, "version": recipe.version} if recipe else None,
        "is_control": reaction.is_control, "batch_id": target.batch_id_id,
        "method_id": reaction.method_id_id, "step": reaction.number,
        "target": {"id": target.pk, "name": target.name, "concentration": target.concentration,
                   "volume": target.volume, "mols": target.mols, "mass": target.mass},
        "reactants": list(reaction.reactants.values_list("smiles", flat=True)),
        "products": list(reaction.products.values_list("smiles", flat=True)),
        "generated": OTBatchProtocol.objects.filter(batch_id=target.batch_id_id).exists(),
    }


class ProjectReactionMixin:
    @action(detail=True, methods=["get", "patch"], url_path="settings")
    def project_settings(self, request, pk=None):
        reaction = self.get_object()
        if request.method == "PATCH":
            serializer = ReactionSettingsSerializer(data=request.data)
            serializer.is_valid(raise_exception=True)
            values = serializer.validated_data
            with transaction.atomic():
                # Target scale is shared by all methods/steps for this target.
                target = Target.objects.select_for_update().get(pk=reaction.method_id.target_id_id)
                reaction = Reaction.objects.select_for_update().get(pk=reaction.pk)
                chemistry_change = bool(set(values) - {"is_control"})
                if chemistry_change and OTBatchProtocol.objects.filter(batch_id=target.batch_id_id).exists():
                    from .workbench_api import Conflict
                    raise Conflict("Clone this batch before changing chemistry or target scale. Existing protocols are preserved.")
                recipe = values.get("recipe_id")
                if recipe:
                    if len(recipe.name) > Reaction._meta.get_field("recipe").max_length:
                        raise ValidationError({"recipe_id": "This recipe name is too long for reaction assignment."})
                    reaction_class = values.get("reaction_class", reaction.reactionclass)
                    if recipe.reaction_class != reaction_class:
                        raise ValidationError({"recipe_id": "The recipe belongs to a different reaction class."})
                    latest = Recipe.objects.filter(reaction_class=recipe.reaction_class, name=recipe.name).order_by("-version").first()
                    if latest.pk != recipe.pk:
                        raise ValidationError({"recipe_id": "Select the latest recipe version."})
                    if reaction_class != reaction.reactionclass:
                        validate_recipe_chemistry(reaction, recipe)
                    reaction.intramolecular = recipe.intramolecular and reaction.reactants.count() == 1
                    reaction.reactionclass = reaction_class
                    reaction.recipe = recipe.name
                    # Existing CAR execution resolves the latest recipe by name.
                    reaction.recipe_id = None
                    ActionSession.objects.filter(reaction_id__method_id=reaction.method_id_id).delete()
                if "concentration" in values or "volume" in values:
                    from .conversions import calculate_mols_from_conc, calculate_mass_from_mols
                    target.concentration = values.get("concentration", target.concentration)
                    target.volume = values.get("volume", target.volume)
                    target.mols = calculate_mols_from_conc(target_concentration=target.concentration, target_volume=target.volume)
                    target.mass = calculate_mass_from_mols(mols=target.mols, SMILES=target.smiles)
                    if any(value is None or not math.isfinite(value) or value <= 0 for value in (target.mols, target.mass)):
                        raise ValidationError("The target scale could not be calculated as finite positive amounts.")
                    target.save(update_fields=["concentration", "volume", "mols", "mass"])
                    ActionSession.objects.filter(reaction_id__method_id__target_id=target).delete()
                if "is_control" in values:
                    reaction.is_control = values["is_control"]
                reaction.save(update_fields=["reactionclass", "recipe", "recipe_id", "intramolecular", "is_control"])
        reaction = Reaction.objects.select_related("method_id__target_id").get(pk=reaction.pk)
        return Response(reaction_settings_document(reaction))

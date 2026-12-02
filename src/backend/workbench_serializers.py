"""Validated, round-trippable recipe documents for the web workbench."""
import math

from rest_framework import serializers

from .models import (
    Recipe, RecipeActionSession, RecipeAddAction, RecipeStirAction,
    RecipeExtractAction, RecipeMixAction,
)
from .recipe_utils import collect_session_actions, action_to_dict, normalize_duration_unit


class StrictSerializer(serializers.Serializer):
    def to_internal_value(self, data):
        if not isinstance(data, dict):
            raise serializers.ValidationError("Expected an object.")
        unknown = set(data) - set(self.fields)
        if unknown:
            raise serializers.ValidationError({key: "Unknown field." for key in unknown})
        return super().to_internal_value(data)


class RecipeActionSerializer(StrictSerializer):
    type = serializers.ChoiceField(choices=["add", "stir", "extract", "mix"])

    def to_internal_value(self, data):
        if not isinstance(data, dict):
            raise serializers.ValidationError("Expected an action object.")
        kind = self.fields["type"].run_validation(data.get("type"))
        model = {"add": RecipeAddAction, "stir": RecipeStirAction,
                 "extract": RecipeExtractAction, "mix": RecipeMixAction}[kind]
        meta = type("Meta", (), {"model": model, "exclude": ["id", "session", "action_number"]})
        cls = type("ActionFields", (serializers.ModelSerializer,), {"Meta": meta})
        values = dict(data)
        values.pop("type")
        values.pop("action_number", None)  # list order defines execution order
        for alias, canonical in [("from_plate_index", "from_plate_role_index"),
                                 ("to_plate_index", "to_plate_role_index"), ("plate_index", "plate_role_index")]:
            if alias in values:
                values.setdefault(canonical, values.pop(alias))
        if kind == "add" and "amount" in values:
            values["equivalents"] = values.pop("amount")
        if kind == "stir" and "duration_unit" in values:
            values["duration_unit"] = normalize_duration_unit(values["duration_unit"])
        fields = cls()
        unknown = set(values) - set(fields.fields)
        if unknown:
            raise serializers.ValidationError({key: "Unknown field." for key in unknown})
        fields = cls(data=values)
        fields.is_valid(raise_exception=True)
        result = dict(fields.validated_data)
        for key, value in result.items():
            if isinstance(value, float) and not math.isfinite(value):
                raise serializers.ValidationError({key: "Must be finite."})
            if key.endswith("role_index") and value < 1:
                raise serializers.ValidationError({key: "Must be at least 1."})
            if key in {"equivalents", "duration", "volume", "bottom_layer_volume", "concentration", "density"}:
                if value is not None and value <= 0:
                    raise serializers.ValidationError({key: "Must be greater than zero."})
        if kind == "mix" and result["repetitions"] < 1:
            raise serializers.ValidationError({"repetitions": "Must be at least 1."})
        if kind == "stir":
            if result.get("duration_unit", "h") not in ("s", "m", "h"):
                raise serializers.ValidationError({"duration_unit": "Use s, m, or h."})
            if result.get("temperature_unit", "degC") not in ("degC", "K"):
                raise serializers.ValidationError({"temperature_unit": "Use degC or K."})
        if kind == "add":
            result["amount"] = result.pop("equivalents")
        from rdkit import Chem
        for key in ("material_smiles", "smiles", "material_smarts"):
            if result.get(key):
                parser = Chem.MolFromSmarts if key == "material_smarts" else Chem.MolFromSmiles
                if parser(result[key]) is None:
                    raise serializers.ValidationError({key: "Invalid chemical structure or pattern."})
        return {"type": kind, **result}


class RecipeSessionSerializer(StrictSerializer):
    # CLI/generated documents may include these labels. Array position is
    # authoritative, as it already is for action_number.
    session_number = serializers.IntegerField(required=False, min_value=1, write_only=True)
    session_type = serializers.ChoiceField(choices=RecipeActionSession.SessionType.choices)
    driver = serializers.ChoiceField(choices=RecipeActionSession.SessionDriver.choices, default="robot")
    continuation = serializers.BooleanField(default=False)
    actions = RecipeActionSerializer(many=True, allow_empty=False)


class RecipeDocumentSerializer(StrictSerializer):
    reaction_class = serializers.CharField(max_length=255)
    name = serializers.CharField(max_length=50)
    # Generation provenance is accepted on input, not interpreted as an
    # inheritance instruction or stored as recipe-model fields.
    template = serializers.CharField(required=False, allow_blank=True, allow_null=True, write_only=True)
    base = serializers.CharField(required=False, allow_blank=True, allow_null=True, write_only=True)
    description = serializers.CharField(required=False, allow_blank=True, default="")
    created_by = serializers.CharField(max_length=255, required=False, allow_blank=True, default="")
    intramolecular = serializers.BooleanField(default=False)
    estimated_yield = serializers.IntegerField(min_value=0, max_value=100, required=False, allow_null=True)
    reaction_smarts = serializers.ListField(child=serializers.CharField(), default=list)
    references = serializers.CharField(required=False, allow_null=True, allow_blank=True)
    action_sessions = RecipeSessionSerializer(many=True, allow_empty=False)

    def validate_reaction_smarts(self, values):
        from rdkit.Chem import AllChem
        for value in values:
            try:
                reaction = AllChem.ReactionFromSmarts(value)
                if reaction is None or reaction.Validate()[1]:
                    raise ValueError()
            except (ValueError, RuntimeError):
                raise serializers.ValidationError("Invalid reaction SMARTS.")
        return values


def recipe_document(recipe):
    sessions = []
    for session in recipe.action_sessions.all():
        actions = []
        for action in collect_session_actions(session):
            item = action_to_dict(action)
            item.pop("action_number", None)
            if item["type"] == "add":
                item["amount"] = item.pop("equivalents")
            actions.append(item)
        sessions.append({"session_type": session.session_type, "driver": session.driver,
                         "continuation": session.continuation, "actions": actions})
    return {key: getattr(recipe, key) for key in (
        "reaction_class", "name", "description", "created_by", "intramolecular",
        "estimated_yield", "reaction_smarts", "references",
    )} | {"action_sessions": sessions}


class RecipeSummarySerializer(serializers.ModelSerializer):
    class Meta:
        model = Recipe
        fields = ["id", "reaction_class", "name", "version", "parent", "description", "created_by", "created_at"]

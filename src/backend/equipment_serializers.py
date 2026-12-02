"""Validated CAR planning limits and rectangular Opentrons labware definitions."""
import json
import math
import re

from rest_framework import serializers

from .models import PlateRole
from .workbench_serializers import StrictSerializer

LOAD_NAME = r"^[a-z0-9][a-z0-9_]{1,99}$"


def inspect_definition(definition, tiprack=False):
    """Validate geometry supported by CAR, without fetching external resources."""
    def fail(message):
        raise serializers.ValidationError(message)

    def finite(value, positive=False):
        return (isinstance(value, (int, float)) and not isinstance(value, bool)
                and math.isfinite(value) and (not positive or value > 0))

    if not isinstance(definition, dict) or definition.get("schemaVersion") != 2:
        fail("Upload an Opentrons schemaVersion 2 labware JSON object.")
    params = definition.get("parameters", {})
    name = params.get("loadName") if isinstance(params, dict) else None
    if not isinstance(name, str) or not re.fullmatch(LOAD_NAME, name):
        fail("parameters.loadName must be a valid lowercase Opentrons load name.")
    if params.get("isTiprack") is not tiprack:
        fail("parameters.isTiprack does not match the selected equipment category.")
    if tiprack and (not finite(params.get("tipLength"), True) or not finite(params.get("tipOverlap")) or params["tipOverlap"] < 0):
        fail("Tip-rack definitions need a positive tipLength and non-negative tipOverlap.")
    if not isinstance(definition.get("namespace"), str) or not definition["namespace"].strip():
        fail("The definition needs a namespace.")
    if type(definition.get("version")) is not int or definition["version"] < 1:
        fail("The definition needs a positive integer version.")
    if not isinstance(definition.get("metadata"), dict) or not isinstance(definition["metadata"].get("displayName"), str):
        fail("The definition needs metadata.displayName.")
    if not isinstance(definition.get("brand"), dict) or not isinstance(definition.get("groups"), list):
        fail("The definition needs brand and groups metadata.")
    dimensions = definition.get("dimensions", {})
    if not isinstance(dimensions, dict) or not all(finite(dimensions.get(key), True) for key in ["xDimension", "yDimension", "zDimension"]):
        fail("Labware dimensions must be positive finite numbers.")
    corner = definition.get("cornerOffsetFromSlot", {})
    if not isinstance(corner, dict) or not all(finite(corner.get(key)) for key in ["x", "y", "z"]):
        fail("cornerOffsetFromSlot needs finite x, y and z coordinates.")
    wells, ordering = definition.get("wells"), definition.get("ordering")
    if not isinstance(wells, dict) or not wells or not isinstance(ordering, list) or not ordering:
        fail("The definition needs wells and column-major ordering.")
    if not all(isinstance(column, list) and column for column in ordering):
        fail("ordering must contain non-empty columns.")
    rows, columns = len(ordering[0]), len(ordering)
    if rows > 26 or columns > 48 or any(len(column) != rows for column in ordering):
        fail("CAR supports rectangular labware with up to 26 rows and 48 columns.")
    expected = [[f"{chr(65 + row)}{column + 1}" for row in range(rows)] for column in range(columns)]
    if ordering != expected or set(wells) != {name for column in expected for name in column}:
        fail("Use standard well names A1, B1, … in complete column-major ordering.")
    if tiprack and (rows, columns) != (8, 12):
        fail("CAR tip tracking currently supports 96-tip racks (8 rows × 12 columns).")
    capacities = []
    for well_name, well in wells.items():
        if not isinstance(well, dict) or not all(finite(well.get(key)) for key in ["x", "y", "z"]):
            fail(f"{well_name}: well coordinates must be finite numbers.")
        if not finite(well.get("depth"), True) or not finite(well.get("totalLiquidVolume"), True):
            fail(f"{well_name}: depth and totalLiquidVolume must be positive finite numbers.")
        shape = well.get("shape")
        shape_keys = ["diameter"] if shape == "circular" else ["xDimension", "yDimension"] if shape == "rectangular" else []
        if not shape_keys or not all(finite(well.get(key), True) for key in shape_keys):
            fail(f"{well_name}: provide circular or rectangular well dimensions.")
        capacities.append(well["totalLiquidVolume"])
    if max(capacities) != min(capacities):
        fail("CAR currently requires equal-capacity wells within a labware definition.")
    return {"name": name, "no_wells_in_column": rows, "no_columns": columns,
            "no_wells": len(wells), "volume_well": capacities[0]}


class FiniteSerializer(StrictSerializer):
    def validate(self, attrs):
        for key, value in attrs.items():
            if isinstance(value, float) and not math.isfinite(value):
                raise serializers.ValidationError({key: "Must be finite."})
        return attrs


class LabwareOptionSerializer(FiniteSerializer):
    name = serializers.RegexField(LOAD_NAME)
    enabled = serializers.BooleanField(default=True)
    type = serializers.ListField(child=serializers.ChoiceField(choices=PlateRole.values), allow_empty=False)
    no_wells_in_column = serializers.IntegerField(min_value=1, max_value=26)
    no_columns = serializers.IntegerField(min_value=1, max_value=48)
    no_wells = serializers.IntegerField(min_value=1)
    volume_well = serializers.FloatField(min_value=0.000001)
    max_fill_percentage = serializers.FloatField(min_value=0.000001, max_value=100, default=80)
    max_temp = serializers.FloatField(min_value=-273.15)
    reflux = serializers.BooleanField(default=False)
    aspirate_slope = serializers.FloatField(min_value=0.000001, allow_null=True, default=None)
    aspirate_intercept = serializers.FloatField(allow_null=True, default=None)
    definition = serializers.JSONField(allow_null=True, default=None)

    def validate(self, attrs):
        attrs = super().validate(attrs)
        if attrs["no_wells"] != attrs["no_wells_in_column"] * attrs["no_columns"]:
            raise serializers.ValidationError("Well count must equal rows × columns.")
        if (attrs["aspirate_slope"] is None) != (attrs["aspirate_intercept"] is None):
            raise serializers.ValidationError("Provide both aspiration-height coefficients, or leave both blank.")
        if attrs["definition"] is not None:
            geometry = inspect_definition(attrs["definition"])
            for key in ["name", "no_wells", "no_wells_in_column", "no_columns", "volume_well"]:
                if attrs[key] != geometry[key]:
                    raise serializers.ValidationError({key: "Must match the uploaded Opentrons definition."})
        return attrs


class PipetteOptionSerializer(FiniteSerializer):
    labware = serializers.RegexField(LOAD_NAME)
    enabled = serializers.BooleanField(default=True)
    position = serializers.ChoiceField(choices=["left", "right"])
    type = serializers.ChoiceField(choices=["single", "multi"])
    minvolume = serializers.FloatField(min_value=0.000001)
    maxvolume = serializers.FloatField(min_value=0.000001)
    tipracks = serializers.ListField(child=serializers.RegexField(LOAD_NAME), allow_empty=False)

    def validate(self, attrs):
        attrs = super().validate(attrs)
        if attrs["minvolume"] > attrs["maxvolume"]:
            raise serializers.ValidationError("Minimum volume must not exceed maximum volume.")
        model = re.fullmatch(r"p(10|20|50|300|1000)_(single|multi)(?:_gen2)?", attrs["labware"])
        if not model or model.group(2) != attrs["type"]:
            raise serializers.ValidationError("Use an OT-2 pipette API load name with matching single/multi channel type.")
        if attrs["maxvolume"] > int(model.group(1)):
            raise serializers.ValidationError("The operating maximum cannot exceed the pipette model's capacity.")
        return attrs


class TiprackOptionSerializer(FiniteSerializer):
    name = serializers.RegexField(LOAD_NAME)
    enabled = serializers.BooleanField(default=True)
    minvolume = serializers.FloatField(min_value=0.000001)
    maxvolume = serializers.FloatField(min_value=0.000001)
    definition = serializers.JSONField(allow_null=True, default=None)

    def validate(self, attrs):
        attrs = super().validate(attrs)
        if attrs["minvolume"] > attrs["maxvolume"]:
            raise serializers.ValidationError("Minimum volume must not exceed maximum volume.")
        if attrs["definition"] is not None:
            geometry = inspect_definition(attrs["definition"], tiprack=True)
            if attrs["name"] != geometry["name"] or attrs["maxvolume"] > geometry["volume_well"]:
                raise serializers.ValidationError("Name and maximum volume must agree with the tip-rack definition.")
        return attrs


class EquipmentCatalogueSerializer(StrictSerializer):
    labware = LabwareOptionSerializer(many=True, allow_empty=False, max_length=100)
    pipettes = PipetteOptionSerializer(many=True, allow_empty=False, max_length=50)
    tipracks = TiprackOptionSerializer(many=True, allow_empty=False, max_length=50)

    def validate(self, attrs):
        for category, name_key in [("labware", "name"), ("pipettes", "labware"), ("tipracks", "name")]:
            names = [item[name_key] for item in attrs[category]]
            if len(set(names)) != len(names):
                raise serializers.ValidationError({category: "Equipment names must be unique within each category."})
            if not any(item["enabled"] for item in attrs[category]):
                raise serializers.ValidationError({category: "Keep at least one option enabled."})
        enabled_pipettes = [item for item in attrs["pipettes"] if item["enabled"]]
        singles = [item for item in enabled_pipettes if item["type"] == "single"]
        if not singles:
            raise serializers.ValidationError({"pipettes": "CAR requires an enabled single-channel pipette."})
        if {item["position"] for item in singles} & {item["position"] for item in enabled_pipettes if item["type"] == "multi"}:
            raise serializers.ValidationError({"pipettes": "Single- and multi-channel candidates must use different mounts."})
        plate_names = {item["name"] for item in attrs["labware"]}
        if plate_names & {item["name"] for item in attrs["tipracks"]}:
            raise serializers.ValidationError("Labware and tip racks must use distinct load names.")
        racks = {item["name"]: item for item in attrs["tipracks"]}
        for pipette in attrs["pipettes"]:
            if any(name not in racks for name in pipette["tipracks"]):
                raise serializers.ValidationError({"pipettes": f"{pipette['labware']}: choose tip racks from this catalogue."})
            if pipette["enabled"]:
                compatible = [racks[name] for name in pipette["tipracks"] if racks[name]["enabled"]]
                if not compatible or any(rack["maxvolume"] < pipette["maxvolume"] or rack["minvolume"] > pipette["minvolume"] for rack in compatible):
                    raise serializers.ValidationError({"pipettes": f"{pipette['labware']}: enabled compatible tip racks must cover the pipette's volume range."})
        try:
            size = len(json.dumps(attrs, allow_nan=False).encode())
        except (TypeError, ValueError):
            raise serializers.ValidationError("Definitions must contain valid, finite JSON values.")
        if size > 2 * 1024 * 1024:
            raise serializers.ValidationError("The equipment catalogue must be at most 2 MB.")
        return attrs

"""Equipment defaults, persisted settings and immutable generation snapshots."""
from copy import deepcopy

from .labwareavailable import labware_plates

DEFAULT_PIPETTES = [
    {"labware": "p10_single", "position": "right", "type": "single", "maxvolume": 10, "minvolume": 1},
    {"labware": "p300_single", "position": "right", "type": "single", "maxvolume": 300, "minvolume": 30},
    {"labware": "p1000_single_gen2", "position": "right", "type": "single", "maxvolume": 1000, "minvolume": 100},
    {"labware": "p300_multi_gen2", "position": "left", "type": "multi", "maxvolume": 300, "minvolume": 30},
    {"labware": "p20_multi_gen2", "position": "left", "type": "multi", "maxvolume": 20, "minvolume": 1},
]
DEFAULT_TIPRACKS = {
    "opentrons_96_tiprack_20ul": {"maxvolume": 20, "minvolume": 1},
    "opentrons_96_tiprack_300ul": {"maxvolume": 300, "minvolume": 20},
    "opentrons_96_tiprack_1000ul": {"maxvolume": 1000, "minvolume": 100},
}


def default_catalogue():
    return {
        "labware": [{"name": name, "enabled": True, "max_fill_percentage": 80,
                     "aspirate_slope": None, "aspirate_intercept": None, "definition": None,
                     **{key: value for key, value in data.items() if not key.startswith("aspirateheight")},
                     **({"aspirate_slope": data["aspirateheightconversion-m"],
                         "aspirate_intercept": data["aspirateheightconversion-c"]}
                        if "aspirateheightconversion-m" in data else {})}
                    for name, data in deepcopy(labware_plates).items()],
        "pipettes": [{**item, "enabled": True,
                      "tipracks": ["opentrons_96_tiprack_20ul" if item["maxvolume"] <= 20 else
                                   "opentrons_96_tiprack_300ul" if item["maxvolume"] <= 300 else
                                   "opentrons_96_tiprack_1000ul"]}
                     for item in deepcopy(DEFAULT_PIPETTES)],
        "tipracks": [{"name": name, **item, "enabled": True, "definition": None}
                    for name, item in deepcopy(DEFAULT_TIPRACKS).items()],
    }


def current_configuration():
    from backend.models import OpentronsConfiguration
    row = OpentronsConfiguration.objects.filter(pk=1).first()
    return {"revision": row.revision, "catalogue": row.catalogue,
            "updated_at": row.updated_at.isoformat()} if row else {
                "revision": 0, "catalogue": default_catalogue(), "updated_at": None}


def catalogue_for_protocol(protocol):
    snapshot = getattr(protocol, "equipment_configuration", None)
    # Old runs predate configurable equipment and keep the bundled catalogue.
    if isinstance(snapshot, dict) and isinstance(snapshot.get("catalogue"), dict):
        return deepcopy(snapshot["catalogue"])
    return default_catalogue()


def configured_labware(owner, fallback=None):
    catalogue = getattr(owner, "equipment_catalogue", None)
    if not isinstance(catalogue, dict):
        return labware_plates if fallback is None else fallback
    result = {}
    for item in catalogue["labware"]:
        if not item.get("enabled", True):
            continue
        data = dict(item)
        if data.get("aspirate_slope") is not None:
            data["aspirateheightconversion-m"] = data["aspirate_slope"]
            data["aspirateheightconversion-c"] = data["aspirate_intercept"]
        result[item["name"]] = data
    return result


def custom_definition(owner, name, category):
    catalogue = getattr(owner, "equipment_catalogue", None)
    if isinstance(catalogue, dict):
        return next((item.get("definition") for item in catalogue[category]
                     if item["name"] == name), None)
    return None

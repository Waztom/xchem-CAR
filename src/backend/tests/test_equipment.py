"""Equipment configuration, selection snapshots and custom-definition scripts."""
import ast
import copy
import io
import json
import math
from types import SimpleNamespace

from django.core.files.uploadedfile import SimpleUploadedFile
from django.test import TestCase
from rest_framework.test import APIClient

from backend.conversions import well_index_to_well_name
from backend.equipment_serializers import EquipmentCatalogueSerializer
from backend.models import Batch, OTBatchProtocol, OTProject, OpentronsConfiguration, Project
from backend.opentrons.equipment import catalogue_for_protocol, current_configuration, default_catalogue
from backend.opentrons.otsession.managers.pipette_manager import PipetteManager
from backend.opentrons.otsession.managers.plate_manager.labware_selector import LabwareSelector
from backend.opentrons.otwriter.command_generator import CommandGenerator
from backend.opentrons.otwriter.utils.volume_manager import VolumeManager


def definition(name="custom_48_wellplate_500ul", rows=6, columns=8, capacity=500, tiprack=False):
    ordering = [[f"{chr(65 + row)}{column + 1}" for row in range(rows)] for column in range(columns)]
    return {
        "schemaVersion": 2, "version": 1, "namespace": "custom_beta",
        "metadata": {"displayName": "Test plate", "displayCategory": "tipRack" if tiprack else "wellPlate", "displayVolumeUnits": "µL"},
        "brand": {"brand": "Test"}, "groups": [{"wells": [well for column in ordering for well in column], "metadata": {"displayName": "Wells"}}],
        "parameters": {"loadName": name, "isTiprack": tiprack, "isMagneticModuleCompatible": False, "format": "96Standard", **({"tipLength": 50, "tipOverlap": 10} if tiprack else {})},
        "dimensions": {"xDimension": 127.76, "yDimension": 85.48, "zDimension": 25},
        "cornerOffsetFromSlot": {"x": 0, "y": 0, "z": 0}, "ordering": ordering,
        "wells": {well: {"shape": "circular", "depth": 20, "diameter": 5,
                         "totalLiquidVolume": capacity, "x": 10 + column * 9,
                         "y": 75 - row * 9, "z": 2}
                  for column, names in enumerate(ordering) for row, well in enumerate(names)},
    }


class EquipmentTests(TestCase):
    def setUp(self):
        self.client = APIClient()
        self.catalogue = default_catalogue()

    def save(self, catalogue=None, revision=0):
        return self.client.put("/api/opentrons/configuration/", {"catalogue": catalogue or self.catalogue, "revision": revision}, format="json")

    def test_defaults_are_read_only_and_validate_without_creating_settings(self):
        response = self.client.get("/api/opentrons/configuration/")
        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.data["revision"], 0)
        self.assertEqual(len(response.data["catalogue"]["labware"]), 9)
        self.assertEqual(self.client.post("/api/opentrons/validate/", {"catalogue": self.catalogue}, format="json").status_code, 200)
        self.assertFalse(OpentronsConfiguration.objects.exists())

    def test_save_reload_and_revision_conflict_preserve_the_latest_configuration(self):
        self.catalogue["labware"][0]["max_fill_percentage"] = 70
        self.assertEqual(self.save().data["revision"], 1)
        self.catalogue["labware"][0]["max_fill_percentage"] = 60
        self.assertEqual(self.save(revision=0).status_code, 409)
        self.assertEqual(self.save(revision=1).data["revision"], 2)
        self.assertEqual(self.save(revision=1).status_code, 409)
        current = current_configuration()
        self.assertEqual(current["revision"], 2)
        self.assertEqual(current["catalogue"]["labware"][0]["max_fill_percentage"], 60)

    def test_invalid_catalogues_never_write(self):
        cases = [
            ("labware", "no_wells", 999), ("labware", "max_fill_percentage", 101),
            ("labware", "volume_well", 0), ("labware", "aspirate_slope", 1),
            ("labware", "name", "bad'); print('injected')"),
            ("pipettes", "minvolume", 9999), ("pipettes", "position", "center"),
            ("pipettes", "maxvolume", 9999), ("pipettes", "type", "multi"),
            ("pipettes", "tipracks", ["unknown_rack"]),
            ("pipettes", "type", "96-channel"), ("tipracks", "minvolume", 9999),
        ]
        for category, field, value in cases:
            with self.subTest(category=category, field=field):
                catalogue = copy.deepcopy(self.catalogue)
                catalogue[category][0][field] = value
                self.assertEqual(self.save(catalogue).status_code, 400)
        for category in self.catalogue:
            catalogue = copy.deepcopy(self.catalogue)
            for item in catalogue[category]:
                item["enabled"] = False
            self.assertEqual(self.save(catalogue).status_code, 400)
        catalogue = copy.deepcopy(self.catalogue)
        catalogue["labware"][1]["name"] = catalogue["labware"][0]["name"]
        self.assertEqual(self.save(catalogue).status_code, 400)
        catalogue = copy.deepcopy(self.catalogue)
        catalogue["pipettes"][3]["position"] = "right"
        self.assertEqual(self.save(catalogue).status_code, 400)
        self.assertFalse(OpentronsConfiguration.objects.exists())

    def test_non_finite_limits_and_definition_values_are_rejected(self):
        for number in [math.nan, math.inf, -math.inf]:
            catalogue = copy.deepcopy(self.catalogue)
            catalogue["labware"][0]["max_temp"] = number
            self.assertFalse(EquipmentCatalogueSerializer(data=catalogue).is_valid())

    def test_upload_custom_definition_and_save_derived_geometry(self):
        data = definition()
        file = SimpleUploadedFile("plate.json", json.dumps(data).encode(), content_type="application/json")
        result = self.client.post("/api/opentrons/definition/", {"definition_file": file, "category": "labware"}, format="multipart")
        self.assertEqual(result.status_code, 200, result.data)
        self.assertEqual(result.data["geometry"]["no_wells"], 48)
        entry = {**self.catalogue["labware"][0], **result.data["geometry"], "type": ["reaction"], "definition": data}
        self.catalogue["labware"].append(entry)
        self.assertEqual(self.save().status_code, 200)
        self.assertEqual(current_configuration()["catalogue"]["labware"][-1]["definition"], data)

    def test_malformed_or_mismatched_definitions_are_rejected(self):
        bad = []
        for mutate in [lambda data: data.update(schemaVersion=1),
                       lambda data: data["parameters"].update(isTiprack=True),
                       lambda data: data["ordering"][0].reverse(),
                       lambda data: data["wells"]["A1"].update(totalLiquidVolume=-1),
                       lambda data: data["wells"]["A1"].update(depth=math.inf),
                       lambda data: data["parameters"].update(loadName="not a load name")]:
            data = definition()
            mutate(data)
            bad.append(data)
        # JSON's strict renderer excludes infinity; exercise that through the serializer.
        for data in bad:
            entry = {**self.catalogue["labware"][0], "name": "custom_48_wellplate_500ul", "no_wells_in_column": 6,
                     "no_columns": 8, "no_wells": 48, "volume_well": 500, "definition": data}
            catalogue = copy.deepcopy(self.catalogue)
            catalogue["labware"].append(entry)
            self.assertFalse(EquipmentCatalogueSerializer(data=catalogue).is_valid())
        file = SimpleUploadedFile("bad.json", b"not JSON")
        self.assertEqual(self.client.post("/api/opentrons/definition/", {"definition_file": file}, format="multipart").status_code, 400)
        file = SimpleUploadedFile("huge.json", b" " * (1024 * 1024 + 1))
        self.assertEqual(self.client.post("/api/opentrons/definition/", {"definition_file": file}, format="multipart").status_code, 400)

    def test_custom_tip_racks_are_validated_as_96_tip_definitions(self):
        data = definition("custom_96_tiprack_200ul", 8, 12, 200, True)
        result = self.client.post("/api/opentrons/definition/", {"definition": data, "category": "tipracks"}, format="json")
        self.assertEqual(result.status_code, 200)
        self.catalogue["tipracks"].append({"name": data["parameters"]["loadName"], "enabled": True, "minvolume": 1, "maxvolume": 200, "definition": data})
        self.assertEqual(self.save().status_code, 200)
        data["parameters"]["isTiprack"] = False
        self.assertEqual(self.client.post("/api/opentrons/definition/", {"definition": data, "category": "tipracks"}, format="json").status_code, 400)

    def test_snapshots_keep_old_limits_after_the_shared_catalogue_is_edited(self):
        self.assertEqual(self.save().status_code, 200)
        project = Project.objects.create(name="Equipment test")
        batch = Batch.objects.create(project_id=project, batchtag="equipment")
        run = OTProject.objects.create(project_id=project, name="run")
        protocol = OTBatchProtocol.objects.create(otproject_id=run, batch_id=batch, celery_taskid="test", equipment_configuration=current_configuration())
        self.catalogue["labware"][0]["volume_well"] = 10000
        self.assertEqual(self.save(revision=1).status_code, 200)
        protocol.refresh_from_db()
        self.assertEqual(catalogue_for_protocol(protocol)["labware"][0]["volume_well"], 60000)
        self.assertEqual(current_configuration()["catalogue"]["labware"][0]["volume_well"], 10000)
        protocol.equipment_configuration = {}
        self.assertEqual(catalogue_for_protocol(protocol)["labware"][0]["volume_well"], 60000)

    def test_selection_uses_enabled_pipettes_custom_tipracks_and_minimum_volumes(self):
        for entry in self.catalogue["pipettes"]:
            entry["enabled"] = False
        self.catalogue["tipracks"].append({"name": "custom_96_tiprack_50ul", "minvolume": 1, "maxvolume": 50, "enabled": True, "definition": None})
        self.catalogue["pipettes"].append({"labware": "p50_single", "position": "right", "type": "single", "minvolume": 5, "maxvolume": 50, "enabled": True, "tipracks": ["custom_96_tiprack_50ul"]})
        self.assertEqual(self.save().status_code, 200)
        session = SimpleNamespace(equipment_catalogue=current_configuration()["catalogue"])
        manager = PipetteManager(session)
        self.assertEqual(manager.get_pipette_type([10, 40])["labware"], "p50_single")
        self.assertEqual(manager.get_tip_rack_type([10, 40]), "custom_96_tiprack_50ul")
        self.assertEqual(manager.get_number_transfers(50, [100.5]), 3)
        with self.assertRaises(ValueError):
            manager.get_pipette_type([1])
        with self.assertRaises(ValueError):
            manager.get_pipette_type([10], "multi")

    def test_selection_uses_custom_plate_capacity_temperature_and_fill_limit(self):
        for entry in self.catalogue["labware"]:
            entry["enabled"] = False
        self.catalogue["labware"].append({**default_catalogue()["labware"][0], "name": "custom_48_wellplate_500ul", "type": ["reaction"], "enabled": True,
            "no_wells_in_column": 6, "no_columns": 8, "no_wells": 48, "volume_well": 500, "max_fill_percentage": 50, "max_temp": 80,
            "definition": definition(), "aspirate_slope": 0.01, "aspirate_intercept": 0.5})
        self.assertEqual(self.save().status_code, 200)
        session = SimpleNamespace(equipment_catalogue=current_configuration()["catalogue"],
            data_manager=SimpleNamespace(get_median_value=lambda values: sorted(values)[len(values) // 2]),
            material_manager=SimpleNamespace(get_number_vials=lambda max_volume_vial, volume_material: math.ceil(volume_material / max_volume_vial)))
        selector = LabwareSelector(session)
        self.assertEqual(selector.get_plate_type("reaction", [200], 50), "custom_48_wellplate_500ul")
        self.assertEqual(selector.get_plate_type("reaction", [250], 50), "custom_48_wellplate_500ul")
        with self.assertRaises(ValueError):
            selector.get_plate_type("reaction", [300], 50)
        self.assertIsNone(selector.get_plate_type("reaction", [200], 90))
        manager = VolumeManager(session)
        self.assertAlmostEqual(manager.calculate_aspirate_height(100, "custom_48_wellplate_500ul"), 1.725)
        self.assertEqual(well_index_to_well_name(7, 48, rows=6), "B02")

    def test_custom_json_is_embedded_once_as_data_in_valid_python(self):
        data = definition()
        data["metadata"]["displayName"] = "Quoted 'plate'\nnot executable code"
        self.catalogue["labware"].append({"name": data["parameters"]["loadName"], "definition": data})
        generator = SimpleNamespace(equipment_catalogue=self.catalogue, annotation_generator=SimpleNamespace(indent=lambda level=1: "\t" * level))
        writer = CommandGenerator(generator)
        plates = [{"name": "plate_1", "labware": data["parameters"]["loadName"], "index": 1}, {"name": "plate_2", "labware": data["parameters"]["loadName"], "index": 2}]
        code = "\n".join(writer.get_script_setup("test", "2.9") + writer.get_labware_setup(plates))
        tree = ast.parse(code)
        run = next(item for item in tree.body if isinstance(item, ast.FunctionDef))
        definitions = [item for item in run.body if isinstance(item, ast.Assign) and isinstance(item.value, ast.Dict)]
        self.assertEqual(len(definitions), 1)
        self.assertEqual(ast.literal_eval(definitions[0].value), data)
        self.assertEqual(code.count("protocol.load_labware_from_definition("), 2)

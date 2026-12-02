import json

from django.db import IntegrityError, transaction
from django.utils import timezone
from rest_framework import serializers, viewsets
from rest_framework.decorators import action
from rest_framework.exceptions import APIException, ValidationError
from rest_framework.response import Response

from .equipment_serializers import EquipmentCatalogueSerializer, inspect_definition
from .models import OpentronsConfiguration, PlateRole
from .opentrons.equipment import current_configuration, default_catalogue


class EquipmentConflict(APIException):
    status_code = 409
    default_detail = "The equipment catalogue changed. Reload it before saving your edits."


class OpentronsEquipmentViewSet(viewsets.ViewSet):
    @action(detail=False, methods=["get", "put"])
    def configuration(self, request):
        if request.method == "GET":
            return Response({**current_configuration(), "defaults": default_catalogue(), "roles": PlateRole.values})

        class SaveRequest(serializers.Serializer):
            revision = serializers.IntegerField(min_value=0)
            catalogue = EquipmentCatalogueSerializer()

        serializer = SaveRequest(data=request.data)
        serializer.is_valid(raise_exception=True)
        values = serializer.validated_data
        revision = values["revision"]
        try:
            with transaction.atomic():
                if revision == 0:
                    OpentronsConfiguration.objects.create(pk=1, revision=1, catalogue=values["catalogue"])
                elif not OpentronsConfiguration.objects.filter(pk=1, revision=revision).update(
                    revision=revision + 1, catalogue=values["catalogue"], updated_at=timezone.now()
                ):
                    raise EquipmentConflict()
        except IntegrityError:
            raise EquipmentConflict()
        return Response(current_configuration())

    @action(detail=False, methods=["post"])
    def validate(self, request):
        serializer = EquipmentCatalogueSerializer(data=request.data.get("catalogue"))
        serializer.is_valid(raise_exception=True)
        return Response({"catalogue": serializer.validated_data, "message": "Equipment catalogue is valid."})

    @action(detail=False, methods=["post"])
    def definition(self, request):
        try:
            file = request.FILES.get("definition_file")
            if file and file.size > 1024 * 1024:
                raise ValidationError("A labware definition must be at most 1 MB.")
            data = json.loads(file.read().decode("utf-8-sig")) if file else request.data.get("definition")
            category = serializers.ChoiceField(choices=["labware", "tipracks"]).run_validation(request.data.get("category", "labware"))
            tiprack = category == "tipracks"
            geometry = inspect_definition(data, tiprack=tiprack)
        except (ValueError, TypeError, UnicodeError) as exc:
            raise ValidationError(f"Invalid labware JSON: {exc}")
        return Response({"definition": data, "geometry": geometry})

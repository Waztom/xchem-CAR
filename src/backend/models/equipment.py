"""Shared equipment candidates used for future Opentrons protocol runs."""
from django.db import models


class OpentronsConfiguration(models.Model):
    id = models.PositiveSmallIntegerField(primary_key=True, default=1, editable=False)
    revision = models.PositiveIntegerField(default=1)
    catalogue = models.JSONField()
    updated_at = models.DateTimeField(auto_now=True)

from django.db import migrations, models


class Migration(migrations.Migration):
    dependencies = [("backend", "0012_add_well_transfer_type")]

    operations = [
        migrations.CreateModel(name="OpentronsConfiguration", fields=[
            ("id", models.PositiveSmallIntegerField(default=1, editable=False, primary_key=True, serialize=False)),
            ("revision", models.PositiveIntegerField(default=1)),
            ("catalogue", models.JSONField()),
            ("updated_at", models.DateTimeField(auto_now=True)),
        ]),
        migrations.AddField(model_name="otbatchprotocol", name="equipment_configuration",
                            field=models.JSONField(blank=True, default=dict, editable=False)),
    ]

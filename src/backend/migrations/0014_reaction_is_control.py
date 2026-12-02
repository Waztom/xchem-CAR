from django.db import migrations, models


class Migration(migrations.Migration):
    dependencies = [("backend", "0013_opentrons_configuration")]

    operations = [
        migrations.AddField(
            model_name="reaction", name="is_control",
            field=models.BooleanField(default=False, help_text="Control label only; does not alter protocol generation."),
        ),
    ]

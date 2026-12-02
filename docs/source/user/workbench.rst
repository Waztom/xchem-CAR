=============
Web Workbench
=============

**Projects** and **Workbench** remain available in the application header.
Workbench contains recipes, condition screening, chemistry utilities,
Opentrons equipment and maintenance. Switching between Projects and Workbench
retains the selected project and mounted editor drafts. Use **All projects**
in the project toolbar to return to the project list.

The project list groups projects under collapsible protein headings, with the
newest projects first in each group. Protein grouping ignores case and surrounding
spaces; missing protein names appear under **Unassigned**. Search matches project
names, proteins, submitters and organisations, including combinations of terms.
Searching opens matching groups so results are visible.

Use a project's details icon, or **Project details** in the selected project's
toolbar, to edit its name, protein target, submitter and organisation. The creation
date is displayed read-only. Saving updates the project list, its protein group
and the selected project's heading without resetting batch selections. Existing
missing metadata can be left unchanged when editing other fields. No database
migration is required.

Project and batch navigation
============================

The project sub-bar contains **Create OT Protocol** and the navigation/view
switches. Select a batch by clicking its name in the navigation, or use the
checkboxes to display multiple batches. Each displayed batch has **Reactions**
and **Protocol files** tabs. Batch-wide settings live in **Show table summary,
actions and filters** above the reactions table; there is no separate batch
settings tab.

Expanding a target immediately displays each reaction's editor. The scheme
and availability indicators sit on the left, with class, recipe, **Conc. (mM)**,
**Volume (µL)** and **Control** on one line to the right. Edit buttons sit
underneath. Click the scheme to open a larger view, then close it to return
to the same draft. Narrow windows and multi-step tables can scroll horizontally
to preserve the single-line controls.

Choose a reaction class and an alternative recipe, adjust concentration/volume
or mark Control, then choose **Save changes**. Target scale belongs to the target:
it applies across that target's methods and reaction steps. Scale changes
clear its calculated actions; a recipe change clears the affected method's
actions so quantities can be rebuilt. Other targets are unaffected.

Recipe assignments use the latest version of a recipe name, matching the
existing execution workflow. **Edit recipe** opens the selected recipe in Workbench;
saving there creates a new immutable version. Changing reaction class
requires a recipe whose SMARTS reproduce the existing reactants/product.
The displayed chemical structures are read-only in this iteration.

The control flag is metadata only. It does not omit reagents or alter protocol
generation. It is included in the batch CSV export and retained when cloning.
Batches with generated protocols require a clone before chemistry or scale
edits; their control labels remain editable without altering existing archives.

**Protocol files** lists generated protocols for the batch and offers live
Python/text and sandboxed HTML visualisation previews, individual downloads,
session equipment/well inspection and the complete archive download. Use
**Refresh protocols** after generation finishes.

The control-label feature requires migration ``0014_reaction_is_control``. Run
``python3 manage.py migrate`` in ``/container/src`` after pulling the changes
and restart Django, Celery and the frontend. Existing reactions default to
``is_control=False``. The compact-row layout adds no further migration.

Recipes
=======

Select a class, recipe name and version to inspect its full procedure.
The editor supports reaction, stir, workup and analysis sessions, robot or
human drivers, continuation sessions, and add/stir/extract/mix actions.
Arrow buttons change execution order. Material, unit, concentration, density,
plate-routing and plate-instance fields are editable.

Use the **Intermolecular** / **Intramolecular** reaction-route toggle to view
one route at a time. Reaction-session additions are filtered by molecular
context; additions with **Both routes**, other action types, and non-reaction
sessions are shared. Shared edits affect both routes. Enable **Supports
intramolecular reactions** to create an intramolecular route; existing
intramolecular actions remain accessible even if that flag is unchecked.
New reaction additions belong to the displayed route. Reordering or removing
actions affects the displayed actions while retaining the other route's
actions. Saving and exporting always include the complete recipe, including
the route currently hidden from view.

Legacy time-unit names such as ``seconds``, ``minutes`` and ``hours`` are
accepted and displayed/exported as ``s``, ``m`` and ``h``. The numeric duration
is unchanged. Existing recipe versions do not need to be re-imported or
rewritten; newly imported or saved recipes use the canonical unit codes.

Reaction SMARTS are drawn live above their entry field using the server's
RDKit installation. Drawings update after a short typing pause and show
invalid patterns inline. Previews stay in memory and do not create media
files. Add actions have four rows: chemistry, amount/context, solvent and
concentration, and start/destination routing.

Project structure thumbnails and reaction schemes use the same live backend
renderer, drawing from the current reactant, product and target SMILES rather
than saved SVG media files. Missing or invalid chemistry displays a placeholder
or inline warning. Repeated structures share the existing preview cache.
Downloadable Opentrons visualisations retain their embedded images for offline
use. This change adds no frontend dependency or database migration.

Actions are collapsible cards showing a material structure thumbnail, a short
conditions summary, and plate routing. Expand a card to edit its fields;
**Expand actions** and **Collapse actions** operate on the visible actions in a session.
Newly added actions open automatically. Amount, temperature and duration
controls keep their unit selectors beside the value; concentration, density
and extraction volumes show their fixed units. Changing a unit retains the
entered numerical value. Collapsing or reordering actions retains draft edits.

Use **New recipe**, or **Import JSON** for one document or an array in
``load_recipe_json`` format. **Export JSON** produces the same importable
format. Choose **Validate and preview**, inspect the proposed versions,
then **Save validated recipes**. Enable **Create new version** to save
changes to an existing class/name. Existing versions remain unchanged and
retain their parent relationship. Author, description and references are
preserved. Editing a document invalidates its validation preview.

Imports also accept optional ``template`` and ``base`` provenance fields and
explicit ``session_number`` labels from generated/CLI recipe JSON. The preview
explains that provenance fields are not stored or used for inheritance; put
provenance you want to retain in **Description** or **References**. Sessions and
actions execute in array order, with consecutive numbers assigned on import.
Unknown fields are still rejected so misspelled settings are not silently lost.

The bundled encoded recipe library can also be previewed and loaded,
optionally limited to one reaction class. Existing recipes are skipped.
The management-command ``--wipe`` option remains an administrator operation.

Condition screening
===================

1. Choose the latest base-recipe version to create a template, or upload a
   JSON template. Toggle **Chemistry** / **JSON template** to inspect the
   skeletal chemistry or edit variables and semantic action/session IDs.
   Download the template for reuse.
2. Choose **Vary** on each variable to screen, or **Use base value** to turn
   variation off again. Numeric variables use a
   minimum, maximum and step count (number of points, including endpoints).
   For example, 1 to 3 with 3 steps starts at 1, 2, 3. Drag individual
   slider points or enter exact values to change this to 1, 1.5, 3. Changing
   the bounds or step count redistributes points evenly. Each variable
   supports 1–50 points; values must be distinct and increasing. Text
   choices use a comma-separated list. Disabled variables retain base values.
   The editor generates all combinations and shows the total, limited to
   500 variants. A recipe-name prefix creates names such as ``screen-1``.
   Download the generated design as CSV to inspect or reuse it. Alternatively,
   download a blank design CSV template and upload a CSV/XLSX with one unique
   ``recipe_name`` per row. Advanced ordering remains available below the
   variables and in uploaded designs.
3. Generate a preview. Unknown CSV columns are reported as warnings. Inspect
   each procedure and uncheck variants to exclude them.
4. Export selected recipes as importable JSON, or save them as new versions.
   Author and screen description can be set at save time.

Previews expire after one hour. A signed preview stores the exact generated
documents and parent ID, so a later base-recipe update cannot change the
procedures being saved. Design files are limited to 5 MB and 500 experiments.
Template paths use the current flat schema, such as ``solvent``,
``equivalents`` and ``temperature``.

Batch settings and calculated procedures
========================================

Open **Show table summary, actions and filters** and use **Batch-wide settings**
to update every target's concentration (mM) and volume (µL),
recalculating mols and mass. Replace a recipe for a chosen reaction
class/current-recipe combination, or download distinct reactant SMILES that
need purchasing, excluding products of earlier reaction steps.

Use **Show procedure** under a reaction and **Calculate reaction actions** to inspect its runtime
sessions and add/stir/extract/mix actions. Individual parameters can be edited
before protocol generation. Advanced controls also allow a manual OT
compatibility override and reset of calculated actions.

Scale/recipe changes clear affected calculated actions. Protocol generation
fills in reactions whose actions have not been calculated and preserves
edits to existing actions. Chemistry/action changes are blocked for batches
with protocol records because the existing task reuses completed archives.
Create a sub-batch through the synthesis-selection workflow before changing
those conditions. Historical files and well data are preserved.

Chemistry utilities
===================

Enter one SMILES per line to canonicalise structures and obtain molecular
formulae, molecular weights and InChIKeys. Salt stripping keeps the largest
fragment by molecular weight and reports removed fragments. An optional
SMARTS pattern adds a substructure-match result. Invalid structures are
reported per row; valid rows are still processed. Export results as CSV.

Combinatorial enumeration uses two reactant lists and a recipe's reaction
SMARTS to enumerate pairs and predict products. One list may be empty for
single-reactant transformations. Up to 500 inputs/combinations are supported.
The exported CSV is an exploration report; use the documented project-upload
format when submitting chemistry for synthesis.

Protocol explorer and maintenance
=================================

Open **Protocol files** on a displayed batch and select a batch protocol to download its archive or inspect
individual files. Choose an HTML artifact to interact with its plate grids
and transfer log. Scripts, compound orders, solvent preparations and other
archived files can be previewed and downloaded individually. Session
selectors expose decks, pipettes, tip racks, plates and columns. Select a
plate to inspect well contents and export a well-map CSV. HTML previews run
in a sandboxed iframe; archives are read without extraction to disk.

Maintenance lists empty OT project records and removes only listed entries
after confirmation. Projects that acquire protocols in the meantime are kept.
Infrastructure commands for database readiness and Celery startup remain
deployment responsibilities.

Opentrons equipment
===================

The **Opentrons** tab manages the shared catalogue of candidates for future
protocol generation. It starts with the bundled labware, pipettes and tip
racks. Edit a draft, choose **Validate draft**, then **Save configuration**.
Validation does not save anything. Concurrent edits are rejected rather than
overwriting a newer revision; reload the catalogue before retrying.

* **Labware:** enable/disable a candidate, set its API load name, plate roles,
  rows/columns, nominal well capacity (µL), maximum fill percentage,
  temperature limit (°C), reflux metadata, and optional aspiration-height
  calibration coefficients. Selection uses the usable capacity after the
  fill limit, and the temperature limit.
* **Pipettes:** set the API load name, left/right mount, single/eight-channel
  type, minimum/maximum volumes (µL), and compatible tip racks. Candidates
  on a mount are alternatives. Single- and multichannel candidates must use
  different mounts. Selection respects the smallest transfer and minimises
  the number of transfers; a large transfer may be split.
* **Tip racks:** set enabled status, API load name and supported volume range.
  Each enabled pipette needs an enabled, compatible rack covering its range.
  Rack compatibility is supplied by the operator, not inferred from shape.

Upload an Opentrons schema-version-2 JSON definition for custom labware or
tip racks. CAR derives and locks its load name and geometry, checks the
rectangular column-major well ordering and capacities, and embeds the
definition in generated Python scripts using ``load_labware_from_definition``.
Supported plates have at most 26 rows and 48 columns with equal-capacity
wells; tip tracking supports 96-tip racks (8 × 12). Other robot definition
features must remain compatible with the Opentrons API used by CAR. Review
the generated protocol in the Opentrons App against the actual hardware.
Without an uploaded definition, the load name must already be available to
the robot / Opentrons App. Definition uploads are limited to 1 MB; the entire
catalogue is limited to 2 MB. Export/import the catalogue as JSON for reuse.

Each new batch protocol stores its configuration revision and full catalogue
snapshot; the archive also includes ``equipment_configuration.json``.
Later catalogue edits do not change existing runs or archives. Completed
batch protocols are reused by the existing generation workflow. Clone a
batch to generate it again using new equipment settings. Older runs retain
the bundled defaults. **Restore bundled defaults in draft** changes only the
draft until validation and save.

This feature requires database migration ``0013_opentrons_configuration``.
After pulling it into a devcontainer, run ``python3 manage.py migrate`` in
``/container/src`` and restart Django and Celery, then refresh the frontend.

Workflow coverage
=================

.. list-table:: Backend workflows and web entry points
   :header-rows: 1

   * - Backend workflow
     - Web entry point
   * - Upload, validation, catalogue/PubChem enrichment
     - Existing project upload dialog
   * - Selection, batch cloning, failed reactions, exports
     - Existing project tables and batch navigation
   * - OT generation, custom starting plates, multichannel transfers
     - Existing Create OT Project dialog
   * - Recipe loading, non-destructive ingestion, versioning
     - Workbench → Recipes
   * - Templates, design matrices, variant generation and saving
     - Workbench → Condition screening
   * - Scale, recipe assignment, purchasing, action edits and resets
     - Projects → selected batch → Reactions → table summary, actions and filters
   * - Canonicalisation, desalting, properties, SMARTS, combinations
     - Workbench → Chemistry utilities
   * - Protocol assets, visualization, equipment and well maps
     - Projects → selected batch → Protocol files
   * - Orphan OT project cleanup
     - Workbench → Maintenance
   * - Available labware, custom definitions, pipettes and tip racks
     - Workbench → Opentrons

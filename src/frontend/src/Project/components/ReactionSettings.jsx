import React, { useEffect, useState } from 'react';
import {
  Alert,
  Box,
  Button,
  Dialog,
  DialogActions,
  DialogContent,
  DialogTitle,
  FormControlLabel,
  Stack,
  Switch,
  TextField,
  Tooltip,
  Typography,
} from '@mui/material';
import {
  api,
  Actions,
  Notice,
  QueryState,
  SelectField,
  useAction,
  useData,
} from '../../Workbench/shared';
import { ChemistryPreview } from '../../Workbench/ChemistryPreview';
import { ChemicalStructure } from '../../Images/ChemicalStructure';
import { reactionSmiles } from '../../Images/chemistry';
import { ProcedureEditor } from '../../Workbench/ProcedureEditor';
import { editRecipeInWorkbench } from '../../common/stores/workspaceStore';
import {
  latestRecipeOptions,
  reactionDraft,
  reactionPatch,
} from '../reactionEditing';

function SchemeThumbnail({ data, indicators }) {
  const [open, setOpen] = useState(false);
  const scheme = reactionSmiles(data);
  const title = `Reaction scheme for ${data.target.name}, method ${data.method_id}, step ${data.step}`;
  return (
    <>
      <Box
        sx={{ display: 'flex', alignItems: 'center', gap: 0.5, minWidth: 0 }}
      >
        <Tooltip title="Click to enlarge reaction scheme">
          <Button
            aria-label={`Enlarge ${title.toLowerCase()}`}
            onClick={() => setOpen(true)}
            sx={{ minWidth: 0, p: 0.25, flex: 1, height: 80 }}
          >
            <ChemicalStructure
              reaction={data}
              alt={title}
              width="100%"
              height={72}
            />
          </Button>
        </Tooltip>
        {indicators}
      </Box>
      <Dialog
        open={open}
        onClose={() => setOpen(false)}
        maxWidth="lg"
        fullWidth
        aria-label={title}
      >
        <DialogTitle>
          {data.target.name} · reaction scheme · step {data.step}
        </DialogTitle>
        <DialogContent>
          {scheme ? (
            <ChemistryPreview structures={[scheme]} kind="reaction-smiles" />
          ) : (
            <Alert severity="info">No reaction scheme is available.</Alert>
          )}
        </DialogContent>
        <DialogActions>
          <Button onClick={() => setOpen(false)}>Close enlarged scheme</Button>
        </DialogActions>
      </Dialog>
    </>
  );
}

function SettingsForm({ data, recipes, onInspect, indicators, unsuccessful }) {
  const action = useAction();
  const [draft, setDraft] = useState(() => reactionDraft(data));
  const [procedureOpen, setProcedureOpen] = useState(false);
  useEffect(() => {
    setDraft(reactionDraft(data));
  }, [data]);
  const patch = reactionPatch(data, draft);
  const chemistryLocked = data.generated || action.busy;
  const set = (key, value) => {
    action.setNotice(null);
    setDraft((current) => ({ ...current, [key]: value }));
  };
  const classes = [
    ...new Set([
      data.reaction_class,
      ...recipes.map((recipe) => recipe.reaction_class),
    ]),
  ].sort();
  const valid =
    Number(draft.concentration) > 0 &&
    Number(draft.volume) > 0 &&
    Number.isFinite(Number(draft.concentration)) &&
    Number.isFinite(Number(draft.volume)) &&
    (!('recipe_id' in patch) || Number(draft.recipe_id) > 0);
  return (
    <Stack
      spacing={0.75}
      sx={{
        p: 1,
        bgcolor: unsuccessful ? '#fff1f0' : 'background.paper',
        width: '100%',
        textAlign: 'left',
      }}
      role="group"
      aria-label={`Reaction settings for ${data.target.name}, method ${data.method_id}, step ${data.step}`}
    >
      {data.generated && (
        <Alert severity="info" sx={{ py: 0 }}>
          Clone this batch to change chemistry or scale. Control labels remain
          editable; existing protocols are preserved.
        </Alert>
      )}
      <Box
        sx={{
          display: 'grid',
          gridTemplateColumns: '200px minmax(0, 1fr)',
          columnGap: 1.5,
          rowGap: 0.75,
          alignItems: 'center',
        }}
      >
        <Box sx={{ gridRow: '1 / span 3', alignSelf: 'center' }}>
          <SchemeThumbnail data={data} indicators={indicators} />
        </Box>
        <Box
          sx={{
            display: 'grid',
            gridTemplateColumns:
              'minmax(100px, 1fr) minmax(120px, 1.2fr) 100px 95px 74px',
            gap: 1,
            alignItems: 'center',
            '& .MuiInputBase-root': { fontSize: '0.78rem' },
            '& .MuiInputLabel-root': { fontSize: '0.8rem' },
          }}
        >
          <SelectField
            label="Reaction class"
            value={draft.reaction_class}
            options={classes}
            disabled={chemistryLocked}
            sx={{ minWidth: 0 }}
            onChange={(value) => {
              action.setNotice(null);
              setDraft((current) => ({
                ...current,
                reaction_class: value,
                recipe_id: '',
              }));
            }}
          />
          <SelectField
            label="Recipe"
            value={draft.recipe_id}
            disabled={chemistryLocked}
            sx={{ minWidth: 0 }}
            options={recipes
              .filter(
                (recipe) => recipe.reaction_class === draft.reaction_class,
              )
              .map((recipe) => ({
                value: recipe.id,
                label: `${recipe.name} · v${recipe.version}`,
              }))}
            onChange={(value) => set('recipe_id', value)}
          />
          <TextField
            size="small"
            label="Conc. (mM)"
            type="number"
            inputProps={{
              min: 0.000001,
              step: 'any',
              'aria-label': 'Target concentration (mM)',
            }}
            value={draft.concentration}
            disabled={chemistryLocked}
            onChange={(event) => set('concentration', event.target.value)}
          />
          <TextField
            size="small"
            label="Volume (µL)"
            type="number"
            inputProps={{
              min: 0.000001,
              step: 'any',
              'aria-label': 'Target volume (µL)',
            }}
            value={draft.volume}
            disabled={chemistryLocked}
            onChange={(event) => set('volume', event.target.value)}
          />
          <Tooltip title="Control reaction — label only">
            <FormControlLabel
              label="Control"
              labelPlacement="top"
              sx={{
                m: 0,
                '& .MuiFormControlLabel-label': { fontSize: '0.72rem' },
              }}
              control={
                <Switch
                  size="small"
                  checked={draft.is_control}
                  disabled={action.busy}
                  inputProps={{ 'aria-label': 'Control reaction' }}
                  onChange={(_, value) => set('is_control', value)}
                />
              }
            />
          </Tooltip>
        </Box>
        <Typography
          variant="caption"
          color="text.secondary"
          sx={{ gridColumn: 2, fontSize: '0.65rem', lineHeight: 1.4 }}
        >
          Target scale applies to every method and step for {data.target.name}.
          Recipes use their latest version. Control is a label only.
        </Typography>
        <Box
          sx={{
            gridColumn: 2,
            '& .MuiButton-root': { fontSize: '0.7rem', minWidth: 0, px: 0.75 },
          }}
        >
          <Actions>
            <Button
              size="small"
              variant="contained"
              aria-label="Save reaction settings"
              disabled={action.busy || !valid || !Object.keys(patch).length}
              onClick={() =>
                action.run(
                  async () =>
                    (await api.patch(`reactions/${data.id}/settings/`, patch))
                      .data,
                  'Reaction settings saved.',
                )
              }
            >
              Save changes
            </Button>
            <Button
              size="small"
              disabled={action.busy}
              aria-label="Reset reaction settings"
              onClick={() => {
                action.setNotice(null);
                setDraft(reactionDraft(data));
              }}
            >
              Reset
            </Button>
            <Tooltip title="Edit the selected recipe in Workbench">
              <span>
                <Button
                  size="small"
                  aria-label="Edit recipe in Workbench"
                  disabled={!draft.recipe_id || action.busy}
                  onClick={() => editRecipeInWorkbench(draft.recipe_id)}
                >
                  Edit recipe
                </Button>
              </span>
            </Tooltip>
            <Button size="small" onClick={onInspect}>
              Compound details
            </Button>
            <Button
              size="small"
              aria-label={`${procedureOpen ? 'Hide' : 'Show'} calculated procedure`}
              onClick={() => setProcedureOpen((current) => !current)}
            >
              {procedureOpen ? 'Hide' : 'Show'} procedure
            </Button>
          </Actions>
        </Box>
      </Box>
      <Notice action={action} />
      {procedureOpen && <ProcedureEditor reactionId={data.id} />}
    </Stack>
  );
}

export function ReactionSettings({ reactionId, ...props }) {
  const query = useData(`reactions/${reactionId}/settings/`);
  const recipes = useData('recipes/');
  return (
    <Stack spacing={1} sx={{ width: '100%' }}>
      <QueryState query={query} />
      <QueryState query={recipes} />
      {query.data && recipes.data && (
        <SettingsForm
          data={query.data}
          recipes={latestRecipeOptions(recipes.data)}
          {...props}
        />
      )}
    </Stack>
  );
}

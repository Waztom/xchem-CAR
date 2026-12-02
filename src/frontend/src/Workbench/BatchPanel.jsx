import React, { useState } from 'react';
import {
  Alert,
  Button,
  Dialog,
  DialogActions,
  DialogContent,
  DialogTitle,
  Stack,
  TextField,
  Typography,
} from '@mui/material';
import {
  api,
  useData,
  useAction,
  QueryState,
  Notice,
  SelectField,
  Actions,
  DataTable,
  downloadCsv,
} from './shared';
import { useCurrentProjectStore } from '../common/stores/currentProjectStore';
import { ProcedureEditor } from './ProcedureEditor';

export function BatchPanel({ batch: scopedBatch, compact = false }) {
  const project = useCurrentProjectStore.useCurrentProject();
  const batches = useData(
    scopedBatch
      ? null
      : project
        ? `batches/?project_id=${project.id}`
        : 'batches/',
  );
  const recipes = useData('recipes/');
  const action = useAction();
  const [selectedBatchId, setBatchId] = useState('');
  const batchId = scopedBatch?.id || selectedBatchId;
  const details = useData(batchId ? `batches/${batchId}/workbench/` : null);
  const [concentration, setConcentration] = useState('10');
  const [volume, setVolume] = useState('100');
  const [group, setGroup] = useState('');
  const [recipeId, setRecipeId] = useState('');
  const [pending, setPending] = useState(null);
  const [reactionId, setReactionId] = useState('');
  const current = details.data?.reaction_groups[Number(group)];
  const configure = async () => {
    const result = await action.run(
      async () =>
        (await api.post(`batches/${batchId}/configure/`, pending.payload)).data,
      pending.message,
    );
    if (result) {
      setPending(null);
      details.refetch();
    }
  };
  return (
    <Stack spacing={compact ? 2 : 3}>
      <Typography variant={compact ? 'h6' : 'h5'}>
        {compact ? 'Batch-wide settings' : 'Batch settings and materials'}
      </Typography>
      <Typography>
        Set synthesis scale, switch recipes, and export the reactants needed for
        a batch. Chemistry changes clear calculated actions so they are rebuilt
        on the next protocol generation. Clone batches that already have
        protocols before changing chemistry.
      </Typography>
      <QueryState query={batches} />
      <QueryState query={recipes} />
      {!scopedBatch && (
        <SelectField
          label={project ? `Batch in ${project.name}` : 'Batch'}
          value={batchId}
          onChange={(id) => {
            setBatchId(id);
            setGroup('');
            setRecipeId('');
            setReactionId('');
            action.setNotice(null);
          }}
          options={(batches.data || []).map((batch) => ({
            value: batch.id,
            label: `${batch.batchtag} (#${batch.id})`,
          }))}
        />
      )}
      {!!batchId && <QueryState query={details} />}
      {batchId && details.data && (
        <>
          <Typography variant="h6">Target scale</Typography>
          <Actions>
            <TextField
              size="small"
              label="Concentration (mM)"
              type="number"
              inputProps={{ min: 0, step: 'any' }}
              value={concentration}
              onChange={(e) => setConcentration(e.target.value)}
            />
            <TextField
              size="small"
              label="Volume (µL)"
              type="number"
              inputProps={{ min: 0, step: 'any' }}
              value={volume}
              onChange={(e) => setVolume(e.target.value)}
            />
            <Button
              disabled={
                action.busy ||
                !(Number(concentration) > 0 && Number(volume) > 0)
              }
              onClick={() =>
                setPending({
                  title: 'Update every target in this batch?',
                  message: 'Target scale updated; calculated actions cleared.',
                  payload: {
                    operation: 'scale',
                    concentration: Number(concentration),
                    volume: Number(volume),
                  },
                })
              }
            >
              Apply target scale
            </Button>
          </Actions>
          {!compact && <DataTable rows={details.data.targets} />}
          <Typography variant="h6">Recipe assignment</Typography>
          <Actions>
            <SelectField
              label="Reaction class / current recipe"
              value={group}
              onChange={(value) => {
                setGroup(value);
                setRecipeId('');
              }}
              options={details.data.reaction_groups.map((item, index) => ({
                value: String(index),
                label: `${item.reactionclass} / ${item.recipe}`,
              }))}
            />
            <SelectField
              label="Replacement recipe"
              value={recipeId}
              onChange={setRecipeId}
              options={(recipes.data || [])
                .filter(
                  (recipe, index, items) =>
                    recipe.reaction_class === current?.reactionclass &&
                    items.findIndex(
                      (item) =>
                        item.reaction_class === recipe.reaction_class &&
                        item.name === recipe.name,
                    ) === index,
                )
                .map((recipe) => ({
                  value: recipe.id,
                  label: `${recipe.name} · v${recipe.version}`,
                }))}
            />
            <Button
              disabled={action.busy || !current || !recipeId}
              onClick={() =>
                setPending({
                  title: 'Replace this recipe across matching reactions?',
                  message:
                    'Recipe assignment updated; calculated actions cleared.',
                  payload: {
                    operation: 'recipe',
                    reaction_class: current.reactionclass,
                    current_recipe: current.recipe,
                    recipe_id: recipeId,
                  },
                })
              }
            >
              Assign recipe
            </Button>
          </Actions>
          <Typography variant="h6">Materials to purchase</Typography>
          <Actions>
            <Button
              disabled={!details.data.reactants_to_buy.length}
              onClick={() =>
                downloadCsv(
                  details.data.reactants_to_buy.map((smiles) => ({ smiles })),
                  'reactants-to-purchase.csv',
                )
              }
            >
              Download reactant SMILES CSV
            </Button>
          </Actions>
          <details>
            <summary>
              Show materials to purchase ({details.data.reactants_to_buy.length}
              )
            </summary>
            <DataTable
              rows={details.data.reactants_to_buy.map((smiles) => ({ smiles }))}
            />
          </details>
          <Typography variant="h6">Advanced batch controls</Typography>
          {!compact && (
            <SelectField
              label="Inspect calculated reaction procedure"
              value={reactionId}
              onChange={setReactionId}
              options={details.data.reactions.map((item) => ({
                value: item.id,
                label: `${item.method_id__target_id__name || 'Target'} · method #${item.method_id} · step ${item.number} · ${item.reactionclass} (${item.recipe})`,
              }))}
            />
          )}
          {!!reactionId && (
            <ProcedureEditor key={reactionId} reactionId={reactionId} />
          )}
          <Alert severity="info">
            Marking methods as OT compatible is a manual override of the
            compatibility flag. Review the reaction procedures before using it.
          </Alert>
          <Actions>
            <Button
              disabled={action.busy}
              onClick={() =>
                setPending({
                  title: 'Mark all methods in this batch as OT compatible?',
                  message: 'Methods marked as OT compatible.',
                  payload: { operation: 'ot_compatible' },
                })
              }
            >
              Mark methods OT compatible
            </Button>
            <Button
              color="warning"
              disabled={action.busy}
              onClick={() =>
                setPending({
                  title: 'Reset all calculated actions for this batch?',
                  message:
                    'Calculated actions cleared. They will be rebuilt during protocol generation.',
                  payload: { operation: 'reset_actions' },
                })
              }
            >
              Reset calculated actions
            </Button>
          </Actions>
        </>
      )}
      <Notice action={action} />
      <Dialog open={!!pending} onClose={() => !action.busy && setPending(null)}>
        <DialogTitle>{pending?.title}</DialogTitle>
        <DialogContent>
          The change applies to the selected batch. Existing generated protocols
          are preserved.
        </DialogContent>
        <DialogActions>
          <Button disabled={action.busy} onClick={() => setPending(null)}>
            Cancel
          </Button>
          <Button disabled={action.busy} onClick={configure}>
            Apply change
          </Button>
        </DialogActions>
      </Dialog>
    </Stack>
  );
}

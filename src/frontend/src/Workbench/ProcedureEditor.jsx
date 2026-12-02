import React, { useState } from 'react';
import {
  Alert,
  Button,
  Checkbox,
  FormControlLabel,
  MenuItem,
  Stack,
  TextField,
  Typography,
} from '@mui/material';
import { api, useData, useAction, Notice, QueryState, Actions } from './shared';

function RecordEditor({ resource, record, reactionId, onSaved }) {
  const action = useAction();
  const [draft, setDraft] = useState(record);
  const [editing, setEditing] = useState(false);
  return (
    <Stack
      spacing={2}
      sx={{ border: '1px solid', borderColor: 'divider', p: 2 }}
    >
      <Typography variant="subtitle2">
        {resource.label} #{record.id} ·{' '}
        {resource.key === 'sessions'
          ? `session ${record.sessionnumber}`
          : `session #${record.actionsession_id} · action ${record.number}`}
      </Typography>
      {editing ? (
        <Actions>
          {resource.fields.map((field) =>
            field.type === 'boolean' ? (
              <FormControlLabel
                key={field.key}
                label={field.key}
                control={
                  <Checkbox
                    checked={!!draft[field.key]}
                    onChange={(e) =>
                      setDraft({ ...draft, [field.key]: e.target.checked })
                    }
                  />
                }
              />
            ) : (
              <TextField
                key={field.key}
                label={field.key.replaceAll('_', ' ')}
                size="small"
                value={draft[field.key] ?? ''}
                type={field.type === 'number' ? 'number' : undefined}
                select={!!field.choices}
                inputProps={
                  field.type === 'number' ? { step: 'any' } : undefined
                }
                onChange={(e) =>
                  setDraft({
                    ...draft,
                    [field.key]:
                      e.target.value === '' && field.nullable
                        ? null
                        : field.type === 'number'
                          ? Number(e.target.value)
                          : e.target.value,
                  })
                }
              >
                {field.choices && [
                  field.nullable && (
                    <MenuItem key="none" value="">
                      None
                    </MenuItem>
                  ),
                  ...field.choices.map((choice) => (
                    <MenuItem key={choice} value={choice}>
                      {choice}
                    </MenuItem>
                  )),
                ]}
              </TextField>
            ),
          )}
        </Actions>
      ) : (
        <Typography
          component="pre"
          sx={{
            whiteSpace: 'pre-wrap',
            overflowWrap: 'anywhere',
            fontSize: 12,
          }}
        >
          {resource.fields
            .map((field) => `${field.key}: ${record[field.key] ?? '—'}`)
            .join('\n')}
        </Typography>
      )}
      <Actions>
        {editing ? (
          <>
            <Button
              disabled={action.busy}
              onClick={async () => {
                const values = Object.fromEntries(
                  resource.fields.map((field) => [field.key, draft[field.key]]),
                );
                const result = await action.run(
                  async () =>
                    (
                      await api.patch(`reactions/${reactionId}/procedure/`, {
                        resource: resource.key,
                        id: record.id,
                        values,
                      })
                    ).data,
                  'Procedure updated.',
                );
                if (result) {
                  setEditing(false);
                  onSaved();
                }
              }}
            >
              Save parameters
            </Button>
            <Button
              disabled={action.busy}
              onClick={() => {
                setDraft(record);
                setEditing(false);
              }}
            >
              Cancel
            </Button>
          </>
        ) : (
          <Button
            onClick={() => {
              setDraft(record);
              setEditing(true);
            }}
          >
            Edit parameters
          </Button>
        )}
      </Actions>
      <Notice action={action} />
    </Stack>
  );
}

export function ProcedureEditor({ reactionId }) {
  const procedure = useData(`reactions/${reactionId}/procedure/`);
  const action = useAction();
  return (
    <Stack spacing={2}>
      <QueryState query={procedure} />
      {procedure.data &&
        !procedure.data.some((resource) => resource.records.length) && (
          <>
            <Alert severity="info">
              No calculated actions exist yet. Calculate this reaction’s
              procedure from its assigned recipe to inspect amounts and edit
              individual parameters before protocol generation.
            </Alert>
            <Button
              disabled={action.busy}
              onClick={async () => {
                const result = await action.run(
                  async () =>
                    (await api.post(`reactions/${reactionId}/calculate/`)).data,
                  'Reaction actions calculated.',
                );
                if (result) procedure.refetch();
              }}
            >
              Calculate reaction actions
            </Button>
          </>
        )}
      <Notice action={action} />
      {(procedure.data || [])
        .filter((resource) => resource.records.length)
        .map((resource) => (
          <details key={resource.key}>
            <summary>
              {resource.label} ({resource.records.length})
            </summary>
            <Stack spacing={2} sx={{ pt: 2 }}>
              {resource.records.map((record) => (
                <RecordEditor
                  key={record.id}
                  resource={resource}
                  record={record}
                  reactionId={reactionId}
                  onSaved={() => procedure.refetch()}
                />
              ))}
            </Stack>
          </details>
        ))}
    </Stack>
  );
}

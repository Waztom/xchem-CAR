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
import { useQueryClient } from 'react-query';
import { axiosPatch } from '../../../common/utils/axiosFunctions';
import { getProjectsQueryKey } from '../../../common/api/projectsQueryKeys';
import {
  setCurrentProject,
  useCurrentProjectStore,
} from '../../../common/stores/currentProjectStore';
import { useGlobalSnackbar } from '../../../common/hooks/useGlobalSnackbar';
import {
  projectFields,
  projectDraft,
  projectPatch,
  projectErrors,
  projectDate,
} from '../../projectPresentation';

function DetailsForm({ project, onClose }) {
  const [draft, setDraft] = useState(() => projectDraft(project));
  const [busy, setBusy] = useState(false);
  const [error, setError] = useState('');
  const client = useQueryClient();
  const { enqueueSnackbarSuccess } = useGlobalSnackbar();
  const patch = projectPatch(project, draft);
  const errors = projectErrors(project, draft);
  const canSave =
    !busy && Object.keys(patch).length > 0 && !Object.keys(errors).length;
  const save = async (event) => {
    event.preventDefault();
    if (!canSave) return;
    setBusy(true);
    setError('');
    try {
      const saved = await axiosPatch(`/projects/${project.id}/`, patch);
      const key = [getProjectsQueryKey()[0]];
      client.setQueriesData(key, (projects) =>
        Array.isArray(projects)
          ? projects.map((item) => (item.id === saved.id ? saved : item))
          : projects,
      );
      const selected = useCurrentProjectStore.getState().currentProject;
      // Updating metadata for the selected ID must not reset its batch view.
      if (selected?.id === saved.id)
        setCurrentProject({ ...selected, ...saved });
      client.invalidateQueries(key);
      enqueueSnackbarSuccess('Project details saved.');
      onClose();
    } catch (failure) {
      const data = failure.response?.data;
      setError(
        typeof data === 'string'
          ? data
          : Object.values(data || {})
              .flat()
              .join(' ') || failure.message,
      );
    } finally {
      setBusy(false);
    }
  };
  return (
    <Dialog
      open
      onClose={busy ? undefined : onClose}
      fullWidth
      maxWidth="sm"
      aria-labelledby="project-details-title"
    >
      <DialogTitle id="project-details-title">Project details</DialogTitle>
      <DialogContent dividers>
        <Stack
          component="form"
          id="project-details-form"
          onSubmit={save}
          spacing={2}
          noValidate
        >
          {projectFields.map(({ name, label, maxLength }) => (
            <TextField
              key={name}
              label={label}
              value={draft[name]}
              size="small"
              required={name === 'name' || !!project[name]}
              disabled={busy}
              inputProps={{ maxLength }}
              error={!!errors[name]}
              helperText={errors[name]}
              onChange={(event) => {
                setDraft((current) => ({
                  ...current,
                  [name]: event.target.value,
                }));
                setError('');
              }}
            />
          ))}
          <Typography variant="body2" color="text.secondary">
            Created: {projectDate(project.init_date)}
          </Typography>
          {error && <Alert severity="error">{error}</Alert>}
        </Stack>
      </DialogContent>
      <DialogActions>
        <Button onClick={onClose} disabled={busy}>
          Cancel
        </Button>
        <Button
          type="submit"
          form="project-details-form"
          variant="contained"
          disabled={!canSave}
        >
          {busy ? 'Saving…' : 'Save project details'}
        </Button>
      </DialogActions>
    </Dialog>
  );
}

export function ProjectDetailsDialog({ project, onClose }) {
  return project ? (
    <DetailsForm key={project.id} project={project} onClose={onClose} />
  ) : null;
}

import React, { useState } from 'react';
import {
  Button,
  Dialog,
  DialogActions,
  DialogContent,
  DialogTitle,
  Stack,
  Typography,
} from '@mui/material';
import {
  api,
  useData,
  useAction,
  QueryState,
  Notice,
  DataTable,
} from './shared';

export function MaintenancePanel() {
  const orphans = useData('maintenance/orphan-protocols/');
  const action = useAction();
  const [confirm, setConfirm] = useState(false);
  return (
    <Stack spacing={3}>
      <Typography variant="h5">Maintenance</Typography>
      <Typography>
        Remove empty OT project records left after their batch protocols were
        deleted. Only the empty records listed below will be removed.
      </Typography>
      <QueryState query={orphans} />
      {orphans.data && <DataTable rows={orphans.data} />}
      <Button
        color="warning"
        disabled={action.busy || !orphans.data?.length}
        onClick={() => setConfirm(true)}
      >
        Remove listed empty OT projects
      </Button>
      <Notice action={action} />
      <Dialog open={confirm} onClose={() => !action.busy && setConfirm(false)}>
        <DialogTitle>
          Remove {orphans.data?.length} empty OT projects?
        </DialogTitle>
        <DialogContent>
          Projects that now contain batch protocols will be kept.
        </DialogContent>
        <DialogActions>
          <Button disabled={action.busy} onClick={() => setConfirm(false)}>
            Cancel
          </Button>
          <Button
            disabled={action.busy}
            onClick={async () => {
              const result = await action.run(
                async () =>
                  (
                    await api.post('maintenance/orphan-protocols/', {
                      ids: orphans.data.map((item) => item.id),
                    })
                  ).data,
                'Empty OT projects removed.',
              );
              if (result) setConfirm(false);
            }}
          >
            Remove empty records
          </Button>
        </DialogActions>
      </Dialog>
    </Stack>
  );
}

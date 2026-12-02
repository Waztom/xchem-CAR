import React, { useState } from 'react';
import { Button, Toolbar, Typography } from '@mui/material';
import { CreateOTProjectButton } from './components/CreateOTProjectButton';
import { LayoutSwitch } from './components/LayoutSwitch/LayoutSwitch';
import { ProjectDetailsDialog } from '../ProjectDetailsDialog/ProjectDetailsDialog';
import {
  setNavigationDisplayed,
  setProjectViewDisplayed,
  useLayoutStore,
} from '../../../common/stores/layoutStore';
import {
  setCurrentProject,
  useCurrentProjectStore,
} from '../../../common/stores/currentProjectStore';

export function ProjectsToolbar() {
  const project = useCurrentProjectStore.useCurrentProject();
  const navigation = useLayoutStore.useNavigation();
  const projectView = useLayoutStore.useProjectView();
  const [detailsOpen, setDetailsOpen] = useState(false);
  return (
    <>
      <Toolbar
        variant="dense"
        sx={{
          gap: 1,
          flexWrap: 'wrap',
          bgcolor: 'background.paper',
          borderBottom: 1,
          borderColor: 'divider',
        }}
        aria-label="Project tools"
      >
        {project ? (
          <CreateOTProjectButton />
        ) : (
          <Button disabled>Create OT Protocol</Button>
        )}
        {project && (
          <>
            <Button onClick={() => setCurrentProject(null)}>
              All projects
            </Button>
            <Button onClick={() => setDetailsOpen(true)}>
              Project details
            </Button>
            <LayoutSwitch
              checked={navigation}
              onChange={setNavigationDisplayed}
              label="Navigation"
            />
            <LayoutSwitch
              checked={projectView}
              onChange={setProjectViewDisplayed}
              label="Project view"
            />
            <Typography variant="body2" sx={{ ml: 'auto' }}>
              {project.name}
            </Typography>
          </>
        )}
      </Toolbar>
      <ProjectDetailsDialog
        project={detailsOpen ? project : null}
        onClose={() => setDetailsOpen(false)}
      />
    </>
  );
}

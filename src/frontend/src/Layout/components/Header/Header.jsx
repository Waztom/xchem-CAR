import React from 'react';
import { AppBar, Toolbar, Typography, Button } from '@mui/material';
import { styled } from '@mui/material/styles';
import { setCurrentProject } from '../../../common/stores/currentProjectStore';
import {
  showProjects,
  showWorkbench,
  useWorkspaceStore,
} from '../../../common/stores/workspaceStore';

const StyledToolbar = styled(Toolbar)(({ theme }) => ({
  gap: theme.spacing(),
  '& button, a': {
    color: `${theme.palette.common.white} !important`,
  },
}));

const StyledHeading = styled(Button)(() => ({
  textTransform: 'none',
}));

export const Header = () => {
  const area = useWorkspaceStore((state) => state.area);

  return (
    <AppBar position="static">
      <StyledToolbar>
        <StyledHeading
          onClick={() => {
            setCurrentProject(null);
            showProjects();
          }}
          disableRipple
        >
          <Typography variant="h6" component="h1">
            Chemist Assisted Robotics
          </Typography>
        </StyledHeading>
        <Button
          aria-current={area === 'projects' ? 'page' : undefined}
          variant={area === 'projects' ? 'outlined' : 'text'}
          onClick={showProjects}
        >
          Projects
        </Button>
        <Button
          aria-current={area === 'workbench' ? 'page' : undefined}
          variant={area === 'workbench' ? 'outlined' : 'text'}
          onClick={showWorkbench}
        >
          Workbench
        </Button>
      </StyledToolbar>
    </AppBar>
  );
};

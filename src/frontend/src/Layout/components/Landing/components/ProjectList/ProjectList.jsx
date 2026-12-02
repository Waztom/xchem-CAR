import React, { useState } from 'react';
import {
  Accordion,
  AccordionDetails,
  AccordionSummary,
  CircularProgress,
  IconButton,
  List,
  ListItem,
  ListItemButton,
  ListItemText,
  Stack,
  TextField,
  Tooltip,
  Typography,
} from '@mui/material';
import { DeleteForever, ExpandMore, InfoOutlined } from '@mui/icons-material';
import { SuspenseWithBoundary } from '../../../../../common/components/SuspenseWithBoundary';
import { requestDeleteProject } from '../../../../stores/deleteProjectDialogStore';
import { DeleteProjectDialog } from '../../../DeleteProjectDialog';
import { setCurrentProject } from '../../../../../common/stores/currentProjectStore';
import { useGetProjects } from '../../../../../common/hooks/useGetProjects';
import { useTemporaryId } from '../../../../../common/hooks/useTemporaryId';
import { ProjectDetailsDialog } from '../../../ProjectDetailsDialog/ProjectDetailsDialog';
import { groupProjects, projectDate } from '../../../../projectPresentation';

const ProjectListContent = () => {
  const { data: projects = [] } = useGetProjects();
  const { isTemporaryId } = useTemporaryId();
  const [search, setSearch] = useState('');
  const [details, setDetails] = useState(null);
  const groups = groupProjects(projects, search);
  const count = groups.reduce(
    (total, group) => total + group.projects.length,
    0,
  );
  return (
    <Stack spacing={1} sx={{ p: 2 }}>
      <TextField
        label="Search projects"
        type="search"
        size="small"
        fullWidth
        value={search}
        onChange={(event) => setSearch(event.target.value)}
        helperText="Search by project, protein, submitter or organisation"
      />
      <Typography variant="body2" color="text.secondary" role="status">
        {count} of {projects.length} projects
      </Typography>
      {!groups.length && (
        <Typography color="text.secondary">
          {projects.length
            ? 'No projects match your search.'
            : 'No projects found.'}
        </Typography>
      )}
      {groups.map((group) => (
        <Accordion
          key={`${search.trim().toLowerCase()}:${group.key}`}
          defaultExpanded
          disableGutters
        >
          <AccordionSummary expandIcon={<ExpandMore />}>
            <Typography
              component="h3"
              variant="subtitle1"
              sx={{ flex: 1, overflowWrap: 'anywhere' }}
            >
              {group.name}
            </Typography>
            <Typography variant="body2" color="text.secondary" sx={{ mr: 1 }}>
              {group.projects.length}{' '}
              {group.projects.length === 1 ? 'project' : 'projects'}
            </Typography>
          </AccordionSummary>
          <AccordionDetails sx={{ p: 0 }}>
            <List disablePadding>
              {group.projects.map((project) => (
                <ListItem
                  key={project.id}
                  disablePadding
                  secondaryAction={
                    isTemporaryId(project.id) ? (
                      <CircularProgress
                        size={24}
                        aria-label="Creating project"
                      />
                    ) : (
                      <Stack direction="row" spacing={0.5}>
                        <Tooltip title="View and edit project details">
                          <IconButton
                            size="small"
                            aria-label={`Details for ${project.name}`}
                            onClick={() => setDetails(project)}
                          >
                            <InfoOutlined />
                          </IconButton>
                        </Tooltip>
                        <Tooltip title="Delete project">
                          <IconButton
                            size="small"
                            color="error"
                            aria-label="delete-project"
                            onClick={() => requestDeleteProject(project)}
                          >
                            <DeleteForever />
                          </IconButton>
                        </Tooltip>
                      </Stack>
                    )
                  }
                >
                  <ListItemButton
                    disabled={isTemporaryId(project.id)}
                    aria-label={`Open project ${project.name}`}
                    onClick={() => setCurrentProject(project)}
                    sx={{ pr: 12 }}
                  >
                    <ListItemText
                      primary={project.name}
                      primaryTypographyProps={{
                        sx: { overflowWrap: 'anywhere' },
                      }}
                      secondary={[
                        project.submittername,
                        project.submitterorganisation,
                        project.init_date &&
                          `Created ${projectDate(project.init_date)}`,
                      ]
                        .filter(Boolean)
                        .join(' · ')}
                    />
                  </ListItemButton>
                </ListItem>
              ))}
            </List>
          </AccordionDetails>
        </Accordion>
      ))}
      <ProjectDetailsDialog
        project={details}
        onClose={() => setDetails(null)}
      />
    </Stack>
  );
};

const LoadingFallback = () => (
  <Stack direction="row" spacing={1} sx={{ p: 2 }}>
    <CircularProgress size={24} />
    <Typography>Loading projects…</Typography>
  </Stack>
);
const ErrorFallback = ({ error }) => (
  <Typography sx={{ p: 2 }} color="error">
    Error loading projects: {error.message}
  </Typography>
);

export const ProjectList = () => (
  <SuspenseWithBoundary
    fallback={<LoadingFallback />}
    ErrorFallbackComponent={ErrorFallback}
  >
    <ProjectListContent />
    <DeleteProjectDialog />
  </SuspenseWithBoundary>
);

import React, { useId } from 'react';
import {
  Accordion,
  AccordionDetails,
  AccordionSummary,
  Box,
  CircularProgress,
  Stack,
  Tooltip,
  Typography,
} from '@mui/material';
import ExpandMoreIcon from '@mui/icons-material/ExpandMore';
import ScienceOutlinedIcon from '@mui/icons-material/ScienceOutlined';
import WarningAmberIcon from '@mui/icons-material/WarningAmber';
import { useDepictions } from './useDepictions';
import { actionSummary, materialStructure } from './recipePresentation';

function StructureThumbnail({ action }) {
  const { text: material, kind } = materialStructure(action);
  const { text, current } = useDepictions([material], kind, true);
  const drawing = current?.drawings?.[0];
  const error = current?.error || drawing?.error;
  return (
    <Tooltip
      title={
        error ||
        (text
          ? `${kind.toUpperCase()}: ${text}`
          : 'No material structure specified')
      }
    >
      <Box
        component="span"
        sx={{
          display: 'flex',
          alignItems: 'center',
          justifyContent: 'center',
          width: { xs: 84, sm: 132 },
          height: 78,
          flexShrink: 0,
          borderRadius: 1,
          bgcolor: text ? '#fff' : 'action.hover',
          overflow: 'hidden',
        }}
      >
        {!text ? (
          <ScienceOutlinedIcon color="action" />
        ) : !current ? (
          <CircularProgress size={20} aria-label="Drawing material structure" />
        ) : error ? (
          <WarningAmberIcon
            color="warning"
            titleAccess="Check material structure"
          />
        ) : (
          <Box
            component="img"
            src={`data:image/svg+xml;charset=utf-8,${encodeURIComponent(drawing.svg)}`}
            alt={`${kind.toUpperCase()} material structure`}
            sx={{ width: '100%', height: '100%', objectFit: 'contain' }}
          />
        )}
      </Box>
    </Tooltip>
  );
}

export function RecipeActionCard({
  action,
  index,
  expanded,
  onToggle,
  children,
}) {
  const id = useId();
  const summary = actionSummary(action);
  return (
    <Accordion
      expanded={expanded}
      onChange={(_, next) => onToggle(next)}
      disableGutters
      TransitionProps={{ unmountOnExit: true }}
      sx={{
        border: '1px solid',
        borderColor: 'divider',
        borderRadius: '4px !important',
        boxShadow: 'none',
        '&:before': { display: 'none' },
        overflow: 'hidden',
      }}
    >
      <AccordionSummary
        id={`${id}-heading`}
        aria-controls={`${id}-details`}
        expandIcon={<ExpandMoreIcon />}
        sx={{
          bgcolor: 'action.hover',
          '& .MuiAccordionSummary-content': {
            my: '12px !important',
            minWidth: 0,
          },
        }}
      >
        <Stack
          direction="row"
          spacing={2}
          alignItems="center"
          sx={{ minWidth: 0, width: '100%' }}
        >
          <StructureThumbnail action={action} />
          <Stack spacing={0.5} sx={{ minWidth: 0 }}>
            <Typography variant="subtitle2">
              {index + 1}. {summary.title}
            </Typography>
            {!!summary.details && (
              <Typography
                variant="body2"
                color="text.secondary"
                sx={{ overflowWrap: 'anywhere' }}
              >
                {summary.details}
              </Typography>
            )}
            <Typography variant="caption" color="text.secondary">
              {summary.route}
            </Typography>
          </Stack>
        </Stack>
      </AccordionSummary>
      <AccordionDetails id={`${id}-details`} sx={{ pt: 2 }}>
        <Stack spacing={2}>{children}</Stack>
      </AccordionDetails>
    </Accordion>
  );
}

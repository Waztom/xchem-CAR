import React from 'react';
import { Alert, Box, LinearProgress, Stack, Typography } from '@mui/material';
import { useDepictions } from './useDepictions';

export function ChemistryPreview({
  structures = [],
  kind = 'reaction',
  compact = false,
}) {
  const { text, current } = useDepictions(structures, kind);
  const isReaction = kind === 'reaction' || kind === 'reaction-smiles';
  return (
    <Box
      sx={{
        border: '1px solid',
        borderColor: 'divider',
        borderRadius: 1,
        p: 2,
        bgcolor: 'background.paper',
      }}
      aria-label="Chemistry preview"
      aria-live="polite"
      aria-busy={!!text && !current}
    >
      <Stack spacing={1}>
        <Typography variant="subtitle2">
          {isReaction ? 'Reaction chemistry' : 'Material structure'}
        </Typography>
        {!text ? (
          <Typography color="text.secondary" variant="body2">
            Enter{' '}
            {isReaction
              ? kind === 'reaction'
                ? 'reaction SMARTS'
                : 'reaction SMILES'
              : kind.toUpperCase()}{' '}
            to see a live structure preview.
          </Typography>
        ) : !current ? (
          <>
            <LinearProgress />
            <Typography variant="caption">Updating structure…</Typography>
          </>
        ) : current.error ? (
          <Alert severity="error">{current.error}</Alert>
        ) : (
          current.drawings.map((drawing, index) =>
            drawing.error ? (
              <Alert severity="warning" key={index}>
                Line {index + 1}: {drawing.error}
              </Alert>
            ) : (
              <Box
                key={index}
                sx={{
                  display: 'grid',
                  gap: 2,
                  alignItems: 'center',
                  gridTemplateColumns: {
                    xs: 'minmax(0, 1fr)',
                    md: drawing.legend?.length
                      ? 'minmax(0, 1fr) 260px'
                      : 'minmax(0, 1fr)',
                  },
                }}
              >
                <Box
                  component="img"
                  alt={`${isReaction ? (kind === 'reaction' ? 'Reaction SMARTS' : 'Reaction') : 'Material'} skeletal structure ${index + 1}`}
                  src={`data:image/svg+xml;charset=utf-8,${encodeURIComponent(drawing.svg)}`}
                  sx={{
                    width: '100%',
                    height: compact ? 150 : { xs: 160, md: 200 },
                    objectFit: 'contain',
                    bgcolor: '#fff',
                  }}
                />
                {!!drawing.legend?.length && (
                  <Stack
                    spacing={1}
                    sx={{
                      borderLeft: { md: '1px solid' },
                      borderColor: { md: 'divider' },
                      pl: { md: 2 },
                    }}
                  >
                    <Typography variant="caption" color="text.secondary">
                      QUERY LEGEND
                    </Typography>
                    {drawing.legend.map((entry) => (
                      <Box key={entry.label}>
                        <Typography variant="body2">
                          {entry.label}
                          {entry.description ? ` · ${entry.description}` : ''}
                        </Typography>
                        <Typography
                          component="code"
                          variant="caption"
                          sx={{ overflowWrap: 'anywhere' }}
                        >
                          {entry.smarts}
                        </Typography>
                      </Box>
                    ))}
                  </Stack>
                )}
              </Box>
            ),
          )
        )}
        {!compact && text && (
          <Typography variant="caption" color="text.secondary">
            {kind === 'reaction-smiles'
              ? 'Live reaction depiction from the stored reactant and product SMILES.'
              : 'Live query depiction · q labels link to SMARTS constraints in the legend; colon numbers identify mapped atoms.'}
          </Typography>
        )}
      </Stack>
    </Box>
  );
}

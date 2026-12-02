import React from 'react';
import { Box, CircularProgress, Typography } from '@mui/material';
import { useDepictions } from '../Workbench/useDepictions';
import { reactionSmiles } from './chemistry';

// Reuse the Workbench endpoint and query cache instead of stored media URLs.
export function ChemicalStructure({
  value = '',
  kind = 'smiles',
  reaction,
  alt = 'Chemical structure',
  width = 120,
  height = 60,
  className,
  style,
}) {
  const structure = reaction ? reactionSmiles(reaction) : value;
  const { text, current } = useDepictions(
    [structure],
    reaction ? 'reaction-smiles' : kind,
    true,
  );
  const drawing = current?.drawings?.[0];
  const error = current?.error || drawing?.error;
  return (
    <Box
      component="span"
      className={className}
      style={style}
      sx={{
        display: 'inline-flex',
        alignItems: 'center',
        justifyContent: 'center',
        width,
        height,
        maxWidth: '100%',
        flexShrink: 0,
        verticalAlign: 'middle',
      }}
    >
      {!text || error ? (
        <Typography
          component="span"
          variant="caption"
          color="text.secondary"
          role={error ? 'status' : undefined}
          title={error || 'No structure specified'}
        >
          {error ? 'Structure unavailable' : 'No structure'}
        </Typography>
      ) : !drawing ? (
        <CircularProgress size={18} aria-label={`Drawing ${alt}`} />
      ) : (
        <Box
          component="img"
          alt={alt}
          src={`data:image/svg+xml;charset=utf-8,${encodeURIComponent(drawing.svg)}`}
          sx={{
            width: '100%',
            height: '100%',
            objectFit: 'contain',
            mixBlendMode: 'multiply',
          }}
        />
      )}
    </Box>
  );
}

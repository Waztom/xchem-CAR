import React from 'react';
import {
  InputAdornment,
  MenuItem,
  Select,
  TextField,
  Typography,
} from '@mui/material';

import { unitLabels } from './recipePresentation';

export function ValueUnitField({
  label,
  value,
  onChange,
  unit,
  onUnitChange,
  units,
  unitLabel,
}) {
  return (
    <TextField
      size="small"
      fullWidth
      type="number"
      label={label}
      value={value ?? ''}
      onChange={(event) =>
        onChange(event.target.value === '' ? null : Number(event.target.value))
      }
      inputProps={{ step: 'any' }}
      InputProps={{
        endAdornment: (
          <InputAdornment position="end">
            {units ? (
              <Select
                variant="standard"
                disableUnderline
                value={unit ?? ''}
                onChange={(event) => onUnitChange(event.target.value || null)}
                inputProps={{ 'aria-label': unitLabel }}
                sx={{
                  minWidth: 62,
                  fontSize: '0.875rem',
                  '& .MuiSelect-select': { py: 0.5 },
                }}
              >
                <MenuItem value="">None</MenuItem>
                {units.map((option) => (
                  <MenuItem key={option} value={option}>
                    {unitLabels[option] || option}
                  </MenuItem>
                ))}
              </Select>
            ) : (
              <Typography variant="body2" color="text.secondary">
                {unitLabels[unit] || unit}
              </Typography>
            )}
          </InputAdornment>
        ),
      }}
    />
  );
}

import React from 'react';
import {
  Box,
  FormControlLabel,
  MenuItem,
  Slider,
  Stack,
  Switch,
  TextField,
  Typography,
} from '@mui/material';
import { Actions } from './shared';
import {
  evenlySpaced,
  initialVariable,
  variableDetails,
} from './screeningDesign';

export function ScreeningVariables({
  template,
  document,
  variables,
  onChange,
}) {
  return (
    <Stack spacing={2}>
      {Object.keys(template.variables || {}).map((name) => {
        const details = variableDetails(template, document, name);
        const config = variables[name] || initialVariable(details);
        const update = (next) =>
          onChange({ ...variables, [name]: { ...config, ...next } });
        const rangeChange = (key, value) => {
          const next = { ...config, [key]: value };
          update({
            ...next,
            points: evenlySpaced(next.min, next.max, next.steps),
          });
        };
        const validRange =
          config.min !== '' &&
          config.max !== '' &&
          Number.isFinite(Number(config.min)) &&
          Number.isFinite(Number(config.max)) &&
          Number(config.min) < Number(config.max);
        return (
          <Box
            key={name}
            sx={{
              p: 2,
              border: '1px solid',
              borderColor: config.vary ? 'primary.main' : 'divider',
              borderRadius: 1,
              bgcolor: config.vary ? 'action.hover' : 'background.paper',
            }}
          >
            <Stack
              direction={{ xs: 'column', md: 'row' }}
              spacing={2}
              alignItems={{ md: 'flex-start' }}
            >
              <Box
                sx={{
                  width: { md: config.vary ? 310 : '100%' },
                  flexShrink: 0,
                  display: 'flex',
                  flexDirection: config.vary ? 'column' : 'row',
                  alignItems: config.vary ? 'flex-start' : 'center',
                  justifyContent: 'space-between',
                  gap: 1,
                }}
              >
                <Box sx={{ minWidth: 0 }}>
                  <Typography
                    variant="subtitle2"
                    sx={{ overflowWrap: 'anywhere' }}
                  >
                    {name}
                  </Typography>
                  <Typography variant="caption" color="text.secondary">
                    Base:{' '}
                    {details.value == null || details.value === ''
                      ? 'not set'
                      : String(details.value)}{' '}
                    {details.unit}
                  </Typography>
                </Box>
                <Box>
                  <FormControlLabel
                    label={config.vary ? 'Use base value' : 'Vary'}
                    control={
                      <Switch
                        size="small"
                        checked={config.vary}
                        onChange={(e) => update({ vary: e.target.checked })}
                        inputProps={{ 'aria-label': `Vary ${name}` }}
                      />
                    }
                  />
                </Box>
              </Box>
              {config.vary && (
                <Stack
                  spacing={2}
                  sx={{
                    flex: 1,
                    minWidth: 0,
                    width: { xs: '100%', md: 'auto' },
                  }}
                >
                  <Actions>
                    <TextField
                      select
                      size="small"
                      label="Values"
                      value={config.numeric ? 'number' : 'text'}
                      onChange={(e) =>
                        update({ numeric: e.target.value === 'number' })
                      }
                      sx={{ width: 110 }}
                    >
                      <MenuItem value="number">Numbers</MenuItem>
                      <MenuItem value="text">Text</MenuItem>
                    </TextField>
                    {config.numeric ? (
                      <>
                        {['min', 'max', 'steps'].map((key) => (
                          <TextField
                            key={key}
                            size="small"
                            type="number"
                            label={
                              key === 'steps'
                                ? 'Steps (points)'
                                : key === 'min'
                                  ? 'Minimum'
                                  : 'Maximum'
                            }
                            value={config[key]}
                            onChange={(e) => rangeChange(key, e.target.value)}
                            sx={{ width: 140 }}
                            inputProps={{
                              'aria-label': `${name} ${key}`,
                              step: key === 'steps' ? 1 : 'any',
                              ...(key === 'steps' ? { min: 1, max: 50 } : {}),
                            }}
                          />
                        ))}
                      </>
                    ) : (
                      <TextField
                        size="small"
                        label="Choices (comma-separated)"
                        placeholder="DMF, DMSO, MeCN"
                        value={config.choices}
                        onChange={(e) => update({ choices: e.target.value })}
                        sx={{ flex: 1, minWidth: 200 }}
                        inputProps={{ 'aria-label': `${name} choices` }}
                      />
                    )}
                  </Actions>
                  {config.numeric && (
                    <>
                      {validRange &&
                        config.points.length > 0 &&
                        config.points.every(
                          (point) =>
                            point !== '' &&
                            Number.isFinite(Number(point)) &&
                            Number(point) >= Number(config.min) &&
                            Number(point) <= Number(config.max),
                        ) && (
                          <Box sx={{ px: 2, pt: 2 }}>
                            <Slider
                              min={Number(config.min)}
                              max={Number(config.max)}
                              step={
                                (Number(config.max) - Number(config.min)) /
                                10000
                              }
                              value={config.points.map((point) =>
                                Number(point),
                              )}
                              onChange={(_, points) =>
                                update({
                                  points: points.map((point) =>
                                    Number(point.toPrecision(12)),
                                  ),
                                })
                              }
                              disableSwap
                              valueLabelDisplay="on"
                              getAriaLabel={(index) =>
                                `${name} point ${index + 1}`
                              }
                              getAriaValueText={(value) => String(value)}
                              marks={[
                                {
                                  value: Number(config.min),
                                  label: config.min,
                                },
                                {
                                  value: Number(config.max),
                                  label: config.max,
                                },
                              ]}
                            />
                          </Box>
                        )}
                      <Box
                        sx={{
                          display: 'flex',
                          flexWrap: 'wrap',
                          gap: 1,
                          maxHeight: 170,
                          overflowY: 'auto',
                          pt: 1,
                          pb: 1,
                        }}
                      >
                        {config.points.map((point, index) => (
                          <TextField
                            key={index}
                            size="small"
                            type="number"
                            label={`Point ${index + 1}`}
                            value={point}
                            inputProps={{
                              step: 'any',
                              min: config.min,
                              max: config.max,
                              'aria-label': `${name} point ${index + 1} value`,
                            }}
                            sx={{ width: 110 }}
                            onChange={(e) =>
                              update({
                                points: config.points.map((item, position) =>
                                  position === index ? e.target.value : item,
                                ),
                              })
                            }
                          />
                        ))}
                      </Box>
                      <Typography variant="caption" color="text.secondary">
                        Drag each point or enter an exact value. Changing bounds
                        or steps redistributes the points evenly.
                      </Typography>
                    </>
                  )}
                </Stack>
              )}
            </Stack>
          </Box>
        );
      })}
    </Stack>
  );
}

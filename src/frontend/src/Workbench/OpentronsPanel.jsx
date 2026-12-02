import React, { useRef, useState } from 'react';
import {
  Accordion,
  AccordionDetails,
  AccordionSummary,
  Alert,
  Autocomplete,
  Box,
  Button,
  Chip,
  FormControlLabel,
  List,
  ListItemButton,
  ListItemText,
  MenuItem,
  Stack,
  Switch,
  Tab,
  Tabs,
  TextField,
  Typography,
} from '@mui/material';
import ExpandMoreIcon from '@mui/icons-material/ExpandMore';
import {
  Actions,
  api,
  download,
  Notice,
  QueryState,
  useAction,
  useData,
} from './shared';

const categories = {
  labware: 'Labware',
  pipettes: 'Pipettes',
  tipracks: 'Tip racks',
};
const roleLabels = {
  startingmaterial: 'Starting material',
  reaction: 'Reaction',
  workup: 'Workup',
  solvent: 'Solvent',
  spefilter: 'SPE filter',
  lcms: 'LCMS',
  xchem: 'XChem',
  nmr: 'NMR',
  analyse: 'Analysis',
};

function NumericField({ label, value, onChange, readOnly = false, ...props }) {
  return (
    <TextField
      size="small"
      type="number"
      label={label}
      value={value ?? ''}
      onChange={(event) =>
        onChange(event.target.value === '' ? null : Number(event.target.value))
      }
      inputProps={{ step: 'any', readOnly }}
      {...props}
    />
  );
}

export function OpentronsPanel() {
  const query = useData('opentrons/configuration/');
  const action = useAction();
  const [draft, setDraft] = useState(null);
  const [draftRevision, setDraftRevision] = useState(null);
  const [category, setCategory] = useState('labware');
  const [selected, setSelected] = useState(0);
  const [validated, setValidated] = useState(null);
  const editEpoch = useRef(0);
  const catalogue = draft || query.data?.catalogue;
  const item = catalogue?.[category]?.[selected];
  const nameKey = category === 'pipettes' ? 'labware' : 'name';
  const edit = (next) => {
    editEpoch.current += 1;
    if (draftRevision === null) setDraftRevision(query.data.revision);
    setDraft(next);
    setValidated(null);
    action.setNotice(null);
  };
  const setItem = (changes) => {
    const next = {
      ...catalogue,
      [category]: catalogue[category].map((entry, index) =>
        index === selected ? { ...entry, ...changes } : entry,
      ),
    };
    if (
      category === 'tipracks' &&
      Object.prototype.hasOwnProperty.call(changes, 'name') &&
      changes.name !== item.name
    ) {
      next.pipettes = catalogue.pipettes.map((pipette) => ({
        ...pipette,
        tipracks: pipette.tipracks.map((name) =>
          name === item.name ? changes.name : name,
        ),
      }));
    }
    edit(next);
  };
  const validate = async () => {
    const epoch = editEpoch.current;
    const fingerprint = JSON.stringify(catalogue);
    const result = await action.run(
      async () => (await api.post('opentrons/validate/', { catalogue })).data,
    );
    if (result && epoch === editEpoch.current) {
      setValidated(fingerprint);
      action.setNotice({
        severity: 'success',
        text: 'Catalogue validated. Save to apply it to future protocol runs.',
      });
    }
  };
  const add = () => {
    const existing = new Set(
      catalogue[category].map((entry) => entry[nameKey]),
    );
    let index = 1;
    while (existing.has(`new_${category}_${index}`)) index += 1;
    const name = `new_${category}_${index}`;
    const next =
      category === 'labware'
        ? {
            name,
            enabled: true,
            type: ['reaction'],
            no_wells_in_column: 8,
            no_columns: 12,
            no_wells: 96,
            volume_well: 200,
            max_fill_percentage: 80,
            max_temp: 25,
            reflux: false,
            aspirate_slope: null,
            aspirate_intercept: null,
            definition: null,
          }
        : category === 'pipettes'
          ? {
              labware: name,
              enabled: true,
              position: 'right',
              type: 'single',
              minvolume: 30,
              maxvolume: 300,
              tipracks: catalogue.tipracks
                .filter(
                  (rack) =>
                    rack.enabled &&
                    rack.maxvolume >= 300 &&
                    rack.minvolume <= 30,
                )
                .map((rack) => rack.name)
                .slice(0, 1),
            }
          : {
              name,
              enabled: true,
              minvolume: 1,
              maxvolume: 200,
              definition: null,
            };
    edit({ ...catalogue, [category]: [...catalogue[category], next] });
    setSelected(catalogue[category].length);
  };
  const importDefinition = async (file) => {
    const epoch = editEpoch.current;
    const form = new FormData();
    form.append('definition_file', file);
    form.append('category', category);
    const result = await action.run(
      async () => (await api.post('opentrons/definition/', form)).data,
    );
    if (!result || epoch !== editEpoch.current) return;
    const changes =
      category === 'labware'
        ? { ...result.geometry, definition: result.definition }
        : {
            name: result.geometry.name,
            maxvolume: result.geometry.volume_well,
            definition: result.definition,
          };
    setItem(changes);
  };
  return (
    <Stack spacing={3}>
      <Typography variant="h5">Opentrons configuration</Typography>
      <Typography>
        Manage the equipment CAR can choose when generating protocols. The
        generator selects from enabled candidates; these are alternatives, not a
        list of simultaneously mounted instruments.
      </Typography>
      <Alert severity="info">
        Saved changes apply to new protocol runs. Existing batch protocols keep
        their equipment snapshot and completed archives. Clone a batch to
        generate it again with a new catalogue.
      </Alert>
      <QueryState query={query} />
      {catalogue && (
        <>
          <Actions>
            <Chip
              label={
                query.data.revision
                  ? `Saved revision ${query.data.revision}`
                  : 'Bundled defaults'
              }
              variant="outlined"
            />
            {draft && <Chip label="Unsaved draft" color="warning" />}
            <Button
              disabled={action.busy}
              onClick={() => {
                editEpoch.current += 1;
                setDraft(null);
                setDraftRevision(null);
                setValidated(null);
                setSelected(0);
                action.setNotice(null);
                query.refetch();
              }}
            >
              Reload saved catalogue
            </Button>
            <Button
              disabled={action.busy}
              onClick={() => {
                edit(structuredClone(query.data.defaults));
                setSelected(0);
              }}
            >
              Restore bundled defaults in draft
            </Button>
            <Button
              onClick={() =>
                download(catalogue, 'car-opentrons-catalogue.json')
              }
            >
              Export catalogue JSON
            </Button>
            <Button component="label" disabled={action.busy}>
              Import catalogue JSON
              <input
                hidden
                type="file"
                accept=".json"
                onChange={(event) => {
                  const file = event.target.files[0];
                  event.target.value = '';
                  if (file)
                    action.run(async () => {
                      const epoch = editEpoch.current;
                      if (file.size > 2 * 1024 * 1024)
                        throw new Error('Catalogue JSON must be at most 2 MB.');
                      const imported = JSON.parse(await file.text());
                      const result = (
                        await api.post('opentrons/validate/', {
                          catalogue: imported.catalogue || imported,
                        })
                      ).data;
                      if (epoch !== editEpoch.current)
                        throw new Error(
                          'The draft changed during import. Retry the import to replace it.',
                        );
                      editEpoch.current += 1;
                      setDraft(result.catalogue);
                      setDraftRevision(query.data.revision);
                      setSelected(0);
                      setValidated(JSON.stringify(result.catalogue));
                    });
                }}
              />
            </Button>
          </Actions>
          <Tabs
            value={category}
            onChange={(_, next) => {
              setCategory(next);
              setSelected(0);
            }}
            aria-label="Equipment categories"
          >
            {Object.entries(categories).map(([key, label]) => (
              <Tab
                key={key}
                value={key}
                label={`${label} (${catalogue[key].length})`}
              />
            ))}
          </Tabs>
          <Box
            sx={{
              display: 'grid',
              gap: 3,
              alignItems: 'start',
              gridTemplateColumns: {
                xs: 'minmax(0, 1fr)',
                md: '300px minmax(0, 1fr)',
              },
            }}
          >
            <Stack spacing={1}>
              <List
                aria-label={`${categories[category]} catalogue`}
                sx={{
                  border: '1px solid',
                  borderColor: 'divider',
                  borderRadius: 1,
                  maxHeight: 560,
                  overflowY: 'auto',
                }}
              >
                {catalogue[category].map((entry, index) => (
                  <ListItemButton
                    key={index}
                    selected={index === selected}
                    onClick={() => setSelected(index)}
                  >
                    <ListItemText
                      primary={entry[nameKey] || '(unnamed)'}
                      secondary={entry.enabled ? 'Enabled' : 'Disabled'}
                      primaryTypographyProps={{
                        variant: 'body2',
                        sx: { overflowWrap: 'anywhere' },
                      }}
                    />
                  </ListItemButton>
                ))}
              </List>
              <Button variant="outlined" disabled={action.busy} onClick={add}>
                Add{' '}
                {category === 'labware'
                  ? 'labware'
                  : category === 'pipettes'
                    ? 'pipette'
                    : 'tip rack'}
              </Button>
            </Stack>
            {item ? (
              <Stack
                spacing={2}
                component="section"
                aria-label="Equipment details"
                sx={{ minWidth: 0 }}
              >
                <Actions>
                  <Typography variant="h6" sx={{ flex: 1 }}>
                    {category === 'pipettes'
                      ? 'Pipette'
                      : category === 'tipracks'
                        ? 'Tip rack'
                        : 'Labware'}{' '}
                    details
                  </Typography>
                  <FormControlLabel
                    label="Enabled for selection"
                    control={
                      <Switch
                        checked={item.enabled}
                        onChange={(event) =>
                          setItem({ enabled: event.target.checked })
                        }
                      />
                    }
                  />
                </Actions>
                <TextField
                  size="small"
                  label={
                    category === 'pipettes'
                      ? 'Pipette API load name'
                      : 'Labware API load name'
                  }
                  value={item[nameKey]}
                  onChange={(event) =>
                    setItem({ [nameKey]: event.target.value })
                  }
                  inputProps={{ readOnly: !!item.definition }}
                  helperText={
                    item.definition
                      ? 'Load name comes from the uploaded definition.'
                      : 'Use the exact load name supported by your robot / Opentrons App.'
                  }
                />
                {category === 'labware' && (
                  <>
                    <Autocomplete
                      multiple
                      options={query.data.roles}
                      getOptionLabel={(role) => roleLabels[role] || role}
                      value={item.type}
                      onChange={(_, value) => setItem({ type: value })}
                      renderInput={(params) => (
                        <TextField
                          {...params}
                          size="small"
                          label="Plate roles"
                        />
                      )}
                    />
                    <Box
                      sx={{
                        display: 'grid',
                        gap: 2,
                        gridTemplateColumns: {
                          xs: '1fr',
                          sm: 'repeat(3, minmax(0, 1fr))',
                        },
                      }}
                    >
                      <NumericField
                        label="Rows (wells per column)"
                        value={item.no_wells_in_column}
                        readOnly={!!item.definition}
                        onChange={(value) =>
                          setItem({
                            no_wells_in_column: value,
                            no_wells: value * item.no_columns,
                          })
                        }
                      />
                      <NumericField
                        label="Columns"
                        value={item.no_columns}
                        readOnly={!!item.definition}
                        onChange={(value) =>
                          setItem({
                            no_columns: value,
                            no_wells: value * item.no_wells_in_column,
                          })
                        }
                      />
                      <TextField
                        size="small"
                        label="Total wells"
                        value={item.no_wells ?? ''}
                        inputProps={{ readOnly: true }}
                      />
                      <NumericField
                        label="Well capacity (µL)"
                        value={item.volume_well}
                        readOnly={!!item.definition}
                        onChange={(value) => setItem({ volume_well: value })}
                      />
                      <NumericField
                        label="Maximum fill (%)"
                        value={item.max_fill_percentage}
                        onChange={(value) =>
                          setItem({ max_fill_percentage: value })
                        }
                      />
                      <NumericField
                        label="Maximum temperature (°C)"
                        value={item.max_temp}
                        onChange={(value) => setItem({ max_temp: value })}
                      />
                    </Box>
                    <Typography variant="body2" color="text.secondary">
                      Usable well capacity:{' '}
                      {Number.isFinite(
                        item.volume_well * item.max_fill_percentage,
                      )
                        ? `${Number(((item.volume_well * item.max_fill_percentage) / 100).toPrecision(8))} µL`
                        : '—'}
                    </Typography>
                    <FormControlLabel
                      label="Reflux compatible"
                      control={
                        <Switch
                          checked={item.reflux}
                          onChange={(event) =>
                            setItem({ reflux: event.target.checked })
                          }
                        />
                      }
                    />
                    <Accordion disableGutters>
                      <AccordionSummary expandIcon={<ExpandMoreIcon />}>
                        Aspiration height calibration
                      </AccordionSummary>
                      <AccordionDetails>
                        <Stack spacing={2}>
                          <Typography variant="body2">
                            Optional coefficients for top-layer extraction:
                            height (mm) = 1.15 × (m × bottom-layer volume in µL
                            + c). Enter both, or leave both blank.
                          </Typography>
                          <Actions>
                            <NumericField
                              label="Slope m (mm/µL)"
                              value={item.aspirate_slope}
                              onChange={(value) =>
                                setItem({ aspirate_slope: value })
                              }
                            />
                            <NumericField
                              label="Intercept c (mm)"
                              value={item.aspirate_intercept}
                              onChange={(value) =>
                                setItem({ aspirate_intercept: value })
                              }
                            />
                          </Actions>
                        </Stack>
                      </AccordionDetails>
                    </Accordion>
                  </>
                )}
                {category === 'pipettes' && (
                  <>
                    <Actions>
                      <TextField
                        select
                        size="small"
                        label="Mount"
                        value={item.position}
                        onChange={(event) =>
                          setItem({ position: event.target.value })
                        }
                        sx={{ minWidth: 160 }}
                      >
                        <MenuItem value="left">Left</MenuItem>
                        <MenuItem value="right">Right</MenuItem>
                      </TextField>
                      <TextField
                        select
                        size="small"
                        label="Channels"
                        value={item.type}
                        onChange={(event) =>
                          setItem({ type: event.target.value })
                        }
                        sx={{ minWidth: 200 }}
                      >
                        <MenuItem value="single">Single (1)</MenuItem>
                        <MenuItem value="multi">Multichannel (8)</MenuItem>
                      </TextField>
                    </Actions>
                    <Autocomplete
                      multiple
                      options={catalogue.tipracks.map((rack) => rack.name)}
                      value={item.tipracks}
                      onChange={(_, value) => setItem({ tipracks: value })}
                      renderInput={(params) => (
                        <TextField
                          {...params}
                          size="small"
                          label="Compatible tip racks"
                          helperText="Choose mechanically compatible racks with a volume range covering this pipette."
                        />
                      )}
                    />
                  </>
                )}
                {category !== 'labware' && (
                  <Actions>
                    <NumericField
                      label="Minimum volume (µL)"
                      value={item.minvolume}
                      onChange={(value) => setItem({ minvolume: value })}
                    />
                    <NumericField
                      label="Maximum volume (µL)"
                      value={item.maxvolume}
                      onChange={(value) => setItem({ maxvolume: value })}
                    />
                  </Actions>
                )}
                {category !== 'pipettes' && (
                  <Stack spacing={1}>
                    <Typography variant="subtitle2">
                      Opentrons JSON definition
                    </Typography>
                    <Typography variant="body2" color="text.secondary">
                      Upload a custom definition to embed it in generated Python
                      scripts. Without an upload, CAR uses the robot's installed
                      definition for this load name.
                    </Typography>
                    <Actions>
                      <Button component="label" disabled={action.busy}>
                        Upload definition JSON
                        <input
                          hidden
                          type="file"
                          accept=".json"
                          onChange={(event) => {
                            const file = event.target.files[0];
                            event.target.value = '';
                            if (file) importDefinition(file);
                          }}
                        />
                      </Button>
                      {item.definition && (
                        <>
                          <Button
                            onClick={() =>
                              download(item.definition, `${item.name}.json`)
                            }
                          >
                            Download definition
                          </Button>
                          <Button onClick={() => setItem({ definition: null })}>
                            Use installed definition instead
                          </Button>
                        </>
                      )}
                    </Actions>
                    {item.definition && (
                      <>
                        <Chip
                          label={`Uploaded · ${item.definition.metadata.displayName}`}
                          sx={{ alignSelf: 'start', maxWidth: '100%' }}
                        />
                        <details>
                          <summary>Inspect definition</summary>
                          <Box
                            component="pre"
                            sx={{
                              maxHeight: 250,
                              overflow: 'auto',
                              fontSize: 12,
                            }}
                          >
                            {JSON.stringify(item.definition, null, 2)}
                          </Box>
                        </details>
                      </>
                    )}
                  </Stack>
                )}
                <Button
                  color="error"
                  sx={{ alignSelf: 'start' }}
                  onClick={() => {
                    edit({
                      ...catalogue,
                      [category]: catalogue[category].filter(
                        (_, index) => index !== selected,
                      ),
                    });
                    setSelected(Math.max(0, selected - 1));
                  }}
                >
                  Remove from draft
                </Button>
              </Stack>
            ) : (
              <Alert severity="info">Add an equipment option to begin.</Alert>
            )}
          </Box>
          <Actions>
            <Button
              variant="outlined"
              disabled={action.busy}
              onClick={validate}
            >
              Validate draft
            </Button>
            <Button
              variant="contained"
              disabled={action.busy || validated !== JSON.stringify(catalogue)}
              onClick={async () => {
                const epoch = editEpoch.current;
                const result = await action.run(
                  async () =>
                    (
                      await api.put('opentrons/configuration/', {
                        catalogue,
                        revision: draftRevision ?? query.data.revision,
                      })
                    ).data,
                  'Opentrons configuration saved for future runs.',
                );
                if (result) {
                  if (epoch === editEpoch.current) {
                    setDraft(null);
                    setDraftRevision(null);
                  } else {
                    setDraftRevision(result.revision);
                  }
                  setValidated(null);
                }
              }}
            >
              Save configuration
            </Button>
          </Actions>
        </>
      )}
      <Notice action={action} />
    </Stack>
  );
}

import React, { useRef, useState } from 'react';
import {
  Alert,
  Accordion,
  AccordionDetails,
  AccordionSummary,
  ToggleButton,
  ToggleButtonGroup,
  Button,
  Checkbox,
  FormControlLabel,
  Stack,
  TextField,
  Typography,
} from '@mui/material';
import {
  api,
  useAction,
  useData,
  QueryState,
  Notice,
  SelectField,
  Actions,
  download,
  downloadCsv,
} from './shared';
import ExpandMoreIcon from '@mui/icons-material/ExpandMore';
import { ChemistryPreview } from './ChemistryPreview';
import { ScreeningVariables } from './ScreeningVariables';
import { buildDesign, parseScreeningTemplate } from './screeningDesign';

export function ScreeningPanel() {
  const recipes = useData('recipes/');
  const action = useAction();
  const [selected, setSelected] = useState('');
  const [templateText, setTemplateText] = useState('');
  const [design, setDesign] = useState(null);
  const [preview, setPreview] = useState(null);
  const [exclude, setExclude] = useState([]);
  const [author, setAuthor] = useState('');
  const [description, setDescription] = useState('');
  const [prefix, setPrefix] = useState('screen');
  const [params, setParams] = useState({});
  const [variables, setVariables] = useState({});
  const [view, setView] = useState('chemistry');
  const previewEpoch = useRef(0);
  let template;
  let templateError;
  try {
    template = parseScreeningTemplate(templateText);
  } catch (error) {
    templateError = error.message;
  }
  const baseRecipe = (recipes.data || []).find(
    (recipe) => `${recipe.reaction_class}.${recipe.name}` === template?.base,
  );
  const base = useData(baseRecipe ? `recipes/${baseRecipe.id}/` : null);
  const matrix = buildDesign(template, variables, prefix, params);
  const resetPreview = () => {
    previewEpoch.current += 1;
    setPreview(null);
    setExclude([]);
  };
  const setTemplate = (next) => {
    setTemplateText(next);
    setVariables({});
    setParams({});
    setDesign(null);
    resetPreview();
  };
  return (
    <Stack spacing={3}>
      <Typography variant="h5">Condition screening</Typography>
      <Typography>
        Create a template from the latest recipe version, vary conditions, and
        review the generated procedures before saving. Choose variables to vary,
        or upload a CSV/XLSX design with a unique recipe_name per row.
      </Typography>
      <QueryState query={recipes} />
      <Actions>
        <SelectField
          label="Base recipe (latest version)"
          value={selected}
          disabled={action.busy}
          onChange={async (id) => {
            setSelected(id);
            setTemplate('');
            if (!id) {
              setTemplateText('');
              return;
            }
            const result = await action.run(
              async () => (await api.get(`recipes/${id}/template/`)).data,
            );
            if (result) {
              setTemplate(JSON.stringify(result, null, 2));
              setPrefix('screen');
            }
          }}
          options={(recipes.data || [])
            .filter(
              (recipe, index, items) =>
                items.findIndex(
                  (item) =>
                    item.reaction_class === recipe.reaction_class &&
                    item.name === recipe.name,
                ) === index,
            )
            .map((recipe) => ({
              value: recipe.id,
              label: `${recipe.reaction_class} / ${recipe.name} · v${recipe.version}`,
            }))}
          sx={{ minWidth: 350 }}
        />
        <Button component="label" disabled={action.busy}>
          Upload template JSON
          <input
            hidden
            type="file"
            accept=".json"
            onChange={(e) => {
              const file = e.target.files[0];
              e.target.value = '';
              if (file)
                action.run(async () => {
                  setSelected('');
                  setTemplate(await file.text());
                });
            }}
          />
        </Button>
        <Button
          disabled={!template}
          onClick={() => download(template, 'screening-template.json')}
        >
          Download template
        </Button>
      </Actions>
      <ToggleButtonGroup
        exclusive
        size="small"
        value={view}
        onChange={(_, next) => {
          if (next) setView(next);
        }}
        aria-label="Base recipe display"
      >
        <ToggleButton value="chemistry">Chemistry</ToggleButton>
        <ToggleButton value="json">JSON template</ToggleButton>
      </ToggleButtonGroup>
      {view === 'json' ? (
        <TextField
          label="Template JSON (variables, action/session IDs and ordering presets)"
          multiline
          minRows={6}
          maxRows={18}
          value={templateText}
          onChange={(e) => setTemplate(e.target.value)}
          inputProps={{ style: { fontFamily: 'monospace' } }}
        />
      ) : (
        template && (
          <Stack spacing={1}>
            <QueryState query={base} />
            {base.data?.document && (
              <>
                <Typography variant="subtitle2">
                  {base.data.reaction_class} / {base.data.name} · v
                  {base.data.version}
                </Typography>
                <ChemistryPreview
                  structures={base.data.document.reaction_smarts}
                />
                {!base.data.document.reaction_smarts?.length &&
                  base.data.document.action_sessions
                    .flatMap((session) => session.actions)
                    .filter(
                      (item) => item.material_smarts || item.material_smiles,
                    )
                    .map((item, index) => (
                      <ChemistryPreview
                        key={index}
                        kind={item.material_smarts ? 'smarts' : 'smiles'}
                        structures={[
                          item.material_smarts || item.material_smiles,
                        ]}
                        compact
                      />
                    ))}
              </>
            )}
            {!baseRecipe && (
              <Alert severity="info">
                The template's base recipe was not found in the library. Check
                its base name in JSON before generating a preview.
              </Alert>
            )}
          </Stack>
        )
      )}
      {templateText && !template && (
        <Alert severity="warning">
          Complete the template JSON to use the visual editor. {templateError}
        </Alert>
      )}
      {template && (
        <>
          <Actions>
            <Button
              onClick={() =>
                downloadCsv(
                  [
                    {
                      recipe_name: 'screen-1',
                      ...Object.fromEntries(
                        Object.keys(template.variables || {}).map((key) => [
                          key,
                          '',
                        ]),
                      ),
                      ...Object.fromEntries(
                        Object.keys(template.session_ids || {}).map((key) => [
                          `${key}_action_order`,
                          'default',
                        ]),
                      ),
                      session_order: 'default',
                      order_preset: 'default',
                    },
                  ],
                  'design-matrix.csv',
                )
              }
            >
              Download design CSV template
            </Button>
            <Button component="label">
              Upload design CSV / XLSX
              <input
                hidden
                type="file"
                accept=".csv,.xlsx"
                onChange={(e) => {
                  setDesign(e.target.files[0] || null);
                  e.target.value = '';
                  resetPreview();
                }}
              />
            </Button>
            {design && (
              <Button
                onClick={() => {
                  setDesign(null);
                  resetPreview();
                }}
              >
                Clear {design.name}
              </Button>
            )}
          </Actions>
          {!design && (
            <>
              <Typography variant="h6">Screen variables</Typography>
              <Typography variant="body2" color="text.secondary">
                Each enabled variable contributes its values to all
                combinations. Disabled variables keep the base recipe value.
              </Typography>
              <QueryState query={base} />
              {!base.isLoading && (
                <ScreeningVariables
                  template={template}
                  document={base.data?.document}
                  variables={variables}
                  onChange={(next) => {
                    setVariables(next);
                    resetPreview();
                  }}
                />
              )}
              <Actions>
                <TextField
                  size="small"
                  label="Recipe name prefix"
                  value={prefix}
                  onChange={(e) => {
                    setPrefix(e.target.value);
                    resetPreview();
                  }}
                  helperText={`Names: ${prefix.trim() || 'prefix'}-1, ${prefix.trim() || 'prefix'}-2, …`}
                />
                <Button
                  disabled={!!matrix.error}
                  onClick={() =>
                    downloadCsv(matrix.rows, 'screening-design.csv')
                  }
                >
                  Download generated design CSV
                </Button>
              </Actions>
              <Accordion disableGutters>
                <AccordionSummary expandIcon={<ExpandMoreIcon />}>
                  Advanced ordering
                </AccordionSummary>
                <AccordionDetails>
                  <Actions>
                    {[
                      ...Object.keys(template.session_ids || {}).map(
                        (key) => `${key}_action_order`,
                      ),
                      'session_order',
                      'order_preset',
                    ].map((key) => (
                      <TextField
                        key={key}
                        size="small"
                        label={key}
                        value={params[key] ?? ''}
                        placeholder="Use base order"
                        onChange={(e) => {
                          setParams({ ...params, [key]: e.target.value });
                          resetPreview();
                        }}
                      />
                    ))}
                  </Actions>
                </AccordionDetails>
              </Accordion>
              <Alert severity={matrix.error ? 'warning' : 'info'}>
                {matrix.error ||
                  `${matrix.count} variant${matrix.count === 1 ? '' : 's'} · all combinations · maximum 500 per preview`}
              </Alert>
            </>
          )}
          <Button
            variant="outlined"
            disabled={
              action.busy || (!design && (!!matrix.error || base.isLoading))
            }
            onClick={async () => {
              resetPreview();
              const epoch = previewEpoch.current;
              const result = await action.run(async () => {
                let body;
                if (design) {
                  body = new FormData();
                  body.append('template', templateText);
                  body.append('design_file', design);
                } else {
                  body = { template, rows: matrix.rows };
                }
                return (await api.post('screening/preview/', body)).data;
              });
              if (result && epoch === previewEpoch.current) setPreview(result);
            }}
          >
            Generate preview{design ? ` from ${design.name}` : ''}
          </Button>
        </>
      )}
      <Notice action={action} />
      {preview && (
        <>
          {preview.warnings.map((warning) => (
            <Alert key={warning} severity="warning">
              {warning}
            </Alert>
          ))}
          <Typography variant="h6">
            {preview.documents.length - exclude.length} of{' '}
            {preview.documents.length} variants selected
          </Typography>
          {preview.documents.map((doc, index) => (
            <Stack
              key={index}
              spacing={1}
              sx={{ border: '1px solid', borderColor: 'divider', p: 2 }}
            >
              <FormControlLabel
                label={`${doc.reaction_class} / ${doc.name} · ${doc.action_sessions.length} sessions`}
                control={
                  <Checkbox
                    checked={!exclude.includes(index)}
                    onChange={(e) =>
                      setExclude(
                        e.target.checked
                          ? exclude.filter((item) => item !== index)
                          : [...exclude, index],
                      )
                    }
                  />
                }
              />
              <details>
                <summary>Inspect generated procedure</summary>
                <pre style={{ whiteSpace: 'pre-wrap' }}>
                  {JSON.stringify(doc, null, 2)}
                </pre>
              </details>
            </Stack>
          ))}
          <Actions>
            <TextField
              size="small"
              label="Created by"
              value={author}
              onChange={(e) => setAuthor(e.target.value)}
            />
            <TextField
              size="small"
              label="Screen description"
              value={description}
              onChange={(e) => setDescription(e.target.value)}
            />
          </Actions>
          <Actions>
            <Button
              onClick={() =>
                download(
                  preview.documents.filter(
                    (_, index) => !exclude.includes(index),
                  ),
                  'generated-recipes.json',
                )
              }
            >
              Export selected JSON
            </Button>
            <Button
              variant="contained"
              disabled={
                action.busy || exclude.length === preview.documents.length
              }
              onClick={async () => {
                const result = await action.run(
                  async () =>
                    (
                      await api.post('screening/save/', {
                        preview_token: preview.preview_token,
                        exclude,
                        created_by: author,
                        description,
                      })
                    ).data,
                  'Selected recipe variants saved.',
                );
                if (result) resetPreview();
              }}
            >
              Save selected variants as new versions
            </Button>
          </Actions>
          <Typography variant="caption">
            Previews expire after one hour. Saving an existing recipe name
            creates a new version.
          </Typography>
        </>
      )}
    </Stack>
  );
}

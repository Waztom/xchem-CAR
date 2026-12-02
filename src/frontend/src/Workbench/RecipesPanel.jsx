import React, { useEffect, useState } from 'react';
import {
  Alert,
  Button,
  Checkbox,
  FormControlLabel,
  Stack,
  TextField,
  Typography,
} from '@mui/material';
import {
  api,
  useData,
  useAction,
  Notice,
  QueryState,
  SelectField,
  Actions,
  download,
  DataTable,
} from './shared';
import { RecipeEditor, blankRecipe } from './RecipeEditor';
import { useWorkspaceStore } from '../common/stores/workspaceStore';

export function RecipesPanel() {
  const recipes = useData('recipes/');
  const action = useAction();
  const { setNotice } = action;
  const [selected, setSelected] = useState('');
  const [filter, setFilter] = useState('');
  const [document, setDocument] = useState(blankRecipe);
  const [imports, setImports] = useState(null);
  const [update, setUpdate] = useState(false);
  const [preview, setPreview] = useState(null);
  const [ingestClass, setIngestClass] = useState('');
  const [ingestPreview, setIngestPreview] = useState(null);
  const recipeRequest = useWorkspaceStore((state) => state.recipeRequest);
  const [recipeLoading, setRecipeLoading] = useState(!!recipeRequest);
  useEffect(() => {
    if (!recipeRequest) return;
    setRecipeLoading(true);
    let current = true;
    api
      .get(`recipes/${recipeRequest.id}/`)
      .then(({ data }) => {
        if (!current) return;
        setSelected(String(recipeRequest.id));
        setDocument(data.document);
        setImports(null);
        setPreview(null);
        setUpdate(true);
      })
      .catch((error) => {
        if (current) setNotice({ severity: 'error', text: error.message });
      })
      .finally(() => {
        if (current) setRecipeLoading(false);
      });
    return () => {
      current = false;
    };
  }, [recipeRequest, setNotice]);
  const change = (next) => {
    setDocument(next);
    setImports(null);
    setPreview(null);
  };
  const load = async (id) => {
    setSelected(id);
    if (!id) return;
    const result = await action.run(
      async () => (await api.get(`recipes/${id}/`)).data,
    );
    if (result) {
      change(result.document);
      setUpdate(true);
    }
  };
  const payload = (dry_run) => ({
    documents: imports || [document],
    dry_run,
    update,
  });
  if (recipeLoading)
    return <Alert severity="info">Loading selected recipe…</Alert>;
  return (
    <Stack spacing={3}>
      <Typography variant="h5">Recipe library</Typography>
      <Typography>
        Browse all versions, edit procedures, or import JSON. Session and action
        order in the selected reaction route is the execution order. Saving an
        existing name creates a new immutable version and retains both routes.
      </Typography>
      <QueryState query={recipes} />
      <Actions>
        <TextField
          size="small"
          label="Filter recipe library"
          value={filter}
          onChange={(e) => setFilter(e.target.value)}
        />
        <SelectField
          label="Recipe and version"
          value={selected}
          onChange={load}
          options={(recipes.data || [])
            .filter((recipe) =>
              `${recipe.reaction_class} ${recipe.name}`
                .toLowerCase()
                .includes(filter.toLowerCase()),
            )
            .map((recipe) => ({
              value: recipe.id,
              label: `${recipe.reaction_class} / ${recipe.name} · v${recipe.version}`,
            }))}
          sx={{ minWidth: 340 }}
        />
        <Button
          disabled={action.busy}
          onClick={() => {
            setSelected('');
            change(blankRecipe());
            setUpdate(false);
          }}
        >
          New recipe
        </Button>
        <Button component="label" disabled={action.busy}>
          Import JSON
          <input
            hidden
            type="file"
            accept=".json,application/json"
            onChange={(e) => {
              const file = e.target.files[0];
              e.target.value = '';
              if (file)
                action.run(async () => {
                  const parsed = JSON.parse(await file.text());
                  const docs = Array.isArray(parsed) ? parsed : [parsed];
                  if (!docs.length)
                    throw new Error('The import contains no recipes.');
                  setImports(docs);
                  setPreview(null);
                });
            }}
          />
        </Button>
        <Button onClick={() => download(imports || document, 'recipes.json')}>
          Export JSON
        </Button>
      </Actions>
      {imports ? (
        <Alert severity="info">
          {imports.length} imported recipe(s) ready for validation. Use “New
          recipe” or select a library entry to return to the editor.
        </Alert>
      ) : (
        <RecipeEditor value={document} onChange={change} />
      )}
      <FormControlLabel
        control={
          <Checkbox
            checked={update}
            onChange={(e) => {
              setUpdate(e.target.checked);
              setPreview(null);
            }}
          />
        }
        label="Create new version when a class and name already exist"
      />
      <Actions>
        <Button
          variant="outlined"
          disabled={action.busy}
          onClick={async () => {
            const result = await action.run(
              async () =>
                (await api.post('recipes/import/', payload(true))).data,
            );
            if (result) setPreview(result);
          }}
        >
          Validate and preview
        </Button>
        <Button
          variant="contained"
          disabled={action.busy || !preview}
          onClick={async () => {
            const result = await action.run(
              async () =>
                (await api.post('recipes/import/', payload(false))).data,
              'Recipes saved.',
            );
            if (result) {
              setPreview(null);
              setSelected('');
            }
          }}
        >
          Save validated recipes
        </Button>
      </Actions>
      {preview && (
        <>
          {(preview.notices || []).map((notice) => (
            <Alert severity="info" key={notice}>
              {notice}
            </Alert>
          ))}
          <Alert severity="success">
            Valid. These versions will be created when saved.
          </Alert>
          <DataTable
            rows={preview.recipes.map(({ reaction_class, name, version }) => ({
              reaction_class,
              name,
              version,
            }))}
          />
        </>
      )}
      <Notice action={action} />
      <Typography variant="h6">Load bundled recipes</Typography>
      <Typography>
        Import the package’s encoded recipe library. Existing class/name pairs
        are skipped.
      </Typography>
      <Actions>
        <TextField
          size="small"
          label="Reaction class (blank = all)"
          value={ingestClass}
          onChange={(e) => {
            setIngestClass(e.target.value);
            setIngestPreview(null);
          }}
        />
        <Button
          disabled={action.busy}
          onClick={async () => {
            const result = await action.run(
              async () =>
                (
                  await api.post('recipes/ingest/', {
                    reaction_class: ingestClass,
                    dry_run: true,
                  })
                ).data,
            );
            if (result) setIngestPreview(result.summary);
          }}
        >
          Preview bundled import
        </Button>
        <Button
          disabled={action.busy || ingestPreview === null}
          onClick={async () => {
            const result = await action.run(
              async () =>
                (
                  await api.post('recipes/ingest/', {
                    reaction_class: ingestClass,
                    dry_run: false,
                  })
                ).data,
              'Bundled recipes imported.',
            );
            if (result) setIngestPreview(result.summary);
          }}
        >
          Load bundled recipes
        </Button>
      </Actions>
      {ingestPreview !== null && (
        <Typography component="pre" sx={{ whiteSpace: 'pre-wrap' }}>
          {ingestPreview}
        </Typography>
      )}
    </Stack>
  );
}

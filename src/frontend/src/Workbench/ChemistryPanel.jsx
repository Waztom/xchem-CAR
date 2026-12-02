import React, { useState } from 'react';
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
  useAction,
  useData,
  Notice,
  QueryState,
  Actions,
  SelectField,
  lines,
  DataTable,
  downloadCsv,
} from './shared';

export function ChemistryPanel() {
  const action = useAction();
  const recipes = useData('recipes/');
  const [smiles, setSmiles] = useState('');
  const [smarts, setSmarts] = useState('');
  const [desalt, setDesalt] = useState(false);
  const [properties, setProperties] = useState(null);
  const [left, setLeft] = useState('');
  const [right, setRight] = useState('');
  const [recipe, setRecipe] = useState('');
  const [combinations, setCombinations] = useState(null);
  return (
    <Stack spacing={3}>
      <Typography variant="h5">Chemistry utilities</Typography>
      <Typography>
        Canonicalise SMILES, calculate molecular properties, strip salts, and
        check a SMARTS substructure. Up to 500 inputs per request; invalid
        structures are reported by row.
      </Typography>
      <TextField
        label="SMILES (one per line)"
        multiline
        minRows={4}
        value={smiles}
        onChange={(e) => {
          setSmiles(e.target.value);
          setProperties(null);
        }}
      />
      <Actions>
        <TextField
          size="small"
          label="Optional SMARTS pattern"
          value={smarts}
          onChange={(e) => {
            setSmarts(e.target.value);
            setProperties(null);
          }}
          sx={{ minWidth: 300 }}
        />
        <FormControlLabel
          control={
            <Checkbox
              checked={desalt}
              onChange={(e) => {
                setDesalt(e.target.checked);
                setProperties(null);
              }}
            />
          }
          label="Strip salts (keep largest fragment by molecular weight)"
        />
      </Actions>
      <Actions>
        <Button
          variant="contained"
          disabled={action.busy || !lines(smiles).length}
          onClick={async () => {
            const result = await action.run(
              async () =>
                (
                  await api.post('chemistry/properties/', {
                    smiles: lines(smiles),
                    smarts,
                    desalt,
                  })
                ).data,
            );
            if (result) setProperties(result);
          }}
        >
          Process structures
        </Button>
        <Button
          disabled={!properties}
          onClick={() => downloadCsv(properties, 'molecular-properties.csv')}
        >
          Download properties CSV
        </Button>
      </Actions>
      {properties && (
        <DataTable
          rows={properties.map((row) => ({
            row: row.row,
            input: row.input,
            smiles: row.smiles,
            formula: row.formula,
            mw: row.mw,
            inchikey: row.inchikey,
            matches_smarts: row.matches_smarts,
            removed_fragments: row.removed_fragments,
            error: row.error,
          }))}
        />
      )}
      <Typography variant="h6">Combinatorial enumeration</Typography>
      <Typography>
        Enumerate reactant pairs and predict products using a recipe’s reaction
        SMARTS. Leave one reactant list empty for a single-reactant
        transformation. The result is an exploration CSV; project uploads still
        use the documented chemistry upload format.
      </Typography>
      <QueryState query={recipes} />
      <SelectField
        label="Reaction recipe"
        value={recipe}
        onChange={(id) => {
          setRecipe(id);
          setCombinations(null);
        }}
        options={(recipes.data || []).map((item) => ({
          value: item.id,
          label: `${item.reaction_class} / ${item.name} · v${item.version}`,
        }))}
      />
      <Actions>
        <TextField
          label="Reactant list 1 (one SMILES per line)"
          multiline
          minRows={4}
          value={left}
          onChange={(e) => {
            setLeft(e.target.value);
            setCombinations(null);
          }}
          sx={{ flex: 1, minWidth: 260 }}
        />
        <TextField
          label="Reactant list 2 (one SMILES per line)"
          multiline
          minRows={4}
          value={right}
          onChange={(e) => {
            setRight(e.target.value);
            setCombinations(null);
          }}
          sx={{ flex: 1, minWidth: 260 }}
        />
      </Actions>
      <Actions>
        <Button
          variant="outlined"
          disabled={
            action.busy ||
            !recipe ||
            !(lines(left).length || lines(right).length)
          }
          onClick={async () => {
            const result = await action.run(
              async () =>
                (
                  await api.post('chemistry/combinations/', {
                    recipe_id: recipe,
                    reactants_1: lines(left),
                    reactants_2: lines(right),
                  })
                ).data,
            );
            if (result) setCombinations(result);
          }}
        >
          Enumerate and predict
        </Button>
        <Button
          disabled={!combinations?.length}
          onClick={() =>
            downloadCsv(combinations, 'combinatorial-products.csv')
          }
        >
          Download combinations CSV
        </Button>
      </Actions>
      {combinations && (
        <>
          <Alert severity="info">
            {combinations.length} combinations;{' '}
            {combinations.filter((row) => !row.product_SMILES).length} without a
            predicted product.
          </Alert>
          <DataTable rows={combinations} />
        </>
      )}
      <Notice action={action} />
    </Stack>
  );
}

import assert from 'node:assert/strict';
import test from 'node:test';
import {
  actionSummary,
  materialStructure,
  actionsForContext,
  replaceContextActions,
} from './recipePresentation.js';

test('reaction route views include shared steps and preserve the complete document', () => {
  const inter = { type: 'add', molecular_context: 'intermolecular', amount: 1 };
  const intra = { type: 'add', molecular_context: 'intramolecular', amount: 2 };
  const shared = { type: 'add', molecular_context: null, amount: 3 };
  const mix = { type: 'mix', repetitions: 3 };
  const session = {
    session_type: 'reaction',
    actions: [inter, intra, shared, mix],
  };
  const before = structuredClone(session);
  assert.deepEqual(actionsForContext(session, 'intermolecular'), [
    inter,
    shared,
    mix,
  ]);
  assert.deepEqual(actionsForContext(session, 'intramolecular'), [
    intra,
    shared,
    mix,
  ]);
  assert.deepEqual(session, before);
  for (const session_type of ['stir', 'workup', 'analyse']) {
    assert.deepEqual(
      actionsForContext({ ...session, session_type }, 'intramolecular'),
      session.actions,
    );
  }
});

test('reordering and removing visible actions retain the hidden route and shared steps', () => {
  const inter1 = {
    type: 'add',
    molecular_context: 'intermolecular',
    amount: 1,
  };
  const intra1 = {
    type: 'add',
    molecular_context: 'intramolecular',
    amount: 2,
  };
  const inter2 = {
    type: 'add',
    molecular_context: 'intermolecular',
    amount: 3,
  };
  const intra2 = {
    type: 'add',
    molecular_context: 'intramolecular',
    amount: 4,
  };
  const shared = { type: 'mix', repetitions: 3 };
  const session = {
    session_type: 'reaction',
    actions: [inter1, intra1, inter2, intra2, shared],
  };
  const before = structuredClone(session);
  const reordered = replaceContextActions(session, 'intermolecular', [
    inter2,
    inter1,
    shared,
  ]);
  assert.deepEqual(reordered, [inter2, intra1, inter1, intra2, shared]);
  assert.deepEqual(
    actionsForContext({ ...session, actions: reordered }, 'intramolecular'),
    [intra1, intra2, shared],
  );
  const removed = replaceContextActions(session, 'intermolecular', [
    inter2,
    shared,
  ]);
  assert.deepEqual(removed, [intra1, inter2, intra2, shared]);
  assert.deepEqual(replaceContextActions(session, 'intermolecular', []), [
    intra1,
    intra2,
  ]);
  assert.deepEqual(session, before);
  assert.equal(reordered[1], intra1);
  assert.equal(removed[2], intra2);
});

test('collapsed action summaries preserve fractional quantities, units and routing', () => {
  const action = {
    type: 'add',
    material_smarts: '[#7]',
    amount: 1.5,
    quantity_unit: 'moleq',
    solvent: 'DMF',
    concentration: 0.5,
    from_plate_role: 'startingmaterial',
    from_plate_role_index: 2,
    to_plate_role: 'reaction',
    to_plate_role_index: 1,
  };
  const before = structuredClone(action);
  assert.deepEqual(actionSummary(action), {
    title: 'Add reactant · 1.5 eq',
    details: 'In DMF · 0.5 mol/L',
    route: 'Starting material 2 → Reaction 1',
  });
  assert.deepEqual(action, before);
  assert.match(
    actionSummary({ ...action, amount: 0.0000001 }).title,
    /0\.0000001 eq/,
  );
  assert.equal(
    actionSummary({ ...action, quantity_unit: 'uL', amount: 100 }).title,
    'Add reactant · 100 µL',
  );
});

test('stirring, extraction and mixing summaries describe the current draft without inventing defaults', () => {
  assert.equal(
    actionSummary({
      type: 'stir',
      temperature: -5.5,
      temperature_unit: 'degC',
      duration: 1.5,
      duration_unit: 'h',
    }).title,
    'Stir at -5.5 °C for 1.5 h',
  );
  assert.equal(
    actionSummary({ type: 'stir', temperature: 0, temperature_unit: 'degC' })
      .title,
    'Stir at 0 °C',
  );
  assert.equal(actionSummary({ type: 'stir' }).title, 'Stir');
  assert.equal(
    actionSummary({ type: 'extract', layer: 'bottom', volume: 250 }).title,
    'Extract bottom layer · 250 µL',
  );
  assert.equal(
    actionSummary({
      type: 'mix',
      repetitions: 3,
      plate_role: 'workup',
      plate_role_index: 2,
    }).route,
    'Workup 2',
  );
});

test('material thumbnails use actual SMILES or SMARTS, including extraction materials', () => {
  assert.deepEqual(
    materialStructure({ type: 'add', material_smarts: '[#7]' }),
    { text: '[#7]', kind: 'smarts' },
  );
  assert.deepEqual(
    materialStructure({
      type: 'add',
      material_smiles: 'CN',
      material_smarts: '[#7]',
    }),
    { text: 'CN', kind: 'smiles' },
  );
  assert.deepEqual(materialStructure({ type: 'extract', smiles: 'CCO' }), {
    text: 'CCO',
    kind: 'smiles',
  });
  assert.equal(materialStructure({ type: 'mix' }).text, '');
});

import assert from 'node:assert/strict';
import test from 'node:test';
import {
  buildDesign,
  evenlySpaced,
  initialVariable,
  variableDetails,
  parseScreeningTemplate,
} from './screeningDesign.js';

const template = {
  action_ids: { acid: { session: 2, actionnumber: 1 } },
  variables: {
    acid_equiv: { action_id: 'acid', path: 'equivalents' },
    acid_solvent: { action_id: 'acid', path: 'solvent' },
  },
};
const numeric = {
  ...initialVariable({ value: 1, numeric: true }),
  vary: true,
  min: 1,
  max: 3,
  steps: 3,
  points: [1, 1.5, 3],
};

test('incomplete or malformed JSON templates cannot crash the visual editor', () => {
  for (const text of [
    '{',
    'null',
    '42',
    '[]',
    '{"base":"A.b","action_ids":{},"variables":{"v":null}}',
    '{"base":"A.b","action_ids":{},"variables":[]}',
  ])
    assert.throws(() => parseScreeningTemplate(text));
  assert.deepEqual(
    parseScreeningTemplate(
      JSON.stringify({ ...template, base: 'Amidation.standard' }),
    ).variables,
    template.variables,
  );
});

test('inclusive ranges use a point count and handle negative or single-point ranges', () => {
  assert.deepEqual(evenlySpaced(1, 3, 3), [1, 2, 3]);
  assert.deepEqual(evenlySpaced(-20, 20, 3), [-20, 0, 20]);
  assert.deepEqual(evenlySpaced(2, 2, 1), [2]);
  for (const args of [
    ['', 3, 3],
    [3, 1, 3],
    [1, 3, 0],
    [1, 3, 2.5],
    [1, 3, 51],
    [1, Infinity, 3],
  ])
    assert.deepEqual(evenlySpaced(...args), []);
});

test('manual point adjustments survive the numeric/text Cartesian product', () => {
  const matrix = buildDesign(
    template,
    {
      acid_equiv: numeric,
      acid_solvent: { vary: true, numeric: false, choices: 'DMF, MeCN, DMF, ' },
    },
    'trial',
    { session_order: 'reverse', order_preset: '' },
  );
  assert.equal(matrix.count, 6);
  assert.deepEqual(
    matrix.rows.map((row) => [row.acid_equiv, row.acid_solvent]),
    [
      [1, 'DMF'],
      [1, 'MeCN'],
      [1.5, 'DMF'],
      [1.5, 'MeCN'],
      [3, 'DMF'],
      [3, 'MeCN'],
    ],
  );
  assert.equal(matrix.rows[5].recipe_name, 'trial-6');
  assert.equal(matrix.rows[5].session_order, 'reverse');
  assert.ok(!('order_preset' in matrix.rows[0]));
});

test('disabled factors retain the base by omitting overrides; text values remain text', () => {
  assert.deepEqual(
    buildDesign(template, { acid_equiv: { ...numeric, vary: false } }, 'base')
      .rows,
    [{ recipe_name: 'base-1' }],
  );
  assert.equal(
    buildDesign(
      template,
      { acid_solvent: { vary: true, numeric: false, choices: '001, 002' } },
      'test',
    ).rows[0].acid_solvent,
    '001',
  );
});

test('invalid and excessive screens never allocate or submit a matrix', () => {
  for (const points of [
    [1, '', 3],
    [1, 1, 3],
    [1, 4, 3],
    [1, 2],
  ]) {
    const matrix = buildDesign(
      template,
      { acid_equiv: { ...numeric, points } },
      'bad',
    );
    assert.ok(matrix.error);
    assert.deepEqual(matrix.rows, []);
  }
  assert.ok(
    buildDesign(
      template,
      { acid_solvent: { vary: true, numeric: false, choices: ', ' } },
      'bad',
    ).error,
  );
  assert.ok(buildDesign(template, {}, ' ').error);
  const matrix = buildDesign(
    template,
    {
      acid_equiv: { ...numeric, steps: 50, points: evenlySpaced(1, 3, 50) },
      acid_solvent: {
        vary: true,
        numeric: false,
        choices: Array.from({ length: 11 }, (_, i) => `S${i}`).join(','),
      },
    },
    'large',
  );
  assert.equal(matrix.count, 550);
  assert.deepEqual(matrix.rows, []);
});

test('base values resolve the intended session/action and amount alias with units', () => {
  const document = {
    action_sessions: [
      { actions: [{ amount: 99 }] },
      { actions: [{ amount: 1.2, quantity_unit: 'moleq', solvent: 'DMF' }] },
    ],
  };
  assert.deepEqual(variableDetails(template, document, 'acid_equiv'), {
    value: 1.2,
    unit: 'moleq',
    numeric: true,
    action: 'acid',
  });
  assert.equal(
    variableDetails(template, document, 'acid_solvent').value,
    'DMF',
  );
  assert.equal(
    variableDetails(template, undefined, 'acid_equiv').numeric,
    true,
  );
});

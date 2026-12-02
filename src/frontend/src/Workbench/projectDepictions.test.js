import test from 'node:test';
import assert from 'node:assert/strict';
import { reactionSmiles } from '../Images/chemistry.js';

test('project schemes accept nested molecule records and reaction-settings strings', () => {
  const nested = {
    reactants: [{ smiles: 'CC(=O)O' }, { smiles: 'CN' }],
    products: [{ smiles: 'CNC(C)=O' }],
  };
  const settings = { reactants: ['CC(=O)O', 'CN'], products: ['CNC(C)=O'] };
  assert.equal(reactionSmiles(nested), 'CC(=O)O.CN>>CNC(C)=O');
  assert.equal(reactionSmiles(settings), reactionSmiles(nested));
});

test('missing chemistry produces a placeholder rather than an incomplete reaction', () => {
  for (const reaction of [
    null,
    {},
    { reactants: null },
    { reactants: ['C'], products: [] },
    { reactants: ['C', ''], products: ['CN'] },
    { reactants: [{ smiles: 'C' }, {}], products: ['CN'] },
  ]) {
    assert.equal(reactionSmiles(reaction), '');
  }
});

test('scheme assembly retains stereochemistry, salts and every product', () => {
  assert.equal(
    reactionSmiles({
      reactants: ['C[C@H](N)C(=O)O', '[Na+].[Cl-]'],
      products: ['C[C@@H](N)C(=O)O', '[Na+].[Cl-]'],
    }),
    'C[C@H](N)C(=O)O.[Na+].[Cl-]>>C[C@@H](N)C(=O)O.[Na+].[Cl-]',
  );
});

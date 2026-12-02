import assert from 'node:assert/strict';
import test from 'node:test';
import {
  latestRecipeOptions,
  reactionDraft,
  reactionPatch,
} from '../Project/reactionEditing.js';

const data = {
  reaction_class: 'Amidation',
  recipe: { id: 2 },
  is_control: false,
  target: { concentration: 10, volume: 100 },
};
test('control-only edits never send chemistry or scale fields', () => {
  const draft = reactionDraft(data);
  assert.deepEqual(reactionPatch(data, draft), {});
  assert.deepEqual(reactionPatch(data, { ...draft, is_control: true }), {
    is_control: true,
  });
  assert.deepEqual(
    reactionPatch(data, { ...draft, recipe_id: '2', concentration: '10.0' }),
    {},
  );
  assert.equal(data.is_control, false);
});
test('recipe/scale edits address only their intended parameters', () => {
  const draft = reactionDraft(data);
  assert.deepEqual(reactionPatch(data, { ...draft, volume: '125.5' }), {
    volume: 125.5,
  });
  assert.deepEqual(
    reactionPatch(data, { ...draft, reaction_class: 'Other', recipe_id: '9' }),
    { reaction_class: 'Other', recipe_id: 9 },
  );
  const recipes = [
    { id: 1, reaction_class: 'Amidation', name: 'standard', version: 1 },
    { id: 3, reaction_class: 'Other', name: 'standard', version: 1 },
    { id: 2, reaction_class: 'Amidation', name: 'standard', version: 2 },
  ];
  assert.deepEqual(
    latestRecipeOptions(recipes).map((recipe) => recipe.id),
    [2, 3],
  );
  assert.equal(recipes.length, 3);
});

export function latestRecipeOptions(recipes) {
  const latest = new Map();
  for (const recipe of recipes) {
    const key = JSON.stringify([recipe.reaction_class, recipe.name]);
    if (!latest.has(key) || latest.get(key).version < recipe.version)
      latest.set(key, recipe);
  }
  return [...latest.values()];
}

export function reactionDraft(data) {
  return {
    reaction_class: data.reaction_class,
    recipe_id: data.recipe?.id || '',
    concentration: String(data.target.concentration),
    volume: String(data.target.volume),
    is_control: data.is_control,
  };
}

export function reactionPatch(data, draft) {
  const patch = {};
  if (
    draft.reaction_class !== data.reaction_class ||
    String(draft.recipe_id) !== String(data.recipe?.id || '')
  ) {
    patch.reaction_class = draft.reaction_class;
    patch.recipe_id = Number(draft.recipe_id);
  }
  for (const key of ['concentration', 'volume']) {
    if (Number(draft[key]) !== data.target[key])
      patch[key] = Number(draft[key]);
  }
  if (draft.is_control !== data.is_control) patch.is_control = draft.is_control;
  return patch;
}

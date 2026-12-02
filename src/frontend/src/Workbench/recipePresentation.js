export const unitLabels = {
  moleq: 'eq',
  masseq: 'mass eq',
  uL: 'µL',
  uM: 'µM',
  degC: '°C',
  m: 'min',
};
const present = (value) =>
  value !== null && value !== undefined && value !== '';
const quantity = (value, unit = '') =>
  present(value)
    ? `${typeof value === 'number' ? value.toLocaleString('en-GB', { maximumSignificantDigits: 8 }) : value}${unit ? ` ${unitLabels[unit] || unit}` : ''}`
    : '';
const roleNames = {
  startingmaterial: 'Starting material',
  reaction: 'Reaction',
  workup: 'Workup',
  spefilter: 'SPE filter',
  lcms: 'LCMS',
  xchem: 'XChem',
  nmr: 'NMR',
  solvent: 'Solvent',
  analyse: 'Analysis',
};
const plate = (role, index, fallback) =>
  role
    ? `${roleNames[role] || role}${present(index) ? ` ${index}` : ''}`
    : fallback;

export function actionsForContext(session, context) {
  return session.actions.filter(
    (action) =>
      session.session_type !== 'reaction' ||
      action.type !== 'add' ||
      !action.molecular_context ||
      action.molecular_context === context,
  );
}

export function replaceContextActions(session, context, nextActions) {
  const visible = new Set(actionsForContext(session, context));
  const retained = new Set(nextActions);
  let index = 0;
  // Reorder the visible slots without moving or deleting the other route.
  return session.actions
    .filter((action) => !visible.has(action) || retained.has(action))
    .map((action) => (visible.has(action) ? nextActions[index++] : action));
}

export function materialStructure(action) {
  // A specific material structure takes precedence when both fields are set.
  if (action.type === 'add')
    return {
      text: action.material_smiles || action.material_smarts || '',
      kind: action.material_smiles ? 'smiles' : 'smarts',
    };
  return {
    text: action.type === 'extract' ? action.smiles || '' : '',
    kind: 'smiles',
  };
}

export function actionSummary(action) {
  const transfer = ['add', 'extract'].includes(action.type);
  const route = transfer
    ? `${plate(action.from_plate_role, action.from_plate_role_index, 'Source not set')} → ${plate(action.to_plate_role, action.to_plate_role_index, 'Destination not set')}`
    : plate(action.plate_role, action.plate_role_index, 'Plate not set');
  const solution = [
    action.solvent && `In ${action.solvent}`,
    present(action.concentration) && quantity(action.concentration, 'mol/L'),
    present(action.density) && quantity(action.density, 'g/mL'),
  ].filter(Boolean);
  if (action.type === 'add')
    return {
      title: [
        `Add ${action.material_smiles ? 'reagent' : action.material_smarts ? 'reactant' : 'material'}`,
        quantity(action.amount, action.quantity_unit),
      ]
        .filter(Boolean)
        .join(' · '),
      details: [...solution, action.molecular_context]
        .filter(Boolean)
        .join(' · '),
      route,
    };
  if (action.type === 'stir')
    return {
      title: [
        'Stir',
        present(action.temperature) &&
          `at ${quantity(action.temperature, action.temperature_unit)}`,
        present(action.duration) &&
          `for ${quantity(action.duration, action.duration_unit)}`,
      ]
        .filter(Boolean)
        .join(' '),
      details: action.stirring_speed ? `${action.stirring_speed} stirring` : '',
      route,
    };
  if (action.type === 'extract')
    return {
      title: [
        `Extract${action.layer ? ` ${action.layer} layer` : ''}`,
        quantity(action.volume, 'uL'),
      ]
        .filter(Boolean)
        .join(' · '),
      details: solution.join(' · '),
      route,
    };
  return {
    title: `Mix${present(action.repetitions) ? ` · ${action.repetitions} repetitions` : ''}`,
    details: '',
    route,
  };
}

const numericFields = new Set([
  'equivalents',
  'amount',
  'concentration',
  'density',
  'temperature',
  'duration',
  'volume',
  'bottom_layer_volume',
  'repetitions',
  'plate_role_index',
  'from_plate_role_index',
  'to_plate_role_index',
]);

export function parseScreeningTemplate(text) {
  const data = JSON.parse(text);
  const object = (value) =>
    value && typeof value === 'object' && !Array.isArray(value);
  if (
    !object(data) ||
    typeof data.base !== 'string' ||
    !object(data.action_ids) ||
    (data.variables !== undefined && !object(data.variables)) ||
    (data.session_ids !== undefined && !object(data.session_ids))
  ) {
    throw new Error(
      'A template needs a base recipe name, action_ids, and object-valued variables/session_ids.',
    );
  }
  for (const variable of Object.values(data.variables || {})) {
    const location = data.action_ids[variable?.action_id];
    if (
      !object(variable) ||
      typeof variable.path !== 'string' ||
      !variable.path ||
      !object(location) ||
      !Number.isInteger(location.session) ||
      location.session < 1 ||
      !Number.isInteger(location.actionnumber) ||
      location.actionnumber < 1
    ) {
      throw new Error(
        'Each variable needs a path and an action_id mapped to positive session/action numbers.',
      );
    }
  }
  return data;
}

export function variableDetails(template, document, name) {
  const variable = template.variables[name];
  const location = template.action_ids?.[variable.action_id];
  const action =
    document?.action_sessions?.[location?.session - 1]?.actions?.[
      location?.actionnumber - 1
    ];
  const parts = variable.path.replace(/\[(\d+)\]/g, '.$1').split('.');
  const value = parts.reduce(
    (item, key, index) =>
      item?.[index === 0 && key === 'equivalents' ? 'amount' : key],
    action,
  );
  const field = parts.at(-1);
  const unit =
    field === 'equivalents' || field === 'amount'
      ? action?.quantity_unit
      : field === 'temperature'
        ? action?.temperature_unit
        : field === 'duration'
          ? action?.duration_unit
          : '';
  return {
    value,
    unit,
    numeric: typeof value === 'number' || numericFields.has(field),
    action: variable.action_id,
  };
}

export function evenlySpaced(min, max, steps) {
  if (
    min === '' ||
    max === '' ||
    !Number.isFinite(Number(min)) ||
    !Number.isFinite(Number(max)) ||
    !Number.isInteger(Number(steps)) ||
    steps < 1 ||
    steps > 50 ||
    Number(min) > Number(max)
  )
    return [];
  return Array.from({ length: Number(steps) }, (_, index) =>
    Number(
      (
        Number(min) +
        (Number(max) - Number(min)) * (steps === 1 ? 0 : index / (steps - 1))
      ).toPrecision(12),
    ),
  );
}

export function initialVariable(details) {
  const min =
    details.numeric && Number.isFinite(details.value) ? details.value : 0;
  return {
    vary: false,
    numeric: details.numeric,
    min,
    max: min + 1,
    steps: 3,
    points: evenlySpaced(min, min + 1, 3),
    choices: details.value == null ? '' : String(details.value),
  };
}

export function buildDesign(template, variables, prefix, ordering = {}) {
  let count = 1;
  const factors = [];
  for (const name of Object.keys(template?.variables || {})) {
    const variable = variables[name];
    if (!variable?.vary) continue;
    let values;
    if (variable.numeric) {
      values = variable.points.map((point) =>
        point === '' ? NaN : Number(point),
      );
      if (
        !evenlySpaced(variable.min, variable.max, variable.steps).length ||
        values.length !== Number(variable.steps) ||
        values.some(
          (point, index) =>
            !Number.isFinite(point) ||
            point < Number(variable.min) ||
            point > Number(variable.max) ||
            (index > 0 && point <= values[index - 1]),
        )
      ) {
        return {
          count: 0,
          rows: [],
          error: `${name}: enter valid bounds, 1–50 points, and distinct increasing values within the bounds.`,
        };
      }
    } else {
      values = [
        ...new Set(
          variable.choices
            .split(',')
            .map((value) => value.trim())
            .filter(Boolean),
        ),
      ];
      if (!values.length)
        return {
          count: 0,
          rows: [],
          error: `${name}: enter at least one choice.`,
        };
    }
    count *= values.length;
    factors.push([name, values]);
  }
  if (count > 500)
    return {
      count,
      rows: [],
      error:
        'This screen exceeds 500 variants. Reduce the number of points or choices.',
    };
  if (!prefix.trim())
    return { count, rows: [], error: 'Enter a recipe name prefix.' };
  let rows = [{}];
  for (const [name, values] of factors)
    rows = rows.flatMap((row) =>
      values.map((value) => ({ ...row, [name]: value })),
    );
  const extras = Object.fromEntries(
    Object.entries(ordering).filter(([, value]) => value !== ''),
  );
  return {
    count,
    rows: rows.map((row, index) => ({
      ...extras,
      ...row,
      recipe_name: `${prefix.trim()}-${index + 1}`,
    })),
  };
}

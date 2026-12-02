export const projectFields = [
  { name: 'name', label: 'Project name', maxLength: 100 },
  { name: 'proteintarget', label: 'Protein target name', maxLength: 100 },
  { name: 'submittername', label: 'Submitter name', maxLength: 255 },
  { name: 'submitterorganisation', label: 'Organisation', maxLength: 100 },
];

const normalise = (value) =>
  String(value ?? '')
    .trim()
    .toLowerCase();
const newest = (project) =>
  String(project.id).startsWith('#')
    ? Number.MAX_SAFE_INTEGER
    : Date.parse(project.init_date) || 0;

export function groupProjects(projects, search = '') {
  const terms = normalise(search).split(/\s+/).filter(Boolean);
  const groups = new Map();
  for (const project of [...projects].sort((a, b) => newest(b) - newest(a))) {
    const searchable = projectFields
      .map(({ name }) => normalise(project[name]))
      .join(' ');
    const protein = String(project.proteintarget ?? '').trim();
    const key = protein ? `protein:${normalise(protein)}` : 'unassigned';
    if (!groups.has(key))
      groups.set(key, { key, name: protein || 'Unassigned', projects: [] });
    // Choose the display spelling before filtering so searching does not
    // change a protein heading between case variants of the same name.
    if (terms.every((term) => searchable.includes(term)))
      groups.get(key).projects.push(project);
  }
  return [...groups.values()]
    .filter((group) => group.projects.length)
    .sort(
      (a, b) =>
        Number(a.key === 'unassigned') - Number(b.key === 'unassigned') ||
        a.name.localeCompare(b.name, 'en', { sensitivity: 'base' }),
    );
}

export function projectDraft(project) {
  return Object.fromEntries(
    projectFields.map(({ name }) => [name, project[name] ?? '']),
  );
}

export function projectPatch(project, draft) {
  return Object.fromEntries(
    projectFields.flatMap(({ name }) => {
      if (draft[name] === (project[name] ?? '')) return [];
      const value = draft[name].trim();
      return value !== (project[name] ?? '') ? [[name, value]] : [];
    }),
  );
}

export function projectErrors(project, draft) {
  const patch = projectPatch(project, draft);
  return Object.fromEntries(
    projectFields.flatMap(({ name, label, maxLength }) => {
      // Older projects may have missing metadata. Partial edits need not fill
      // unrelated legacy fields; changed values follow the API's validation.
      if (!(name in patch)) return [];
      const value = draft[name].trim();
      let error = !value
        ? `${label} is required.`
        : value.length > maxLength
          ? `Use at most ${maxLength} characters.`
          : '';
      if (!error && name === 'name' && !/^[a-zA-Z0-9_ -]+$/.test(value)) {
        error = 'Use letters, numbers, spaces, hyphens or underscores.';
      }
      return error ? [[name, error]] : [];
    }),
  );
}

export function projectDate(value) {
  const date = new Date(value);
  return value && Number.isFinite(date.getTime())
    ? date.toLocaleDateString('en-GB')
    : 'Not available';
}

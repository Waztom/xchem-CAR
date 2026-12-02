import test from 'node:test';
import assert from 'node:assert/strict';
import {
  groupProjects,
  projectDraft,
  projectPatch,
  projectErrors,
  projectDate,
} from '../Layout/projectPresentation.js';

const projects = [
  {
    id: 1,
    name: 'First library',
    proteintarget: 'BRD4',
    submittername: 'Alice',
    submitterorganisation: 'Oxford',
    init_date: '2026-11-01T12:00:00Z',
  },
  {
    id: 2,
    name: 'Follow up',
    proteintarget: ' brd4 ',
    submittername: 'Bob',
    submitterorganisation: 'Oxford',
    init_date: '2026-12-01T12:00:00Z',
  },
  {
    id: 3,
    name: 'Other protein',
    proteintarget: 'ABL1',
    submittername: 'Alice',
    init_date: '2026-10-01T12:00:00Z',
  },
  {
    id: 4,
    name: 'Legacy',
    proteintarget: '  ',
    init_date: '2026-09-01T12:00:00Z',
  },
];

test('proteins group without case or surrounding spaces and projects are newest first', () => {
  const before = JSON.stringify(projects);
  const groups = groupProjects(projects);
  assert.deepEqual(
    groups.map((group) => group.key),
    ['protein:abl1', 'protein:brd4', 'unassigned'],
  );
  assert.deepEqual(
    groups[1].projects.map((project) => project.id),
    [2, 1],
  );
  assert.equal(groups[1].name, 'brd4'); // Preserve the spelling of the newest project.
  assert.equal(groups[2].name, 'Unassigned');
  assert.equal(JSON.stringify(projects), before);
});

test('search matches terms across names, proteins, submitters and organisations', () => {
  for (const [query, ids] of [
    ['BRD4 ALICE', [1]],
    ['OXFORD follow', [2]],
    ['library', [1]],
    ['Alice', [3, 1]],
    ['unfindable', []],
  ]) {
    assert.deepEqual(
      groupProjects(projects, query).flatMap((group) =>
        group.projects.map((project) => project.id),
      ),
      ids,
    );
  }
  assert.equal(groupProjects([], 'anything').length, 0);
  assert.equal(groupProjects(projects, 'BRD4 Alice')[0].name, 'brd4');
});

test('unassigned metadata cannot collide with a real protein called Unassigned', () => {
  const groups = groupProjects([
    { id: 1, proteintarget: null },
    { id: 2, proteintarget: 'Unassigned' },
  ]);
  assert.deepEqual(
    groups.map((group) => group.key),
    ['protein:unassigned', 'unassigned'],
  );
  assert.equal(
    groupProjects([
      { id: '#1', name: 'Pending', proteintarget: 'BRD4' },
      ...projects,
    ])[1].projects[0].id,
    '#1',
  );
});

test('partial detail edits send only changed metadata and keep legacy values intact', () => {
  const original = { ...projects[1], submitterorganisation: '' };
  const draft = projectDraft(original);
  assert.deepEqual(projectPatch(original, draft), {});
  draft.submittername = '  Claire  ';
  assert.deepEqual(projectPatch(original, draft), { submittername: 'Claire' });
  assert.deepEqual(projectErrors(original, draft), {});
  assert.equal(original.proteintarget, ' brd4 ');
  assert(!('init_date' in projectDraft(original)));
});

test('detail validation accepts upload-style names and rejects invalid edits', () => {
  const original = projects[0];
  assert.deepEqual(
    projectErrors(original, {
      ...projectDraft(original),
      name: 'Project 2 - follow_up',
    }),
    {},
  );
  for (const name of [' ', 'bad/name', 'x'.repeat(101)]) {
    assert(projectErrors(original, { ...projectDraft(original), name }).name);
  }
  assert(
    projectErrors(original, { ...projectDraft(original), proteintarget: '' })
      .proteintarget,
  );
  assert(
    projectErrors(original, {
      ...projectDraft(original),
      submittername: 'x'.repeat(256),
    }).submittername,
  );
});

test('missing dates have a readable fallback', () => {
  assert.equal(projectDate(null), 'Not available');
  assert.equal(projectDate('invalid'), 'Not available');
  assert.equal(projectDate('2026-12-01T12:00:00Z'), '01/12/2026');
});

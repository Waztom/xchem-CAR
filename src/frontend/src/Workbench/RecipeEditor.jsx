import React, { useRef, useState } from 'react';
import {
  Alert,
  Accordion,
  AccordionDetails,
  AccordionSummary,
  Button,
  Box,
  Checkbox,
  FormControlLabel,
  MenuItem,
  Stack,
  TextField,
  ToggleButton,
  ToggleButtonGroup,
  Typography,
} from '@mui/material';
import ExpandMoreIcon from '@mui/icons-material/ExpandMore';
import { Actions, SelectField } from './shared';
import { ChemistryPreview } from './ChemistryPreview';
import { RecipeActionCard } from './RecipeActionCard';
import { ValueUnitField } from './ValueUnitField';
import { actionsForContext, replaceContextActions } from './recipePresentation';

const roles = [
  'reaction',
  'workup',
  'spefilter',
  'lcms',
  'xchem',
  'nmr',
  'startingmaterial',
  'solvent',
  'analyse',
];
const routing = {
  from_plate_role: roles,
  from_plate_role_index: 'number',
  to_plate_role: roles,
  to_plate_role_index: 'number',
};
const plate = { plate_role: roles, plate_role_index: 'number' };
const fields = {
  add: {
    material_smarts: 'text',
    material_smiles: 'text',
    molecular_context: ['intermolecular', 'intramolecular'],
    amount: 'number',
    quantity_unit: ['moleq', 'masseq', 'uL', 'mL', 'mg', 'g', 'M', 'uM'],
    solvent: 'text',
    concentration: 'number',
    density: 'number',
    ...routing,
  },
  stir: {
    temperature: 'number',
    temperature_unit: ['degC', 'K'],
    duration: 'number',
    duration_unit: ['s', 'm', 'h'],
    stirring_speed: ['gentle', 'normal', 'vigorous'],
    ...plate,
  },
  extract: {
    layer: ['top', 'bottom'],
    volume: 'number',
    bottom_layer_volume: 'number',
    smiles: 'text',
    solvent: 'text',
    concentration: 'number',
    ...routing,
  },
  mix: { repetitions: 'number', ...plate },
};
export const newAction = (type) =>
  ({
    add: {
      type,
      amount: 1,
      quantity_unit: 'moleq',
      from_plate_role: 'startingmaterial',
      from_plate_role_index: 1,
      to_plate_role: 'reaction',
      to_plate_role_index: 1,
    },
    stir: {
      type,
      temperature: 25,
      temperature_unit: 'degC',
      duration: 1,
      duration_unit: 'h',
      stirring_speed: 'normal',
      plate_role: 'reaction',
      plate_role_index: 1,
    },
    extract: {
      type,
      layer: 'bottom',
      volume: 100,
      from_plate_role: 'reaction',
      from_plate_role_index: 1,
      to_plate_role: 'workup',
      to_plate_role_index: 1,
    },
    mix: { type, repetitions: 3, plate_role: 'reaction', plate_role_index: 1 },
  })[type];
export const blankRecipe = () => ({
  reaction_class: '',
  name: 'standard',
  description: '',
  created_by: '',
  intramolecular: false,
  estimated_yield: null,
  reaction_smarts: [],
  references: '',
  action_sessions: [
    {
      session_type: 'reaction',
      driver: 'robot',
      continuation: false,
      actions: [{ ...newAction('add'), molecular_context: 'intermolecular' }],
    },
  ],
});
const move = (items, index, delta) => {
  const copy = [...items];
  [copy[index], copy[index + delta]] = [copy[index + delta], copy[index]];
  return copy;
};
const Reorder = ({ index, items, onChange, noun }) => (
  <Actions>
    <Button
      size="small"
      aria-label={`Move ${noun} ${index + 1} up`}
      disabled={index === 0}
      onClick={() => onChange(move(items, index, -1))}
    >
      ↑
    </Button>
    <Button
      size="small"
      aria-label={`Move ${noun} ${index + 1} down`}
      disabled={index === items.length - 1}
      onClick={() => onChange(move(items, index, 1))}
    >
      ↓
    </Button>
    <Button
      size="small"
      color="error"
      onClick={() =>
        onChange(items.filter((_, position) => position !== index))
      }
    >
      Remove {noun}
    </Button>
  </Actions>
);

const addRows = [
  ['Chemistry', ['material_smarts', 'material_smiles']],
  ['Amount and context', ['molecular_context', 'amount']],
  ['Solvent and concentration', ['solvent', 'concentration', 'density']],
  ['Start and destination', Object.keys(routing)],
];
const fieldLabel = (key) =>
  ({
    material_smarts: 'Material SMARTS',
    material_smiles: 'Material SMILES',
    amount: 'Amount / equivalents',
    from_plate_role: 'From plate role',
    from_plate_role_index: 'From plate index',
    to_plate_role: 'To plate role',
    to_plate_role_index: 'To plate index',
  })[key] || key.replaceAll('_', ' ');

const unitFields = {
  amount: {
    key: 'quantity_unit',
    options: fields.add.quantity_unit,
    label: 'Quantity unit',
  },
  temperature: {
    key: 'temperature_unit',
    options: fields.stir.temperature_unit,
    label: 'Temperature unit',
  },
  duration: {
    key: 'duration_unit',
    options: fields.stir.duration_unit,
    label: 'Duration unit',
  },
};
const fixedUnits = {
  concentration: 'mol/L',
  density: 'g/mL',
  volume: 'uL',
  bottom_layer_volume: 'uL',
};

function ActionFields({ action, onChange }) {
  const definitions = fields[action.type] || {};
  const rows =
    action.type === 'add'
      ? addRows
      : [
          [
            'Conditions',
            Object.keys(definitions).filter(
              (key) => !['temperature_unit', 'duration_unit'].includes(key),
            ),
          ],
        ];
  return (
    <Stack spacing={2}>
      {rows.map(([title, keys]) => (
        <Stack key={title} spacing={1}>
          <Typography variant="caption" color="text.secondary">
            {title}
          </Typography>
          <Box
            sx={{
              display: 'grid',
              gap: 1.5,
              gridTemplateColumns: {
                xs: 'minmax(0, 1fr)',
                sm: `repeat(${Math.min(keys.length, 2)}, minmax(0, 1fr))`,
                md:
                  title === 'Amount and context'
                    ? 'minmax(0, 240px) minmax(0, 280px)'
                    : `repeat(${Math.min(keys.length, 4)}, minmax(0, 1fr))`,
              },
              maxWidth: 1100,
            }}
          >
            {keys.map((key) => {
              const type = definitions[key];
              const pair = unitFields[key];
              if (pair || fixedUnits[key])
                return (
                  <ValueUnitField
                    key={key}
                    label={fieldLabel(key)}
                    value={action[key]}
                    onChange={(next) => onChange({ ...action, [key]: next })}
                    unit={pair ? action[pair.key] : fixedUnits[key]}
                    units={pair?.options}
                    unitLabel={pair?.label}
                    onUnitChange={
                      pair
                        ? (next) => onChange({ ...action, [pair.key]: next })
                        : undefined
                    }
                  />
                );
              return (
                <TextField
                  key={key}
                  size="small"
                  fullWidth
                  label={fieldLabel(key)}
                  select={Array.isArray(type)}
                  type={type === 'number' ? 'number' : undefined}
                  value={action[key] ?? ''}
                  helperText={
                    key === 'molecular_context'
                      ? 'Both routes applies to either reaction type'
                      : key === 'material_smarts'
                        ? 'Query pattern for a reactant'
                        : key === 'material_smiles'
                          ? 'Or a specific reagent structure'
                          : undefined
                  }
                  onChange={(e) =>
                    onChange({
                      ...action,
                      [key]:
                        e.target.value === ''
                          ? null
                          : type === 'number'
                            ? Number(e.target.value)
                            : e.target.value,
                    })
                  }
                  inputProps={type === 'number' ? { step: 'any' } : undefined}
                >
                  {Array.isArray(type) && [
                    <MenuItem key="empty" value="">
                      {key === 'molecular_context' ? 'Both routes' : 'None'}
                    </MenuItem>,
                    ...type.map((option) => (
                      <MenuItem key={option} value={option}>
                        {option}
                      </MenuItem>
                    )),
                  ]}
                </TextField>
              );
            })}
          </Box>
        </Stack>
      ))}
    </Stack>
  );
}

export function RecipeEditor({ value, onChange }) {
  const ids = useRef(new WeakMap());
  const sequence = useRef(0);
  const initiallyOpen = useRef(new Set());
  const [openActions, setOpenActions] = useState({});
  const [selectedContext, setSelectedContext] = useState('intermolecular');
  const getId = (item) => {
    if (!ids.current.has(item)) {
      const id = `item-${++sequence.current}`;
      ids.current.set(item, id);
      if (item.type && !value.reaction_class) initiallyOpen.current.add(id);
    }
    return ids.current.get(item);
  };
  const keepId = (before, after) => {
    ids.current.set(after, getId(before));
    return after;
  };
  const set = (key, next) => onChange({ ...value, [key]: next });
  const sessions = value.action_sessions;
  const supportsIntramolecular =
    value.intramolecular ||
    sessions.some(
      (session) =>
        session.session_type === 'reaction' &&
        session.actions.some(
          (action) =>
            action.type === 'add' &&
            action.molecular_context === 'intramolecular',
        ),
    );
  const context = supportsIntramolecular ? selectedContext : 'intermolecular';
  const setSession = (index, session) =>
    set(
      'action_sessions',
      sessions.map((item, position) =>
        position === index ? keepId(item, session) : item,
      ),
    );
  return (
    <Stack spacing={2}>
      <Actions>
        {['reaction_class', 'name', 'created_by'].map((key) => (
          <TextField
            key={key}
            size="small"
            label={key.replaceAll('_', ' ')}
            value={value[key] ?? ''}
            onChange={(e) => set(key, e.target.value)}
          />
        ))}
        <TextField
          size="small"
          label="Estimated yield (%)"
          type="number"
          inputProps={{ min: 0, max: 100 }}
          value={value.estimated_yield ?? ''}
          onChange={(e) =>
            set(
              'estimated_yield',
              e.target.value === '' ? null : Number(e.target.value),
            )
          }
        />
        <FormControlLabel
          control={
            <Checkbox
              checked={value.intramolecular}
              onChange={(e) => set('intramolecular', e.target.checked)}
            />
          }
          label="Supports intramolecular reactions"
        />
      </Actions>
      <TextField
        size="small"
        label="Description"
        value={value.description ?? ''}
        onChange={(e) => set('description', e.target.value)}
        multiline
      />
      <ChemistryPreview structures={value.reaction_smarts} />
      <TextField
        size="small"
        label="Reaction SMARTS (one per line)"
        value={value.reaction_smarts.join('\n')}
        onChange={(e) =>
          set('reaction_smarts', e.target.value.split('\n').filter(Boolean))
        }
        multiline
        minRows={2}
      />
      <TextField
        size="small"
        label="References"
        value={value.references ?? ''}
        onChange={(e) => set('references', e.target.value)}
        multiline
      />
      <Stack spacing={1}>
        <Typography variant="subtitle2">Reaction route</Typography>
        <ToggleButtonGroup
          exclusive
          size="small"
          value={context}
          onChange={(_, next) => {
            if (next) setSelectedContext(next);
          }}
          aria-label="Reaction route"
          sx={{ alignSelf: 'flex-start' }}
        >
          <ToggleButton value="intermolecular">Intermolecular</ToggleButton>
          <ToggleButton
            value="intramolecular"
            disabled={!supportsIntramolecular}
          >
            Intramolecular
          </ToggleButton>
        </ToggleButtonGroup>
        <Typography variant="body2" color="text.secondary">
          Showing the {context} route. Shared actions and session settings apply
          to both routes. Saving and exporting retain both routes.
          {!supportsIntramolecular &&
            ' Enable “Supports intramolecular reactions” to create an intramolecular route.'}
        </Typography>
      </Stack>
      {sessions.map((session, si) => {
        const visibleActions = actionsForContext(session, context);
        return (
          <Accordion key={getId(session)} defaultExpanded>
            <AccordionSummary expandIcon={<ExpandMoreIcon />}>
              <Typography>
                Session {si + 1} · {session.session_type} ·{' '}
                {visibleActions.length} actions
              </Typography>
            </AccordionSummary>
            <AccordionDetails>
              <Stack spacing={2}>
                <Reorder
                  index={si}
                  items={sessions}
                  onChange={(items) => set('action_sessions', items)}
                  noun="session"
                />
                <Actions>
                  <SelectField
                    label="Session type"
                    value={session.session_type}
                    onChange={(next) =>
                      setSession(si, { ...session, session_type: next })
                    }
                    options={[
                      'reaction',
                      'stir',
                      'workup',
                      'workup1',
                      'workup2',
                      'analyse',
                    ]}
                  />
                  <SelectField
                    label="Driver"
                    value={session.driver}
                    onChange={(next) =>
                      setSession(si, { ...session, driver: next })
                    }
                    options={['robot', 'human']}
                  />
                  <FormControlLabel
                    control={
                      <Checkbox
                        checked={session.continuation}
                        onChange={(e) =>
                          setSession(si, {
                            ...session,
                            continuation: e.target.checked,
                          })
                        }
                      />
                    }
                    label="Continuation"
                  />
                </Actions>
                {visibleActions.length === 0 && (
                  <Alert severity="info">
                    No actions apply to this session in the {context} route.
                  </Alert>
                )}
                <Actions>
                  <Button
                    size="small"
                    onClick={() =>
                      setOpenActions((current) => ({
                        ...current,
                        ...Object.fromEntries(
                          visibleActions.map((item) => [getId(item), true]),
                        ),
                      }))
                    }
                  >
                    Expand actions
                  </Button>
                  <Button
                    size="small"
                    onClick={() =>
                      setOpenActions((current) => ({
                        ...current,
                        ...Object.fromEntries(
                          visibleActions.map((item) => [getId(item), false]),
                        ),
                      }))
                    }
                  >
                    Collapse actions
                  </Button>
                </Actions>
                {visibleActions.map((action, ai) => (
                  <RecipeActionCard
                    key={getId(action)}
                    action={action}
                    index={ai}
                    expanded={
                      openActions[getId(action)] ??
                      initiallyOpen.current.has(getId(action))
                    }
                    onToggle={(next) =>
                      setOpenActions((current) => ({
                        ...current,
                        [getId(action)]: next,
                      }))
                    }
                  >
                    <Reorder
                      index={ai}
                      items={visibleActions}
                      noun="action"
                      onChange={(items) =>
                        setSession(si, {
                          ...session,
                          actions: replaceContextActions(
                            session,
                            context,
                            items,
                          ),
                        })
                      }
                    />
                    <ActionFields
                      action={action}
                      onChange={(next) =>
                        setSession(si, {
                          ...session,
                          actions: session.actions.map((item) =>
                            item === action ? keepId(action, next) : item,
                          ),
                        })
                      }
                    />
                  </RecipeActionCard>
                ))}
                <Actions>
                  {Object.keys(fields).map((type) => (
                    <Button
                      key={type}
                      onClick={() => {
                        const next = newAction(type);
                        if (
                          type === 'add' &&
                          session.session_type === 'reaction'
                        ) {
                          next.molecular_context = context;
                        }
                        setOpenActions((current) => ({
                          ...current,
                          [getId(next)]: true,
                        }));
                        setSession(si, {
                          ...session,
                          actions: [...session.actions, next],
                        });
                      }}
                    >
                      Add {type} action
                    </Button>
                  ))}
                </Actions>
              </Stack>
            </AccordionDetails>
          </Accordion>
        );
      })}
      <Button
        onClick={() =>
          set('action_sessions', [
            ...sessions,
            {
              session_type: 'reaction',
              driver: 'robot',
              continuation: false,
              actions: [],
            },
          ])
        }
      >
        Add session
      </Button>
    </Stack>
  );
}

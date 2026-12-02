import React, { useEffect, useState } from 'react';
import { Box, Tab, Tabs } from '@mui/material';
import { RecipesPanel } from './RecipesPanel';
import { ScreeningPanel } from './ScreeningPanel';
import { ChemistryPanel } from './ChemistryPanel';
import { MaintenancePanel } from './MaintenancePanel';
import { OpentronsPanel } from './OpentronsPanel';
import { useWorkspaceStore } from '../common/stores/workspaceStore';

const panels = [
  RecipesPanel,
  ScreeningPanel,
  ChemistryPanel,
  OpentronsPanel,
  MaintenancePanel,
];
const labels = [
  'Recipes',
  'Condition screening',
  'Chemistry utilities',
  'Opentrons',
  'Maintenance',
];

export function Workbench() {
  const [tab, setTab] = useState(0);
  const [visited, setVisited] = useState([0]);
  const recipeRequest = useWorkspaceStore((state) => state.recipeRequest);
  useEffect(() => {
    if (recipeRequest) setTab(0);
  }, [recipeRequest]);
  return (
    <section aria-label="Workbench">
      <Tabs
        value={tab}
        onChange={(_, value) => {
          setTab(value);
          setVisited((items) =>
            items.includes(value) ? items : [...items, value],
          );
        }}
        variant="scrollable"
        scrollButtons="auto"
        aria-label="Workbench tools"
        sx={{ borderBottom: 1, borderColor: 'divider', flexShrink: 0 }}
      >
        {labels.map((label, index) => (
          <Tab
            key={label}
            label={label}
            id={`workbench-tab-${index}`}
            aria-controls={`workbench-panel-${index}`}
          />
        ))}
      </Tabs>
      <Box
        sx={{
          p: { xs: 2, md: 4 },
          width: '100%',
          maxWidth: 1400,
          mx: 'auto',
          boxSizing: 'border-box',
          minHeight: 0,
          flex: 1,
          overflowY: 'auto',
        }}
      >
        {panels.map((Panel, index) => (
          <div
            key={index}
            role="tabpanel"
            id={`workbench-panel-${index}`}
            aria-labelledby={`workbench-tab-${index}`}
            hidden={tab !== index}
          >
            {visited.includes(index) && <Panel />}
          </div>
        ))}
      </Box>
    </section>
  );
}

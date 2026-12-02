import React, { useState } from 'react';
import { Box, Tab, Tabs } from '@mui/material';
import { styled } from '@mui/material/styles';
import { useBatchContext } from '../../hooks/useBatchContext';
import { SuspenseWithBoundary } from '../../../common/components/SuspenseWithBoundary';
import { ContentBox } from '../../../common/components/ContentBox';
import { BatchSummary } from './components/BatchSummary';
import { setBatchViewRef } from '../../../common/stores/batchViewsRefsStore';
import { BatchTable } from '../BatchTable';
import { BatchProtocols } from '../../../Workbench/ProtocolsPanel';

const StyledContentBox = styled(ContentBox)(({ theme }) => ({
  scrollMarginTop: theme.spacing(2),
  '& > :first-of-type': {
    position: 'sticky',
    top: 'var(--car-header-height, 112px)',
    zIndex: theme.zIndex.appBar,
  },
}));

const BatchViewContent = () => {
  const batch = useBatchContext();
  const [tab, setTab] = useState(0);
  const [visited, setVisited] = useState([0]);

  return (
    <StyledContentBox
      ref={(element) => setBatchViewRef(batch.id, element)}
      title={batch.batchtag}
      endAdornment={
        <SuspenseWithBoundary
          SuspenseProps={{ fallback: null }}
          ErrorBoundaryProps={{ fallbackRender: () => null }}
        >
          <BatchSummary />
        </SuspenseWithBoundary>
      }
    >
      <Tabs
        value={tab}
        onChange={(_, next) => {
          setTab(next);
          setVisited((items) =>
            items.includes(next) ? items : [...items, next],
          );
        }}
        aria-label={`Tabs for batch ${batch.batchtag}`}
        variant="scrollable"
        scrollButtons="auto"
      >
        {['Reactions', 'Protocol files'].map((label, index) => (
          <Tab
            key={label}
            label={label}
            id={`batch-${batch.id}-tab-${index}`}
            aria-controls={`batch-${batch.id}-panel-${index}`}
          />
        ))}
      </Tabs>
      {[
        <BatchTable key="reactions" />,
        <BatchProtocols key="protocols" batch={batch} />,
      ].map((panel, index) => (
        <Box
          key={index}
          hidden={tab !== index}
          role="tabpanel"
          id={`batch-${batch.id}-panel-${index}`}
          aria-labelledby={`batch-${batch.id}-tab-${index}`}
          sx={{ p: index === 0 ? 0 : 2 }}
        >
          {visited.includes(index) && (
            <SuspenseWithBoundary>{panel}</SuspenseWithBoundary>
          )}
        </Box>
      ))}
    </StyledContentBox>
  );
};

export const BatchView = () => {
  return (
    <SuspenseWithBoundary>
      <BatchViewContent />
    </SuspenseWithBoundary>
  );
};

BatchView.displayName = 'BatchView';

import React, { lazy, useLayoutEffect, useRef, useState } from 'react';
import { ProjectView } from '../../../Project';
import { Header } from '../Header';
import { styled } from '@mui/material/styles';
import { BatchNavigation } from '../BatchNavigation';
import { ContentBox } from '../../../common/components/ContentBox';
import { useClearStoresOnProjectChange } from './hooks/useClearStoresOnProjectChange';
import { useCurrentProjectStore } from '../../../common/stores/currentProjectStore';
import { SuspenseWithBoundary } from '../../../common/components/SuspenseWithBoundary';
import { useLayoutStore } from '../../../common/stores/layoutStore';
import { Landing } from '../Landing';
import { SmilesValidationErrorsDialog } from '../SmilesValidationErrorsDialog';
import { ProjectsToolbar } from '../Header/ProjectsToolbar';
import { useWorkspaceStore } from '../../../common/stores/workspaceStore';

const Workbench = lazy(() =>
  import('../../../Workbench/Workbench').then((module) => ({
    default: module.Workbench,
  })),
);

const StyledRoot = styled('div')(() => ({
  display: 'flex',
  flexDirection: 'column',
  minHeight: '100vh',
}));

const StyledHeader = styled('div')(({ theme }) => ({
  position: 'sticky',
  top: 0,
  zIndex: theme.zIndex.appBar,
  backgroundColor: theme.palette.background.default,
  boxShadow: theme.shadows[2],
}));

const ContentContainer = styled('div')(({ theme }) => ({
  display: 'flex',
  gap: theme.spacing(2),
  padding: theme.spacing(2),
  minHeight: 0, // Allow content to scroll
  flex: 1,
}));

const Navigation = styled('aside')(() => ({
  flex: '1 0 300px',
}));

const NavigationBox = styled('div')(() => ({
  position: 'sticky',
  top: 'calc(var(--car-header-height, 112px) + 16px)',
}));

const ProjectContainer = styled('main')(({ theme }) => ({
  flex: '1 1 100%',
  display: 'flex',
  flexDirection: 'column',
  gap: theme.spacing(2),
}));

export const Layout = () => {
  const navigationDisplayed = useLayoutStore.useNavigation();
  const projectViewDisplayed = useLayoutStore.useProjectView();
  const currentProject = useCurrentProjectStore.useCurrentProject();
  const area = useWorkspaceStore((state) => state.area);
  const workbenchVisited = useWorkspaceStore((state) => state.workbenchVisited);
  const headerRef = useRef(null);
  const [headerHeight, setHeaderHeight] = useState(112);
  useLayoutEffect(() => {
    const update = () =>
      setHeaderHeight(headerRef.current?.getBoundingClientRect().height || 112);
    const observer = new ResizeObserver(update);
    if (headerRef.current) observer.observe(headerRef.current);
    update();
    return () => observer.disconnect();
  }, []);

  useClearStoresOnProjectChange();

  return (
    <StyledRoot style={{ '--car-header-height': `${headerHeight}px` }}>
      <StyledHeader ref={headerRef}>
        <Header />
        {area === 'projects' && <ProjectsToolbar />}
      </StyledHeader>
      <ContentContainer
        style={{ display: area === 'projects' ? 'flex' : 'none' }}
      >
        {currentProject ? (
          <>
            {navigationDisplayed && (
              <Navigation>
                <NavigationBox>
                  <ContentBox title={currentProject.name}>
                    <BatchNavigation />
                  </ContentBox>
                </NavigationBox>
              </Navigation>
            )}
            {projectViewDisplayed && (
              <ProjectContainer>
                <SuspenseWithBoundary>
                  <ProjectView />
                </SuspenseWithBoundary>
              </ProjectContainer>
            )}
          </>
        ) : (
          <Landing />
        )}
      </ContentContainer>
      {workbenchVisited && (
        <div hidden={area !== 'workbench'}>
          <SuspenseWithBoundary>
            <Workbench />
          </SuspenseWithBoundary>
        </div>
      )}
      <SmilesValidationErrorsDialog />
    </StyledRoot>
  );
};

Layout.displayName = 'Layout';

import create from 'zustand';

export const useWorkspaceStore = create(() => ({
  area: 'projects',
  workbenchVisited: false,
  recipeRequest: null,
}));

export const showProjects = () =>
  useWorkspaceStore.setState({ area: 'projects' });
export const showWorkbench = () =>
  useWorkspaceStore.setState({ area: 'workbench', workbenchVisited: true });
export const editRecipeInWorkbench = (recipeId) =>
  useWorkspaceStore.setState({
    area: 'workbench',
    workbenchVisited: true,
    recipeRequest: { id: recipeId, token: Date.now() },
  });

/**
 * sessionModel.ts — show in the editor the model held by this tab's server session.
 *
 * The server session holds the reference state of the model (files, lookup tables, last
 * result, diagrams, dashboards). After an operation that replaces it (opening a library
 * model or the file given on the command line, Back, ZIP upload) and on the reload of a
 * tab that has its own session, the editor state is read back from it by this one function.
 */

import { api } from '../api/client';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import { emptyDiagramsDocument, normalizeDiagramsDocument } from './diagrams';
import { broadcastSessionMessage, WINDOW_ID } from './sessionChannel';

/**
 * Load the session's model into the store: its files, name and library ID, its lookup tables,
 * its diagram definitions, its dashboards, and (when solved) its result and integral trajectory.
 */
export async function showSessionModel(): Promise<void> {
  const [ees, init, sol, conf, tables, diagrams, dashResp, plotsResp] = await Promise.all([
    api.getEescode(),
    api.getInitials(),
    api.getSol(),
    api.getConf(),
    api.getTables(),
    api.getDiagramDefinitions().catch(() => emptyDiagramsDocument()),
    api.getDashboards().catch(() => ({ sessionId: '', dashboards: [] })),
    api.getSavedPlots().catch(() => ({ format: 'coolsolve-plots' as const, version: 1 as const, plots: [] })),
  ]);
  const store = useModelStore.getState();
  store.loadFile(ees.filePath, ees.content, init.content, sol.content, conf.content, ees.modelName, ees.libraryId, ees.changedSinceSolve);
  store.setLookupTables(tables.tables);
  const normDiagrams = normalizeDiagramsDocument(diagrams);
  store.setDiagrams(normDiagrams);
  store.setSavedPlots(Array.isArray(plotsResp.plots) ? plotsResp.plots : []);
  if (dashResp.sessionId) store.setSessionId(dashResp.sessionId);
  store.setDashboards(dashResp.dashboards);

  // If the previously selected bottom tab no longer exists in the loaded model, switch to Console
  const ui = useUIStore.getState();
  if (ui.bottomTab.startsWith('dashboard:')) {
    const activeDash = ui.bottomTab.slice('dashboard:'.length);
    if (!dashResp.dashboards.some((d) => d.name === activeDash)) {
      ui.setBottomTab('console');
    }
  } else if (ui.bottomTab.startsWith('diagram:')) {
    const activeDiag = ui.bottomTab.slice('diagram:'.length);
    if (!normDiagrams.diagrams.some((d) => d.name === activeDiag)) {
      ui.setBottomTab('console');
    }
  } else if (ui.bottomTab.startsWith('plot:')) {
    const activePlot = ui.bottomTab.slice('plot:'.length);
    if (!plotsResp.plots?.some((p) => p.id === activePlot)) {
      ui.setBottomTab('console');
    }
  }

  const [result, integral, integralCSV] = await Promise.all([
    api.getSolveResult().catch(() => null),  // 404 when the model was not solved
    api.getIntegralResult().catch(() => null),
    api.getIntegralCSV().catch(() => null),
  ]);
  if (result) store.setSolveResult(result);
  store.setIntegralTable(integral?.integralTable ?? null);
  store.setIntegralCSV(integralCSV ?? '');
  // Popped-out dashboards still show the previous model
  broadcastSessionMessage(useModelStore.getState().sessionId, { type: 'model-changed', from: WINDOW_ID });
}

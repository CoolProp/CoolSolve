/**
 * sessionActions.ts — Shared session actions (Solve, Try Harder, Stop, Update guesses)
 * used by the Toolbar, keyboard shortcuts (F2), in-tab dashboards, and editor-window
 * handlers for popped-out dashboard windows (docs/plans/dashboards.md §9.4, D22).
 */

import { api } from '../api/client';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import type { SSEEvent, SolveResponse } from '../api/types';
import { toErrMsg } from './errors';
import { applyUndoableEditorEdit } from '../components/editorUtils';
import {
  broadcastSessionMessage,
  WINDOW_ID,
  type HostStatusPayload,
} from './sessionChannel';

let activeSolveES: EventSource | null = null;

/** Close any open solve SSE stream (called on window cleanup if needed). */
export function closeActiveSolveStream(): void {
  if (activeSolveES) {
    activeSolveES.close();
    activeSolveES = null;
  }
}

/** Compute the current dashboard host status snapshot from `modelStore`. */
export function buildHostStatus(editor: 'open' | 'closed' = 'open', messageOverride?: string): HostStatusPayload {
  const s = useModelStore.getState();
  const hasCode = s.eescode.trim().length > 0;
  let state: HostStatusPayload['state'] = 'unsolved';
  let message = messageOverride ?? '';
  if (s.solving) {
    state = 'solving';
    if (!message) message = s.deepSearchRunning ? 'Deep search in progress...' : 'Solving...';
  } else if (s.lastResult) {
    state = s.lastResult.success ? 'solved' : 'failed';
    if (!message) {
      message = s.lastResult.success
        ? `Solved in ${s.lastResult.timing.total_ms.toFixed(0)} ms`
        : (s.lastResult.errorMessage || s.lastResult.status);
    }
  } else if (s.sol.trim().length > 0) {
    state = 'solved';
    if (!message) message = 'Loaded from .sol';
  }
  return {
    state,
    message,
    canTryHarder: s.tryHarderAvailable,
    actions: {
      solve: !s.solving && (editor === 'closed' || hasCode),
      'update-guesses': !s.solving && (s.lastResult?.success === true || s.sol.trim().length > 0),
      stop: s.solving,
      'reset-inputs': !s.solving,
    },
    editor,
  };
}

function pushStatusBroadcast(messageOverride?: string): void {
  const sid = useModelStore.getState().sessionId;
  if (!sid) return;
  broadcastSessionMessage(sid, {
    type: 'status',
    from: WINDOW_ID,
    status: buildHostStatus('open', messageOverride),
  });
}

/**
 * Run a solve from the editor window (uploads editor's current eescode & initials,
 * starts async solve, streams SSE progress to Console and BroadcastChannel).
 */
export async function runSolve(
  debug = false,
  deepSearch = false,
  requestedBy?: string,
): Promise<void> {
  const store = useModelStore.getState();
  const { eescode, initials, solving } = store;
  if (solving || !eescode.trim()) return;

  store.setSolving(true);
  store.setDeepSearchRunning(deepSearch);
  store.setTryHarderAvailable(false);
  store.clearConsole();
  if (!requestedBy) {
    useUIStore.getState().setBottomPanelOpen(true);
  }
  if (requestedBy) {
    store.addConsoleLine(
      deepSearch
        ? `>>> Try Harder requested by dashboard ${requestedBy}`
        : `>>> Solve requested by dashboard ${requestedBy}`,
    );
  } else {
    store.addConsoleLine(
      deepSearch ? '>>> Starting deep search (try harder)...' : '>>> Starting solve...',
    );
  }
  pushStatusBroadcast(deepSearch ? 'Deep search in progress...' : 'Solving...');

  try {
    await api.putEescode(eescode);
    if (initials) await api.putInitials(initials);

    await api.solve({ debug, deepSearch });

    closeActiveSolveStream();
    await new Promise<void>((resolve) => {
      const es = api.subscribeSolveProgress((event: SSEEvent) => {
        const st = useModelStore.getState();
        switch (event.type) {
          case 'start':
            st.addConsoleLine(`>>> ${event.message}`);
            pushStatusBroadcast(event.message);
            break;
          case 'progress':
            st.addConsoleLine(`    ${event.message}`);
            pushStatusBroadcast(event.message);
            break;
          case 'block':
            if (event.event === 'start' || event.event === 'done' || event.event === 'fail') {
              st.addConsoleLine(`    ${event.message}`);
              pushStatusBroadcast(event.message);
            }
            break;
          case 'done': {
            st.addConsoleLine('>>> Solve SUCCESS');
            const result = event.result as SolveResponse;
            if (result) {
              st.setSolveResult(result);
              st.addConsoleLine(`    Equations: ${result.equationCount}, Variables: ${result.variableCount}`);
              st.addConsoleLine(`    Blocks: ${result.totalBlocks}, Largest: ${result.largestBlock}`);
              st.addConsoleLine(`    Total iterations: ${result.totalIterations}`);
              st.addConsoleLine(`    Time: ${result.timing.total_ms.toFixed(0)} ms (solve: ${result.timing.solve_ms.toFixed(0)} ms)`);
              st.addConsoleLine(`    Variables solved: ${Object.keys(result.variables).length}`);
              if (result.diagnostics && result.diagnostics.length > 0) {
                st.addConsoleLine(`--- Diagnostics (${result.diagnostics.length}) ---`);
                for (const d of result.diagnostics) {
                  const loc = d.line ? ` (line ${d.line})` : '';
                  st.addConsoleLine(`    [${d.severity}]${loc}: ${d.message}`);
                }
              }
              api.getSol().then((s) => useModelStore.getState().setSol(s.content)).catch(() => {});
              api.getTables().then((r) => useModelStore.getState().setLookupTables(r.tables)).catch(() => {});
              if (result.integralTable) {
                st.setIntegralTable(result.integralTable);
                st.setIntegralCSV('');
                if (!requestedBy) useUIStore.getState().setBottomPanelOpen(true);
              } else {
                st.setIntegralTable(null);
                api.getIntegralCSV().then((csv) => useModelStore.getState().setIntegralCSV(csv ?? '')).catch(() => {});
              }
            }
            st.setSolving(false);
            st.setDeepSearchRunning(false);
            pushStatusBroadcast();
            if (st.sessionId) broadcastSessionMessage(st.sessionId, { type: 'solved', from: WINDOW_ID });
            es.close();
            if (activeSolveES === es) activeSolveES = null;
            resolve();
            break;
          }
          case 'error': {
            const result = event.result as SolveResponse | undefined;
            if (result) {
              st.setSolveResult(result);
              if (result.isSquare === false) {
                st.addConsoleLine(`>>> Solve FAILED: System is not square (${result.equationCount} equations, ${result.variableCount} variables)`);
              } else if (result.status === 'ParseFailed') {
                st.addConsoleLine('>>> Solve FAILED: Parse error');
              } else {
                st.addConsoleLine(`>>> Solve FAILED: ${result.errorMessage || result.status}`);
              }
              if (result.detailedError) st.addConsoleLine(`    ${result.detailedError}`);
              if (result.status !== 'ParseFailed' && result.status !== 'InvalidInput') {
                for (const block of result.blockResults) {
                  if (!block.success) {
                    st.addConsoleLine(
                      `    Block ${block.id}: ${block.status} (res=${block.maxResidual.toExponential(2)}) ${block.errorMessage}`,
                    );
                  }
                }
              }
              if (result.diagnostics && result.diagnostics.length > 0) {
                st.addConsoleLine(`--- Diagnostics (${result.diagnostics.length}) ---`);
                for (const d of result.diagnostics) {
                  const loc = d.line ? ` (line ${d.line})` : '';
                  st.addConsoleLine(`    [${d.severity}]${loc}: ${d.message}`);
                }
              }
              const rescueable =
                result.status !== 'ParseFailed' &&
                result.status !== 'InvalidInput' &&
                result.isSquare !== false &&
                !deepSearch;
              if (rescueable) st.setTryHarderAvailable(true);
            } else {
              st.addConsoleLine(`>>> ERROR: ${event.message}`);
            }
            st.setSolving(false);
            st.setDeepSearchRunning(false);
            pushStatusBroadcast();
            if (st.sessionId) broadcastSessionMessage(st.sessionId, { type: 'solved', from: WINDOW_ID });
            es.close();
            if (activeSolveES === es) activeSolveES = null;
            resolve();
            break;
          }
        }
      });
      activeSolveES = es;
    });
  } catch (err: unknown) {
    const st = useModelStore.getState();
    st.addConsoleLine(`>>> ERROR: ${toErrMsg(err)}`);
    st.setSolving(false);
    st.setDeepSearchRunning(false);
    pushStatusBroadcast(toErrMsg(err));
  }
}

/** Cancel the currently running solve. */
export async function stopSolve(requestedBy?: string): Promise<void> {
  const st = useModelStore.getState();
  try {
    await api.cancelSolve();
    st.addConsoleLine(
      requestedBy ? `>>> Cancel requested by dashboard ${requestedBy}...` : '>>> Cancel requested...',
    );
  } catch (err: unknown) {
    st.addConsoleLine(`>>> ${toErrMsg(err)}`);
  }
}

/** Update `.initials` from the last solution and refresh the editor store. */
export async function updateGuesses(requestedBy?: string): Promise<void> {
  const st = useModelStore.getState();
  try {
    await api.updateGuesses();
    const init = await api.getInitials();
    st.setInitials(init.content);
    st.addConsoleLine(
      requestedBy
        ? `>>> Guesses updated from last solution (requested by dashboard ${requestedBy})`
        : '>>> Guesses updated from last solution',
    );
  } catch (err: unknown) {
    st.addConsoleLine(`>>> ERROR: ${toErrMsg(err)}`);
  }
}

/**
 * Rewrite one or more directly defined inputs in the editor as a single undoable
 * edit (`Ctrl+Z` reverts all inputs of a slider move or preset button at once).
 */
export async function applyEditorInputChanges(
  values: Record<string, number | string>,
  dashboardName: string,
): Promise<boolean> {
  const st = useModelStore.getState();
  if (!st.eescode.trim() || Object.keys(values).length === 0) return false;
  try {
    const res = await api.rewriteInputs(values, st.eescode, true);
    const lines = res.changed.map((c) => c.line);
    const appliedInMonaco = applyUndoableEditorEdit(res.eescode, lines);
    if (!appliedInMonaco) {
      st.setEescode(res.eescode);
    } else if (useModelStore.getState().eescode !== res.eescode) {
      // Ensure store reflects the rewritten code immediately before any chained `solve`
      useModelStore.getState().setEescode(res.eescode);
    }
    if (res.changed.length > 0) {
      const summary = res.changed.map((c) => `${c.name} = ${c.new}`).join(', ');
      useModelStore.getState().addConsoleLine(
        `>>> Inputs updated by dashboard ${dashboardName}: ${summary}`,
      );
      if (st.sessionId) {
        broadcastSessionMessage(st.sessionId, { type: 'code-changed', from: WINDOW_ID });
      }
    }
    return true;
  } catch (err: unknown) {
    useModelStore.getState().addConsoleLine(
      `>>> ERROR updating input from dashboard ${dashboardName}: ${toErrMsg(err)}`,
    );
    return false;
  }
}

/**
 * Execute a dashboard action (`solve`, `stop`, `update-guesses`, `reset-inputs`)
 * in the editor window.
 */
export async function executeEditorDashboardAction(
  action: string,
  dashboardName: string,
  onResetInputs?: () => Promise<void>,
): Promise<void> {
  const st = useModelStore.getState();
  switch (action) {
    case 'solve':
      await runSolve(false, st.tryHarderAvailable, dashboardName);
      break;
    case 'stop':
      await stopSolve(dashboardName);
      break;
    case 'update-guesses':
      await updateGuesses(dashboardName);
      break;
    case 'reset-inputs':
      if (onResetInputs) await onResetInputs();
      break;
  }
}

// ============================================================================
// Pop-up fallback actions when no editor window owns the session (§9.4)
// ============================================================================

export interface FallbackActionCallbacks {
  onStatus: (status: HostStatusPayload) => void;
  onSolved: () => void;
}

/** Solve the session's last server-stored code directly from a pop-up whose editor window is closed. */
export async function runFallbackSolve(
  deepSearch: boolean,
  cb: FallbackActionCallbacks,
): Promise<void> {
  const mkStatus = (
    state: HostStatusPayload['state'],
    message: string,
    solving: boolean,
    canTryHarder: boolean,
  ): HostStatusPayload => ({
    state,
    message,
    canTryHarder,
    actions: {
      solve: !solving,
      'update-guesses': !solving && state === 'solved',
      stop: solving,
      'reset-inputs': !solving,
    },
    editor: 'closed',
  });

  cb.onStatus(mkStatus('solving', 'editor closed: solving the code of the last solve...', true, false));
  try {
    await api.solve({ debug: false, deepSearch });
    await new Promise<void>((resolve) => {
      const es = api.subscribeSolveProgress((event: SSEEvent) => {
        if (event.type === 'progress' || event.type === 'block' || event.type === 'start') {
          cb.onStatus(mkStatus('solving', `editor closed: ${event.message}`, true, false));
        } else if (event.type === 'done') {
          const result = event.result as SolveResponse | undefined;
          const ms = result ? `${result.timing.total_ms.toFixed(0)} ms` : '';
          cb.onStatus(mkStatus('solved', `editor closed: solved${ms ? ` in ${ms}` : ''}`, false, false));
          cb.onSolved();
          es.close();
          resolve();
        } else if (event.type === 'error') {
          const result = event.result as SolveResponse | undefined;
          const rescueable = Boolean(
            result && result.status !== 'ParseFailed' && result.status !== 'InvalidInput' && result.isSquare !== false && !deepSearch,
          );
          cb.onStatus(
            mkStatus('failed', `editor closed: ${result?.errorMessage || event.message || 'solve failed'}`, false, rescueable),
          );
          cb.onSolved();
          es.close();
          resolve();
        }
      });
    });
  } catch (err: unknown) {
    cb.onStatus(mkStatus('failed', `editor closed: ${toErrMsg(err)}`, false, false));
  }
}

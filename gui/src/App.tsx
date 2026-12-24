import { useEffect, useRef, useState } from 'react';
import { LayoutDashboard, ExternalLink, LineChart } from 'lucide-react';
import Toolbar from './components/Toolbar';
import CodeEditor from './components/CodeEditor';
import VariableTable from './components/VariableTable';
import ArrayTable from './components/ArrayTable';
import ConfigEditor from './components/ConfigEditor';
import DebugViewer from './components/DebugViewer';
import DiagramTab from './components/diagram/DiagramTab';
import ParametricStudy from './components/ParametricStudy';
import Console from './components/Console';
import LookupTableEditor from './components/LookupTableEditor';
import IntegralTable from './components/IntegralTable';
import DashboardTab from './components/DashboardTab';
import DashboardWindow from './components/DashboardWindow';
import SavedPlotTab from './components/SavedPlotTab';
import UsageStats from './components/UsageStats';
import SplitPane from './components/SplitPane';
import { useModelStore } from './stores/modelStore';
import { useUIStore } from './stores/uiStore';
import { api } from './api/client';
import { enableTabSession, getTabSessionId } from './api/session';
import { openLibraryModel } from './utils/library';
import { showSessionModel } from './utils/sessionModel';
import { openIncludeInThisWindow } from './utils/includes';
import { applyEditorInputChanges, buildHostStatus, executeEditorDashboardAction } from './utils/sessionActions';
import {
  broadcastSessionMessage,
  getSessionChannel,
  openDashboardPopup,
  WINDOW_ID,
  type SessionChannelMessage,
} from './utils/sessionChannel';
import './App.css';

// Hidden utility page (solve usage statistics) — reachable at /stats only,
// deliberately not linked from anywhere in the UI.
const STATS_PATH = '/stats';

// An open tab tells the server that its session is in use at this interval: the server drops
// sessions idle for 24 h, which would otherwise lose the model of a tab left open overnight.
const KEEPALIVE_INTERVAL_MS = 15 * 60 * 1000;

function resolvePopupDashboardName(): string | null {
  const params = new URLSearchParams(window.location.search);
  const direct = params.get('dashboard');
  if (direct) return direct;
  // Opening the editor explicitly (`/?reconnect`, `/?library=...`, `/?include=...`) clears popup mode
  if (params.has('reconnect') || params.has('library') || params.has('include')) {
    try { sessionStorage.removeItem('coolsolve_popup_dashboard'); } catch { /* ignore */ }
    return null;
  }
  try {
    return sessionStorage.getItem('coolsolve_popup_dashboard');
  } catch {
    return null;
  }
}

export default function App() {
  if (window.location.pathname === STATS_PATH) {
    return <UsageStats />;
  }
  const popupDashboard = resolvePopupDashboardName();
  if (popupDashboard) {
    return <DashboardWindow name={popupDashboard} />;
  }
  return <MainApp />;
}

function MainApp() {
  const theme = useUIStore((s) => s.theme);
  const rightTab = useUIStore((s) => s.rightTab);
  const setRightTab = useUIStore((s) => s.setRightTab);
  const bottomPanelOpen = useUIStore((s) => s.bottomPanelOpen);
  const toggleBottomPanel = useUIStore((s) => s.toggleBottomPanel);
  const bottomPanelMaximized = useUIStore((s) => s.bottomPanelMaximized);
  const toggleBottomPanelMaximized = useUIStore((s) => s.toggleBottomPanelMaximized);
  const bottomTab = useUIStore((s) => s.bottomTab);
  const setBottomTab = useUIStore((s) => s.setBottomTab);
  const poppedOutDashboards = useUIStore((s) => s.poppedOutDashboards);
  const setDashboardPoppedOut = useUIStore((s) => s.setDashboardPoppedOut);

  const sessionId = useModelStore((s) => s.sessionId);
  const dashboards = useModelStore((s) => s.dashboards);
  const diagrams = useModelStore((s) => s.diagrams);
  const savedPlots = useModelStore((s) => s.savedPlots);
  const equationCount = useModelStore((s) => s.equationCount);
  const variableCount = useModelStore((s) => s.variableCount);
  const isSquare = useModelStore((s) => s.isSquare);
  const parseErrors = useModelStore((s) => s.parseErrors);
  const lastResult = useModelStore((s) => s.lastResult);
  const solving = useModelStore((s) => s.solving);

  const [ready, setReady] = useState(false);
  const isOwnerRef = useRef(true);
  const channelQueueRef = useRef<Promise<void>>(Promise.resolve());

  // Initialize: warmup CoolProp, then open what was asked for: a library model
  // (`/?library=CSL-0012`), an included file (`/?include=<name>`), a reconnected session
  // (`/?reconnect` from a dashboard pop-up), or the file passed on the command line.
  useEffect(() => {
    const params = new URLSearchParams(window.location.search);
    const libraryParam = params.get('library');
    const includeParam = params.get('include');
    const reconnect = params.has('reconnect');
    // A library link opens in its own instance, so it never replaces the model of another tab
    if (libraryParam) enableTabSession();

    api.warmup()
      .catch(() => {})
      .finally(async () => {
        try {
          if (libraryParam) {
            await openLibraryModel(libraryParam, params.get('file') ?? undefined, false);
            window.history.replaceState(null, '', window.location.pathname);
          } else if (includeParam) {
            await openIncludeInThisWindow(includeParam);
            window.history.replaceState(null, '', window.location.pathname);
          } else if (reconnect) {
            await showSessionModel();
            window.history.replaceState(null, '', window.location.pathname);
          } else if (getTabSessionId()) {
            await showSessionModel();
          } else {
            const initial = await api.getInitialFile();
            if (initial?.path) {
              await api.openFile(initial.path);
              await showSessionModel();
            } else {
              // The session ID is needed right away. Its dashboards are not: the editor starts
              // empty, and they would show a model it does not hold
              const dashResp = await api.getDashboards().catch(() => null);
              if (dashResp?.sessionId) useModelStore.getState().setSessionId(dashResp.sessionId);
            }
          }
        } catch {
          // Not critical — user can open files manually
        }
        setReady(true);
      });
  }, []);

  useEffect(() => {
    const timer = window.setInterval(() => { api.keepAlive().catch(() => {}); }, KEEPALIVE_INTERVAL_MS);
    return () => window.clearInterval(timer);
  }, []);

  // Editor-window BroadcastChannel coordinator (§9.4): claim ownership, answer `who-owns`,
  // handle actions forwarded by popped-out dashboard windows, and announce `owner-gone`.
  useEffect(() => {
    if (!sessionId) return;
    const ch = getSessionChannel(sessionId);
    if (!ch) return;

    let takenOver = false;
    const claimOwnership = (takeover: boolean) => {
      isOwnerRef.current = true;
      takenOver = takeover;
      broadcastSessionMessage(sessionId, { type: 'owner', from: WINDOW_ID, takeover });
      broadcastSessionMessage(sessionId, { type: 'status', from: WINDOW_ID, status: buildHostStatus('open') });
    };

    const onMessage = (ev: MessageEvent<SessionChannelMessage>) => {
      const m = ev.data;
      if (!m || m.from === WINDOW_ID) return;
      switch (m.type) {
        case 'owner':
          // Another editor window focused later claimed ownership. Windows that take over together do not
          // all yield: the lowest ID keeps it, or the window focused meanwhile
          if (m.takeover && isOwnerRef.current && (!takenOver || WINDOW_ID < m.from)) claimOwnership(takenOver);
          else isOwnerRef.current = false;
          break;
        case 'owner-gone':
          // Previous owner closed/reloaded: another editor window takes over
          claimOwnership(true);
          break;
        case 'who-owns':
          if (isOwnerRef.current) {
            broadcastSessionMessage(sessionId, { type: 'owner', from: WINDOW_ID });
            broadcastSessionMessage(sessionId, { type: 'status', from: WINDOW_ID, status: buildHostStatus('open') });
          }
          break;
        case 'action':
          if (!isOwnerRef.current) break;
          broadcastSessionMessage(sessionId, { type: 'ack', id: m.id, from: WINDOW_ID });
          // Queued behind the running solve, a stop would arrive after its end
          if (m.action === 'stop') {
            void executeEditorDashboardAction(m.action, m.dashboard);
            break;
          }
          channelQueueRef.current = channelQueueRef.current
            .then(() => executeEditorDashboardAction(m.action, m.dashboard))
            .catch(() => {});
          break;
        case 'set-input':
          if (!isOwnerRef.current) break;
          broadcastSessionMessage(sessionId, { type: 'ack', id: m.id, from: WINDOW_ID });
          channelQueueRef.current = channelQueueRef.current
            .then(() => applyEditorInputChanges(m.values, m.dashboard).then(() => {}))
            .catch(() => {});
          break;
        case 'solved':
          // Another window solved or ran a parametric study on this session
          useModelStore.getState().bumpSolveRevision();
          break;
        case 'popup-opened':
          setDashboardPoppedOut(m.dashboard, true);
          break;
        case 'popup-closed':
          setDashboardPoppedOut(m.dashboard, false);
          break;
        case 'show-in-main':
          setDashboardPoppedOut(m.dashboard, false);
          setBottomTab(`dashboard:${m.dashboard}`);
          window.focus();
          break;
      }
    };

    const onPageHide = () => {
      if (isOwnerRef.current) {
        // Not the owner any more: this page still receives the claims of the others
        isOwnerRef.current = false;
        broadcastSessionMessage(sessionId, { type: 'owner-gone', from: WINDOW_ID });
      }
    };

    const claimAsLatest = () => claimOwnership(false);
    ch.addEventListener('message', onMessage);
    window.addEventListener('focus', claimAsLatest);
    window.addEventListener('pageshow', claimAsLatest);  // shown again by the Back button of the browser
    window.addEventListener('pagehide', onPageHide);
    claimAsLatest();

    return () => {
      ch.removeEventListener('message', onMessage);
      window.removeEventListener('focus', claimAsLatest);
      window.removeEventListener('pageshow', claimAsLatest);
      window.removeEventListener('pagehide', onPageHide);
    };
  }, [sessionId, setDashboardPoppedOut, setBottomTab]);

  // Apply theme
  useEffect(() => {
    document.documentElement.setAttribute('data-theme', theme);
  }, [theme]);

  if (!ready) {
    return (
      <div className="loading-splash" data-theme={theme}>
        <h1>CoolSolve</h1>
        <div className="spinner" style={{ width: 32, height: 32 }} />
        <p>Initializing thermodynamic engine...</p>
      </div>
    );
  }

  const activeDashboardName = bottomTab.startsWith('dashboard:') ? bottomTab.slice('dashboard:'.length) : '';
  const activeSavedDiagramName = bottomTab.startsWith('diagram:') ? bottomTab.slice('diagram:'.length) : '';
  const activeSavedPlotId = bottomTab.startsWith('plot:') ? bottomTab.slice('plot:'.length) : '';

  const bottomPanelElement = (
    <div className={`bottom-panel${bottomPanelMaximized ? ' maximized' : ''}`}>
      <div
        className="tab-bar bottom-panel-header"
        onDoubleClick={(e) => {
          if ((e.target as HTMLElement).closest('button')) return;
          toggleBottomPanelMaximized();
        }}
        title="Double-click empty bar area to maximise / restore"
      >
        <button
          className={`tab-btn ${bottomTab === 'console' ? 'active' : ''}`}
          onClick={() => { if (bottomTab === 'console' && bottomPanelOpen) toggleBottomPanel(); else setBottomTab('console'); }}
        >
          Console
        </button>
        <button
          className={`tab-btn ${bottomTab === 'sensitivity' ? 'active' : ''}`}
          onClick={() => { if (bottomTab === 'sensitivity' && bottomPanelOpen) toggleBottomPanel(); else setBottomTab('sensitivity'); }}
        >
          Parametric
        </button>
        <button
          className={`tab-btn ${bottomTab === 'lookuptables' ? 'active' : ''}`}
          onClick={() => { if (bottomTab === 'lookuptables' && bottomPanelOpen) toggleBottomPanel(); else setBottomTab('lookuptables'); }}
        >
          Lookup Tables
        </button>
        <button
          className={`tab-btn ${bottomTab === 'integral' ? 'active' : ''}`}
          onClick={() => { if (bottomTab === 'integral' && bottomPanelOpen) toggleBottomPanel(); else setBottomTab('integral'); }}
        >
          Integral
        </button>
        {diagrams.diagrams.map((d, idx) => {
          const tabId = `diagram:${d.name}`;
          const isActive = bottomTab === tabId;
          return (
            <button
              key={`diag-${d.name}-${idx}`}
              className={`tab-btn saved-plot-tab-btn ${isActive ? 'active' : ''}`}
              onClick={() => { if (isActive && bottomPanelOpen) toggleBottomPanel(); else setBottomTab(tabId); }}
              title={`Saved diagram: ${d.name} (${d.fluid}, ${d.spec.diagram})`}
            >
              <LineChart size={12} />
              <span>{d.name}</span>
            </button>
          );
        })}
        {savedPlots.map((p) => {
          const tabId = `plot:${p.id}`;
          const isActive = bottomTab === tabId;
          return (
            <button
              key={`plot-${p.id}`}
              className={`tab-btn saved-plot-tab-btn ${isActive ? 'active' : ''}`}
              onClick={() => { if (isActive && bottomPanelOpen) toggleBottomPanel(); else setBottomTab(tabId); }}
              title={`Saved ${p.kind} plot: ${p.title || p.id}`}
            >
              <LineChart size={12} />
              <span>{p.id}</span>
            </button>
          );
        })}
        {dashboards.map((d) => {
          const tabId = `dashboard:${d.name}`;
          const isActive = bottomTab === tabId;
          return (
            <button
              key={d.name}
              className={`tab-btn dashboard-tab-btn ${isActive ? 'active' : ''}`}
              onClick={() => {
                if (isActive && bottomPanelOpen && d.open !== 'window') {
                  toggleBottomPanel();
                  return;
                }
                setBottomTab(tabId);
                if (d.open === 'window' && !poppedOutDashboards[d.name]) {
                  const win = openDashboardPopup(d, sessionId);
                  if (win) setDashboardPoppedOut(d.name, true);
                }
              }}
              title={d.title || d.name}
            >
              <LayoutDashboard size={12} />
              <span>{d.title || d.name}</span>
              {(d.open === 'window' || poppedOutDashboards[d.name]) && <ExternalLink size={11} />}
            </button>
          );
        })}
      </div>
      {bottomPanelOpen && (
        <>
          {bottomTab === 'console' && <Console />}
          {bottomTab === 'sensitivity' && <ParametricStudy />}
          {bottomTab === 'lookuptables' && <LookupTableEditor />}
          {bottomTab === 'integral' && <IntegralTable />}
          {activeSavedDiagramName && <SavedPlotTab kind="diagram" refName={activeSavedDiagramName} />}
          {activeSavedPlotId && <SavedPlotTab kind="plot" refName={activeSavedPlotId} />}
          {activeDashboardName && <DashboardTab name={activeDashboardName} />}
        </>
      )}
    </div>
  );

  return (
    <div className="app">
      {/* Toolbar */}
      <Toolbar />

      {/* Main content: split vertically (top: editor+panel, bottom: console/dashboards). Maximising
          only hides the top half (CSS): remounting it would lose the editor's undo history */}
      <SplitPane
        direction="vertical"
        defaultSize={bottomPanelOpen ? 70 : 96}
        minSize={28}
        className={`main-vertical-split${bottomPanelMaximized ? ' bottom-maximized' : ''}`}
      >
        {/* Top half: editor + right panel, split horizontally */}
        <SplitPane
          direction="horizontal"
          defaultSize={60}
          minSize={300}
        >
          {/* Left: Code editor */}
          <CodeEditor />

          {/* Right: Panel with tabs */}
          <div className="right-panel">
            <div className="tab-bar">
              <button
                className={`tab-btn ${rightTab === 'variables' ? 'active' : ''}`}
                onClick={() => setRightTab('variables')}
              >
                Variables
              </button>
              <button
                className={`tab-btn ${rightTab === 'arrays' ? 'active' : ''}`}
                onClick={() => setRightTab('arrays')}
              >
                Arrays
              </button>
              <button
                className={`tab-btn ${rightTab === 'config' ? 'active' : ''}`}
                onClick={() => setRightTab('config')}
              >
                Config
              </button>
              <button
                className={`tab-btn ${rightTab === 'debug' ? 'active' : ''}`}
                onClick={() => setRightTab('debug')}
              >
                Debug
              </button>
              <button
                className={`tab-btn ${rightTab === 'diagrams' ? 'active' : ''}`}
                onClick={() => setRightTab('diagrams')}
              >
                Diagrams
              </button>
            </div>
            <div className="tab-content">
              {rightTab === 'variables' && <VariableTable />}
              {rightTab === 'arrays' && <ArrayTable />}
              {rightTab === 'config' && <ConfigEditor />}
              {rightTab === 'debug' && <DebugViewer />}
              {/* Always mounted: the chart is kept while another tab is shown (exportPlots.ts finds it here) */}
              <div className="thermo-diagram" style={{ display: rightTab === 'diagrams' ? 'contents' : 'none' }}>
                <DiagramTab />
              </div>
            </div>
          </div>
        </SplitPane>

        {bottomPanelElement}
      </SplitPane>

      {/* Status bar */}
      <div className="status-bar">
        <span>
          {equationCount > 0
            ? `${equationCount} equations, ${variableCount} variables`
            : 'No model loaded'}
        </span>
        {equationCount > 0 && (
          <span style={{ color: isSquare ? '#4ade80' : '#f87171' }}>
            {isSquare ? 'Square system' : 'Non-square system'}
          </span>
        )}
        {parseErrors.length > 0 && (
          <span
            style={{ color: '#f87171', cursor: 'help' }}
            title={parseErrors.map(e => `Line ${e.line}: ${e.message}`).join('\n')}
          >
            {parseErrors.length} error(s): Line {parseErrors[0].line}: {parseErrors[0].message}
          </span>
        )}
        {solving && <span style={{ color: '#facc15' }}>Solving...</span>}
        {lastResult && !solving && (
          <span style={{ color: lastResult.success ? '#4ade80' : '#f87171' }}>
            {lastResult.success ? 'Solved' : 'Failed'}
          </span>
        )}
      </div>
    </div>
  );
}

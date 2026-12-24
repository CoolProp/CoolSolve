/**
 * DashboardWindow.tsx — Pop-up window hosting one dashboard (`/?dashboard=<name>`,
 * docs/plans/dashboards.md §9.4).
 *
 * Adopts the opener's session, stays in sync with the editor window through
 * `BroadcastChannel('coolsolve-<sessionId>')`, forwards actions to the editor
 * owner (500 ms ack timeout), and falls back to acting directly on the server's
 * stored code if the editor window is closed (offering an "Open the editor"
 * button to reconnect).
 */

import { useCallback, useEffect, useRef, useState } from 'react';
import { Maximize2, RefreshCw, CornerDownLeft, ExternalLink } from 'lucide-react';
import { api } from '../api/client';
import { adoptTabSession } from '../api/session';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import { runFallbackSolve } from '../utils/sessionActions';
import { toErrMsg } from '../utils/errors';
import {
  broadcastSessionMessage,
  getSessionChannel,
  nextMessageId,
  takeDashboardOpener,
  WINDOW_ID,
  type HostStatusPayload,
  type SessionChannelMessage,
} from '../utils/sessionChannel';
import DashboardHost from './DashboardHost';

interface DashboardWindowProps {
  name: string;
}

const DEFAULT_CLOSED_STATUS: HostStatusPayload = {
  state: 'unsolved',
  message: 'editor closed: solving the code of the last solve',
  canTryHarder: false,
  actions: {
    solve: true,
    'update-guesses': true,
    stop: false,
    'reset-inputs': true,
  },
  editor: 'closed',
};

const DEFAULT_OPEN_STATUS: HostStatusPayload = {
  state: 'unsolved',
  message: '',
  canTryHarder: false,
  actions: {
    solve: true,
    'update-guesses': true,
    stop: false,
    'reset-inputs': true,
  },
  editor: 'open',
};

export default function DashboardWindow({ name }: DashboardWindowProps) {
  const theme = useUIStore((s) => s.theme);
  const [sessionId, setSessionId] = useState('');
  const [title, setTitle] = useState(name);
  const [revision, setRevision] = useState(0);
  const [dataVersion, setDataVersion] = useState(0);
  const [editorOpen, setEditorOpen] = useState(false);
  const [status, setStatus] = useState<HostStatusPayload>(DEFAULT_OPEN_STATUS);
  const [error, setError] = useState('');

  const ownerWindowIdRef = useRef<string | null>(null);
  const pendingAcksRef = useRef<Map<string, () => void>>(new Map());
  const sessionIdRef = useRef('');
  const statusRef = useRef(status);
  const hostWrapRef = useRef<HTMLDivElement>(null);

  sessionIdRef.current = sessionId;
  statusRef.current = status;

  useEffect(() => {
    document.documentElement.setAttribute('data-theme', theme);
  }, [theme]);

  useEffect(() => {
    document.title = `CoolSolve: ${title}`;
  }, [title]);

  // 1. Adopt opener session, clean URL, and read sessionId + dashboard metadata
  useEffect(() => {
    let cancelled = false;
    const opener = takeDashboardOpener(name);
    if (opener?.tabSessionId) {
      adoptTabSession(opener.tabSessionId);
    }
    try {
      sessionStorage.setItem('coolsolve_popup_dashboard', name);
    } catch { /* ignore */ }
    if (window.location.search.includes('dashboard=')) {
      window.history.replaceState(null, '', window.location.pathname);
    }

    api.getDashboards()
      .then((res) => {
        if (cancelled) return;
        const sid = res.sessionId || opener?.sessionId || '';
        setSessionId(sid);
        const match = res.dashboards.find((d) => d.name === name);
        if (!match) {
          setError(`Dashboard "${name}" was not found in this session.`);
        } else {
          setTitle(match.title || match.name);
        }
      })
      .catch((err: unknown) => {
        if (!cancelled) setError(err instanceof Error ? err.message : String(err));
      });

    return () => {
      cancelled = true;
    };
  }, [name]);

  // 2. Connect BroadcastChannel: discover editor owner, listen for status/solved/acks
  useEffect(() => {
    if (!sessionId) return;
    const ch = getSessionChannel(sessionId);
    if (!ch) return;

    const onMessage = (ev: MessageEvent<SessionChannelMessage>) => {
      const m = ev.data;
      if (!m || m.from === WINDOW_ID) return;
      switch (m.type) {
        case 'owner':
          // A new editor window (or a reloaded one) does not know about this pop-up
          if (ownerWindowIdRef.current !== m.from && !error) {
            broadcastSessionMessage(sessionId, { type: 'popup-opened', from: WINDOW_ID, dashboard: name });
          }
          ownerWindowIdRef.current = m.from;
          setEditorOpen(true);
          setStatus((prev) => ({ ...prev, editor: 'open' }));
          break;
        case 'owner-gone':
          if (ownerWindowIdRef.current === m.from) {
            ownerWindowIdRef.current = null;
            setEditorOpen(false);
            setStatus((prev) => ({
              ...prev,
              editor: 'closed',
              message: 'editor closed: solving the code of the last solve',
            }));
          }
          break;
        case 'ack': {
          const resolveAck = pendingAcksRef.current.get(m.id);
          if (resolveAck) {
            pendingAcksRef.current.delete(m.id);
            resolveAck();
          }
          break;
        }
        case 'status':
          ownerWindowIdRef.current = m.from;
          setEditorOpen(true);
          setStatus(m.status);
          break;
        case 'solved':
        case 'code-changed':
          setDataVersion((v) => v + 1);
          break;
        case 'model-changed':
          // Same name, other model: title and page are read again
          window.location.reload();
          break;
      }
    };

    ch.addEventListener('message', onMessage);
    if (!error) {
      broadcastSessionMessage(sessionId, { type: 'popup-opened', from: WINDOW_ID, dashboard: name });
    }
    broadcastSessionMessage(sessionId, { type: 'who-owns', from: WINDOW_ID });

    // If no owner replies within 350 ms, mark editor closed so the user sees the status
    const ownerTimer = window.setTimeout(() => {
      if (!ownerWindowIdRef.current) {
        setEditorOpen(false);
        setStatus((prev) => ({
          ...DEFAULT_CLOSED_STATUS,
          ...prev,
          editor: 'closed',
          message: prev.message || 'editor closed: solving the code of the last solve',
        }));
      }
    }, 350);

    const onPageHide = () => {
      broadcastSessionMessage(sessionId, { type: 'popup-closed', from: WINDOW_ID, dashboard: name });
    };
    window.addEventListener('pagehide', onPageHide);

    return () => {
      window.clearTimeout(ownerTimer);
      window.removeEventListener('pagehide', onPageHide);
      ch.removeEventListener('message', onMessage);
    };
  }, [sessionId, name, error]);

  // Forward a message to the editor owner and wait up to 500 ms for `ack`
  const forwardToOwner = useCallback((msg: SessionChannelMessage & { id: string }): Promise<boolean> => {
    const sid = sessionIdRef.current;
    if (!sid || !ownerWindowIdRef.current) return Promise.resolve(false);
    return new Promise<boolean>((resolve) => {
      const timer = window.setTimeout(() => {
        pendingAcksRef.current.delete(msg.id);
        ownerWindowIdRef.current = null;
        setEditorOpen(false);
        resolve(false);
      }, 500);
      pendingAcksRef.current.set(msg.id, () => {
        window.clearTimeout(timer);
        resolve(true);
      });
      broadcastSessionMessage(sid, msg);
    });
  }, []);

  // A refused action of the pop-up on its own: say so, and put the widgets back on the model
  const showFallbackError = useCallback((err: unknown) => {
    setStatus((prev) => ({ ...prev, editor: 'closed', state: 'failed', message: `editor closed: ${toErrMsg(err)}` }));
    setDataVersion((v) => v + 1);
  }, []);

  // The pop-up on its own changed the session's code: the results are not those of this code
  const showFallbackStale = useCallback(() => {
    setStatus((prev) => ({
      ...prev,
      editor: 'closed',
      state: 'stale',
      canTryHarder: false,
      message: 'editor closed: inputs changed, not solved yet',
    }));
  }, []);

  const handleAction = useCallback(
    async (action: string) => {
      const acked = await forwardToOwner({
        type: 'action',
        id: nextMessageId(),
        from: WINDOW_ID,
        dashboard: name,
        action,
      });
      if (acked) return;

      // Fallback without editor window: act directly on the server's last code (§9.4)
      setEditorOpen(false);
      try {
        if (action === 'solve') {
          await runFallbackSolve(statusRef.current.canTryHarder, {
            onStatus: (st) => setStatus(st),
            onSolved: () => setDataVersion((v) => v + 1),
          });
        } else if (action === 'stop') {
          await api.cancelSolve();
        } else if (action === 'update-guesses') {
          await api.updateGuesses();
          setStatus((prev) => ({
            ...prev,
            editor: 'closed',
            message: 'editor closed: guesses updated from last solution',
          }));
        } else if (action === 'reset-inputs') {
          const originals = useModelStore.getState().inputOriginals[name] ?? {};
          if (Object.keys(originals).length === 0) return;
          await api.rewriteInputs(originals, undefined, true);
          useModelStore.getState().clearInputOriginals(name);
          showFallbackStale();
          setDataVersion((v) => v + 1);
        }
      } catch (err: unknown) {
        showFallbackError(err);
      }
    },
    [forwardToOwner, name, showFallbackError, showFallbackStale],
  );

  const handleSetInput = useCallback(
    async (values: Record<string, number | string>) => {
      const acked = await forwardToOwner({
        type: 'set-input',
        id: nextMessageId(),
        from: WINDOW_ID,
        dashboard: name,
        values,
      });
      if (acked) return;
      // Fallback without editor window: rewrite the session's code directly on the server (§7.3, §9.4)
      setEditorOpen(false);
      try {
        const res = await api.rewriteInputs(values, undefined, true);
        useModelStore.getState().recordInputOriginals(name, res.changed);
        showFallbackStale();
      } catch (err: unknown) {
        showFallbackError(err);
      }
    },
    [forwardToOwner, name, showFallbackError, showFallbackStale],
  );

  const handlePresentation = useCallback(() => {
    const el = hostWrapRef.current;
    if (!el) return;
    if (document.fullscreenElement) document.exitFullscreen().catch(() => {});
    else if (el.requestFullscreen) el.requestFullscreen().catch(() => {});
  }, []);

  const handleReload = useCallback(async () => {
    try {
      await api.reloadDashboard(name);
    } catch (err: unknown) {
      setStatus((prev) => ({ ...prev, message: `Not re-read from disk: ${toErrMsg(err)}` }));
    }
    setRevision((r) => r + 1);
  }, [name]);

  const handleShowInMain = useCallback(() => {
    if (sessionId) {
      broadcastSessionMessage(sessionId, { type: 'show-in-main', from: WINDOW_ID, dashboard: name });
      broadcastSessionMessage(sessionId, { type: 'popup-closed', from: WINDOW_ID, dashboard: name });
    }
    window.close();
  }, [sessionId, name]);

  const handleOpenEditor = useCallback(() => {
    // The new window inherits this tab's sessionStorage, hence its session
    window.open('/?reconnect', '_blank');
  }, []);

  return (
    <div className="dashboard-popup-page" data-theme={theme}>
      <header className="dashboard-popup-header">
        <span className="dashboard-popup-title">{title}</span>
        <span className={`dashboard-popup-status state-${status.state}`}>
          {status.message || (!editorOpen ? 'editor closed: solving the code of the last solve' : status.state)}
        </span>
        <div className="dashboard-tab-actions">
          {!editorOpen && (
            <button
              type="button"
              className="dashboard-bar-btn primary"
              onClick={handleOpenEditor}
              title="Open the CoolSolve editor window for this session"
            >
              <ExternalLink size={13} /> Open the editor
            </button>
          )}
          <button type="button" className="dashboard-bar-btn" onClick={handlePresentation} title="Presentation mode">
            <Maximize2 size={13} /> Present
          </button>
          <button type="button" className="dashboard-bar-btn" onClick={handleReload} title="Reload dashboard">
            <RefreshCw size={13} /> Reload
          </button>
          {editorOpen && (
            <button
              type="button"
              className="dashboard-bar-btn"
              onClick={handleShowInMain}
              title="Close pop-up and show dashboard in the main window"
            >
              <CornerDownLeft size={13} /> Show in main window
            </button>
          )}
        </div>
      </header>

      <div className="dashboard-host-wrap" ref={hostWrapRef}>
        {error ? (
          <div className="dashboard-empty">{error}</div>
        ) : (
          <DashboardHost
            sessionId={sessionId}
            name={name}
            revision={revision}
            dataVersion={dataVersion}
            theme={theme}
            status={status}
            onAction={handleAction}
            onSetInput={handleSetInput}
          />
        )}
      </div>
    </div>
  );
}

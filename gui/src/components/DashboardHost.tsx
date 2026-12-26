/**
 * DashboardHost.tsx — Sandboxed iframe host (`sandbox="allow-scripts"`) and
 * ordered `postMessage` bridge for one dashboard (docs/plans/dashboards.md §9.2–9.3).
 *
 * Reused by both `DashboardOverlay` (pane over the editor) and `DashboardWindow` (pop-up).
 */

import { useEffect, useRef, useCallback } from 'react';
import { api } from '../api/client';
import type { DashboardPlotRequest } from '../api/types';
import type { HostStatusPayload } from '../utils/sessionChannel';
import { syncEditorCode } from '../utils/sessionActions';
import { toErrMsg } from '../utils/errors';

export interface DashboardHostProps {
  sessionId: string;
  name: string;
  revision: number;
  dataVersion: number;
  theme: 'light' | 'dark';
  status: HostStatusPayload;
  onAction: (action: string) => Promise<void>;
  onSetInput?: (values: Record<string, number | string>) => Promise<void>;
  /** Escape was pressed in the dashboard. */
  onClose?: () => void;
}

export default function DashboardHost({
  sessionId,
  name,
  revision,
  dataVersion,
  theme,
  status,
  onAction,
  onSetInput,
  onClose,
}: DashboardHostProps) {
  const iframeRef = useRef<HTMLIFrameElement>(null);
  const readyRef = useRef(false);
  const plotsRef = useRef<DashboardPlotRequest[]>([]);
  const queueRef = useRef<Promise<void>>(Promise.resolve());
  const statusRef = useRef(status);
  const themeRef = useRef(theme);
  const onActionRef = useRef(onAction);
  const onSetInputRef = useRef(onSetInput);
  const onCloseRef = useRef(onClose);

  statusRef.current = status;
  themeRef.current = theme;
  onActionRef.current = onAction;
  onSetInputRef.current = onSetInput;
  onCloseRef.current = onClose;

  const postToIframe = useCallback((msg: Record<string, unknown>) => {
    const win = iframeRef.current?.contentWindow;
    if (!win) return;
    win.postMessage({ source: 'coolsolve-host', ...msg }, '*');
  }, []);

  /** `first`: the dashboard just loaded, and the session may not have the editor's code yet. */
  const pushData = useCallback(async (first = false) => {
    if (!readyRef.current || !sessionId) return;
    try {
      if (first) await syncEditorCode();
      const data = await api.getDashboardData(plotsRef.current, themeRef.current);
      postToIframe({ type: 'data', data, theme: themeRef.current });
      postToIframe({ type: 'status', status: statusRef.current });
    } catch (err: unknown) {
      const message = `could not read the model: ${toErrMsg(err)}`;
      postToIframe({ type: 'status', status: { ...statusRef.current, state: 'failed', message } });
    }
  }, [sessionId, postToIframe]);

  // Reset ready flag whenever the iframe reloads (name, sessionId, or revision changes)
  useEffect(() => {
    readyRef.current = false;
    plotsRef.current = [];
  }, [sessionId, name, revision]);

  // Listen to messages from THIS iframe only (`event.source === iframe.contentWindow`)
  useEffect(() => {
    const handler = (event: MessageEvent) => {
      const iframeWin = iframeRef.current?.contentWindow;
      if (!iframeWin || event.source !== iframeWin) return;
      const msg = event.data as Record<string, unknown> | null;
      if (!msg || msg.source !== 'coolsolve-dashboard') return;

      if (msg.type === 'ready') {
        readyRef.current = true;
        const rawPlots = Array.isArray(msg.plots) ? msg.plots : [];
        plotsRef.current = rawPlots
          .filter((p): p is Record<string, unknown> => Boolean(p && typeof p === 'object' && typeof (p as Record<string, unknown>).ref === 'string'))
          .map((p) => ({
            ref: String(p.ref),
            width: typeof p.width === 'number' && Number.isFinite(p.width) ? p.width : 640,
            height: typeof p.height === 'number' && Number.isFinite(p.height) ? p.height : 440,
          }));
        // The data can take a while: a first message keeps the runtime from going standalone
        postToIframe({ type: 'status', status: statusRef.current });
        void pushData(true);
        return;
      }

      if (msg.type === 'close') {
        onCloseRef.current?.();
        return;
      }

      if (msg.type === 'action' && typeof msg.action === 'string') {
        const act = msg.action;
        // Queued behind the running solve, a stop would arrive after its end
        if (act === 'stop') {
          void onActionRef.current(act);
          return;
        }
        queueRef.current = queueRef.current
          .then(() => onActionRef.current(act))
          .catch(() => {});
        return;
      }

      if (msg.type === 'set-input' && msg.values && typeof msg.values === 'object') {
        const vals = msg.values as Record<string, number | string>;
        queueRef.current = queueRef.current
          .then(async () => {
            if (onSetInputRef.current) await onSetInputRef.current(vals);
          })
          .catch(() => {});
      }
    };

    window.addEventListener('message', handler);
    return () => window.removeEventListener('message', handler);
  }, [pushData, postToIframe]);

  // Re-fetch and push fresh data after each solve or theme change
  useEffect(() => {
    if (readyRef.current) {
      void pushData();
    }
  }, [dataVersion, theme, pushData]);

  // Push status updates live (solving, failed, canTryHarder, actions, editor open/closed)
  useEffect(() => {
    if (readyRef.current) {
      postToIframe({ type: 'status', status });
    }
  }, [status, postToIframe]);

  if (!sessionId) {
    return <div className="dashboard-empty">Waiting for session...</div>;
  }

  const src = `/d/${encodeURIComponent(sessionId)}/${encodeURIComponent(name)}.html?v=${revision}`;

  return (
    <iframe
      ref={iframeRef}
      key={`${sessionId}:${name}:${revision}`}
      className="dashboard-iframe"
      title={`Dashboard: ${name}`}
      sandbox="allow-scripts"
      src={src}
    />
  );
}

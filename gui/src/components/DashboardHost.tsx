/**
 * DashboardHost.tsx — Sandboxed iframe host (`sandbox="allow-scripts"`) and
 * ordered `postMessage` bridge for one dashboard (docs/plans/dashboards.md §9.2–9.3).
 *
 * Reused by both `DashboardTab` (bottom panel) and `DashboardWindow` (pop-up).
 */

import { useEffect, useRef, useCallback } from 'react';
import { api } from '../api/client';
import type { DashboardPlotRequest } from '../api/types';
import type { HostStatusPayload } from '../utils/sessionChannel';

export interface DashboardHostProps {
  sessionId: string;
  name: string;
  revision: number;
  dataVersion: number;
  theme: 'light' | 'dark';
  status: HostStatusPayload;
  onAction: (action: string) => Promise<void>;
  onSetInput?: (values: Record<string, number | string>) => Promise<void>;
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
}: DashboardHostProps) {
  const iframeRef = useRef<HTMLIFrameElement>(null);
  const readyRef = useRef(false);
  const plotsRef = useRef<DashboardPlotRequest[]>([]);
  const initialInputsRef = useRef<Record<string, number | string> | null>(null);
  const queueRef = useRef<Promise<void>>(Promise.resolve());
  const statusRef = useRef(status);
  const themeRef = useRef(theme);
  const onActionRef = useRef(onAction);
  const onSetInputRef = useRef(onSetInput);

  statusRef.current = status;
  themeRef.current = theme;
  onActionRef.current = onAction;
  onSetInputRef.current = onSetInput;

  const postToIframe = useCallback((msg: Record<string, unknown>) => {
    const win = iframeRef.current?.contentWindow;
    if (!win) return;
    win.postMessage({ source: 'coolsolve-host', ...msg }, '*');
  }, []);

  const pushData = useCallback(async () => {
    if (!readyRef.current || !sessionId) return;
    try {
      const data = await api.getDashboardData(plotsRef.current, themeRef.current);
      // Record the opening input values once per dashboard load for `reset-inputs` (§7.3)
      if (initialInputsRef.current === null && data && typeof data === 'object' && data.variables && typeof data.variables === 'object') {
        const snap: Record<string, number | string> = {};
        for (const [k, rec] of Object.entries(data.variables as Record<string, Record<string, unknown>>)) {
          if (rec && rec.input === true && (typeof rec.value === 'number' || typeof rec.value === 'string')) {
            snap[k] = rec.value;
          }
        }
        initialInputsRef.current = snap;
      }
      postToIframe({ type: 'data', data, theme: themeRef.current });
      postToIframe({ type: 'status', status: statusRef.current });
    } catch {
      // Ignore transient fetch errors while model reloads
    }
  }, [sessionId, postToIframe]);

  // Reset ready flag whenever the iframe reloads (name, sessionId, or revision changes)
  useEffect(() => {
    readyRef.current = false;
    plotsRef.current = [];
    initialInputsRef.current = null;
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
        void pushData();
        return;
      }

      if (msg.type === 'action' && typeof msg.action === 'string') {
        const act = msg.action;
        queueRef.current = queueRef.current
          .then(async () => {
            if (act === 'reset-inputs') {
              const init = initialInputsRef.current;
              if (init && Object.keys(init).length > 0 && onSetInputRef.current) {
                await onSetInputRef.current(init);
                await pushData();
              }
              return;
            }
            await onActionRef.current(act);
          })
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
  }, [pushData]);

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

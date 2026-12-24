/**
 * DashboardTab.tsx — Bottom-panel tab hosting one dashboard (docs/plans/dashboards.md §4.2).
 *
 * Offers: Pop out, Always open in a window toggle (`<cs-dashboard open="window">`),
 * Presentation (fullscreen), Reload (re-reads disk when opened from disk), and
 * Export standalone file. When the dashboard is popped out in its own window, shows
 * a compact placeholder with "Bring to front" and "Show here".
 */

import { useCallback, useMemo, useRef, useState } from 'react';
import { ExternalLink, Maximize2, RefreshCw, Download, AppWindow } from 'lucide-react';
import { api } from '../api/client';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import { downloadBlob } from '../utils/download';
import { toErrMsg } from '../utils/errors';
import { applyEditorInputChanges, buildHostStatus, executeEditorDashboardAction } from '../utils/sessionActions';
import {
  closeDashboardPopup,
  focusDashboardPopup,
  openDashboardPopup,
} from '../utils/sessionChannel';
import DashboardHost from './DashboardHost';

interface DashboardTabProps {
  name: string;
}

/** Update `<cs-dashboard open="...">` in HTML source. */
function setHtmlOpenMode(html: string, mode: 'tab' | 'window'): string {
  const tagRe = /<cs-dashboard\b([^>]*)>/i;
  const m = html.match(tagRe);
  if (m) {
    const attrs = m[1];
    if (/\bopen\s*=/i.test(attrs)) {
      const updated = attrs.replace(/\bopen\s*=\s*(?:"[^"]*"|'[^']*'|[^\s>]+)/i, `open="${mode}"`);
      return html.replace(tagRe, `<cs-dashboard${updated}>`);
    }
    return html.replace(tagRe, `<cs-dashboard${attrs} open="${mode}">`);
  }
  if (/<body\b[^>]*>/i.test(html)) {
    return html.replace(/(<body\b[^>]*>)/i, `$1\n<cs-dashboard open="${mode}"></cs-dashboard>`);
  }
  return `<cs-dashboard open="${mode}"></cs-dashboard>\n${html}`;
}

export default function DashboardTab({ name }: DashboardTabProps) {
  const sessionId = useModelStore((s) => s.sessionId);
  const dashboards = useModelStore((s) => s.dashboards);
  const setDashboards = useModelStore((s) => s.setDashboards);
  const setDirty = useModelStore((s) => s.setDirty);
  const resultCode = useModelStore((s) => s.resultCode);
  const actionError = useModelStore((s) => s.actionError);
  const dashboardsRevision = useModelStore((s) => s.dashboardsRevision);
  const bumpDashboardsRevision = useModelStore((s) => s.bumpDashboardsRevision);
  const solveRevision = useModelStore((s) => s.solveRevision);
  const solving = useModelStore((s) => s.solving);
  const tryHarderAvailable = useModelStore((s) => s.tryHarderAvailable);
  const deepSearchRunning = useModelStore((s) => s.deepSearchRunning);
  const lastResult = useModelStore((s) => s.lastResult);
  const eescode = useModelStore((s) => s.eescode);
  const sol = useModelStore((s) => s.sol);
  const addConsoleLine = useModelStore((s) => s.addConsoleLine);

  const theme = useUIStore((s) => s.theme);
  const poppedOut = useUIStore((s) => Boolean(s.poppedOutDashboards[name]));
  const setDashboardPoppedOut = useUIStore((s) => s.setDashboardPoppedOut);

  const [notice, setNotice] = useState('');
  const containerRef = useRef<HTMLDivElement>(null);

  const info = useMemo(() => dashboards.find((d) => d.name === name), [dashboards, name]);

  const status = useMemo(
    () => buildHostStatus('open'),
    // eslint-disable-next-line react-hooks/exhaustive-deps
    [solving, tryHarderAvailable, deepSearchRunning, lastResult, eescode, sol, resultCode, actionError],
  );

  const handleAction = useCallback(
    async (action: string) => {
      await executeEditorDashboardAction(action, name);
    },
    [name],
  );

  const handleSetInput = useCallback(
    async (values: Record<string, number | string>) => {
      await applyEditorInputChanges(values, name);
    },
    [name],
  );

  const handlePopOut = useCallback(() => {
    if (!info) return;
    setNotice('');
    const win = openDashboardPopup(info, sessionId);
    if (win) {
      setDashboardPoppedOut(name, true);
    } else {
      setNotice('Pop-up blocked by browser — showing dashboard in this tab.');
    }
  }, [info, sessionId, name, setDashboardPoppedOut]);

  const handleToggleAlwaysWindow = useCallback(async () => {
    if (!info) return;
    const nextMode: 'tab' | 'window' = info.open === 'window' ? 'tab' : 'window';
    try {
      const html = await api.getDashboardHtml(name);
      const updated = setHtmlOpenMode(html, nextMode);
      await api.putDashboard(name, updated);
      setDirty(true);
      const list = await api.getDashboards();
      setDashboards(list.dashboards);
      addConsoleLine(`>>> Dashboard ${name}: open mode set to "${nextMode}"`);
    } catch (err: unknown) {
      addConsoleLine(`>>> ERROR updating dashboard ${name}: ${toErrMsg(err)}`);
    }
  }, [info, name, setDashboards, setDirty, addConsoleLine]);

  const handlePresentation = useCallback(() => {
    const el = containerRef.current;
    if (!el) return;
    if (document.fullscreenElement) {
      document.exitFullscreen().catch(() => {});
    } else if (el.requestFullscreen) {
      el.requestFullscreen().catch(() => {});
    }
  }, []);

  const handleReload = useCallback(async () => {
    setNotice('');
    try {
      await api.reloadDashboard(name);
      const list = await api.getDashboards();
      setDashboards(list.dashboards);
    } catch (err: unknown) {
      setNotice(`Not re-read from disk: ${toErrMsg(err)}`);
      addConsoleLine(`>>> ERROR reloading dashboard ${name}: ${toErrMsg(err)}`);
    }
    // The page restarts even when there is no file to read
    bumpDashboardsRevision();
  }, [name, setDashboards, bumpDashboardsRevision, addConsoleLine]);

  const handleExportStandalone = useCallback(async () => {
    try {
      const blob = await api.downloadDashboardStandalone(name);
      downloadBlob(blob, `${name}_standalone.html`);
      addConsoleLine(`>>> Exported standalone dashboard: ${name}_standalone.html`);
    } catch (err: unknown) {
      addConsoleLine(`>>> ERROR exporting dashboard ${name}: ${toErrMsg(err)}`);
    }
  }, [name, addConsoleLine]);

  const handleBringToFront = useCallback(() => {
    if (!focusDashboardPopup(name) && info) {
      const win = openDashboardPopup(info, sessionId);
      if (!win) {
        setDashboardPoppedOut(name, false);
        setNotice('Pop-up blocked by browser — showing dashboard here.');
      }
    }
  }, [name, info, sessionId, setDashboardPoppedOut]);

  const handleShowHere = useCallback(() => {
    closeDashboardPopup(name);
    setDashboardPoppedOut(name, false);
  }, [name, setDashboardPoppedOut]);

  if (!info) {
    return <div className="dashboard-empty">Dashboard &ldquo;{name}&rdquo; is not available.</div>;
  }

  return (
    <div className="dashboard-tab" ref={containerRef}>
      <div className="dashboard-tab-bar">
        <span className="dashboard-tab-title">{info.title || info.name}</span>
        {notice && <span className="dashboard-tab-notice">{notice}</span>}
        <div className="dashboard-tab-actions">
          <button
            type="button"
            className={`dashboard-bar-btn${info.open === 'window' ? ' active' : ''}`}
            onClick={handleToggleAlwaysWindow}
            title="Always open this dashboard in a pop-up window (edits open=&quot;window&quot; in the file)"
          >
            <AppWindow size={13} /> {info.open === 'window' ? 'Opens in window' : 'Always in window'}
          </button>
          <button
            type="button"
            className="dashboard-bar-btn"
            onClick={handlePopOut}
            title="Pop out into its own window (can be moved to a second screen)"
          >
            <ExternalLink size={13} /> Pop out
          </button>
          <button
            type="button"
            className="dashboard-bar-btn"
            onClick={handlePresentation}
            title="Presentation mode (full screen)"
          >
            <Maximize2 size={13} /> Present
          </button>
          <button
            type="button"
            className="dashboard-bar-btn"
            onClick={handleReload}
            title="Reload dashboard file"
          >
            <RefreshCw size={13} /> Reload
          </button>
          <button
            type="button"
            className="dashboard-bar-btn"
            onClick={handleExportStandalone}
            title="Export self-contained standalone HTML file"
          >
            <Download size={13} /> Export
          </button>
        </div>
      </div>

      {poppedOut ? (
        <div className="dashboard-popped-placeholder">
          <p>
            Dashboard <strong>{info.title || info.name}</strong> is open in its own window.
          </p>
          <div className="dashboard-popped-buttons">
            <button type="button" className="toolbar-btn primary" onClick={handleBringToFront}>
              Bring to front
            </button>
            <button type="button" className="toolbar-btn" onClick={handleShowHere}>
              Show here
            </button>
          </div>
        </div>
      ) : (
        <div className="dashboard-host-wrap">
          <DashboardHost
            sessionId={sessionId}
            name={name}
            revision={dashboardsRevision}
            dataVersion={solveRevision}
            theme={theme}
            status={status}
            onAction={handleAction}
            onSetInput={handleSetInput}
          />
        </div>
      )}
    </div>
  );
}

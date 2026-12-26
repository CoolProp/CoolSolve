/**
 * DashboardOverlay.tsx — the pane that shows one dashboard over the editor, opened from the
 * Dashboards menu (docs/dashboards.md).
 *
 * Its bar has: pop out (own window), full screen, reload (re-reads the disk when the model was opened
 * from disk), a menu (export, download, check, open mode, delete), and close (also Escape).
 */

import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import {
  AppWindow,
  CheckCircle2,
  Download,
  ExternalLink,
  FileCode,
  Maximize2,
  MoreHorizontal,
  RefreshCw,
  Trash2,
  X,
} from 'lucide-react';
import { api } from '../api/client';
import type { DashboardCheckReport } from '../api/types';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import { downloadBlob } from '../utils/download';
import { toErrMsg } from '../utils/errors';
import {
  applyEditorInputChanges,
  buildHostStatus,
  executeEditorDashboardAction,
  syncEditorCode,
} from '../utils/sessionActions';
import { closeDashboardPopup, openDashboardPopup } from '../utils/sessionChannel';
import DashboardCheckBox from './DashboardCheckBox';
import DashboardHost from './DashboardHost';

interface DashboardOverlayProps {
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

export default function DashboardOverlay({ name }: DashboardOverlayProps) {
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
  const setOpenDashboard = useUIStore((s) => s.setOpenDashboard);
  const setDashboardPoppedOut = useUIStore((s) => s.setDashboardPoppedOut);

  const [notice, setNotice] = useState('');
  const [menuOpen, setMenuOpen] = useState(false);
  const [report, setReport] = useState<DashboardCheckReport | null>(null);
  const containerRef = useRef<HTMLDivElement>(null);
  const menuRef = useRef<HTMLDivElement>(null);

  const close = useCallback(() => setOpenDashboard(''), [setOpenDashboard]);

  // Escape closes the pane as soon as it is open; the frame forwards its own Escape (onClose)
  useEffect(() => containerRef.current?.focus(), []);

  useEffect(() => {
    if (!menuOpen) return;
    const onDown = (e: MouseEvent) => {
      if (!menuRef.current?.contains(e.target as Node)) setMenuOpen(false);
    };
    // A click in the dashboard goes to its frame: this page only loses the focus
    const onBlur = () => setMenuOpen(false);
    document.addEventListener('mousedown', onDown);
    window.addEventListener('blur', onBlur);
    return () => {
      document.removeEventListener('mousedown', onDown);
      window.removeEventListener('blur', onBlur);
    };
  }, [menuOpen]);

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
      close();
    } else {
      setNotice('Pop-up blocked by the browser');
    }
  }, [info, sessionId, name, setDashboardPoppedOut, close]);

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

  const handleDownloadSource = useCallback(async () => {
    try {
      const html = await api.getDashboardHtml(name);
      downloadBlob(new Blob([html], { type: 'text/html;charset=utf-8' }), `${name}.html`);
    } catch (err: unknown) {
      setNotice(`Not downloaded: ${toErrMsg(err)}`);
    }
  }, [name]);

  const handleCheck = useCallback(async () => {
    setNotice('');
    try {
      await syncEditorCode();  // the server checks against the session's code
      setReport(await api.checkDashboard(await api.getDashboardHtml(name)));
    } catch (err: unknown) {
      setNotice(`Not checked: ${toErrMsg(err)}`);
    }
  }, [name]);

  const handleDelete = useCallback(async () => {
    if (!window.confirm(`Delete the dashboard "${name}"?`)) return;
    try {
      closeDashboardPopup(name);
      setDashboardPoppedOut(name, false);
      await api.deleteDashboard(name);
      const list = await api.getDashboards();
      setDashboards(list.dashboards);
      setDirty(true);
      addConsoleLine(`>>> Deleted dashboard "${name}"`);
      close();
    } catch (err: unknown) {
      setNotice(`Not deleted: ${toErrMsg(err)}`);
    }
  }, [name, setDashboardPoppedOut, setDashboards, setDirty, addConsoleLine, close]);

  if (!info) return null;

  const menuItem = (label: string, icon: React.ReactNode, onClick: () => void, className = '') => (
    <button
      type="button"
      role="menuitem"
      className={`dashboard-dropdown-item ${className}`}
      onClick={() => {
        setMenuOpen(false);
        onClick();
      }}
    >
      {icon} {label}
    </button>
  );

  return (
    <div
      className="dashboard-overlay"
      ref={containerRef}
      role="dialog"
      aria-label={`Dashboard: ${info.title || info.name}`}
      tabIndex={-1}
      onKeyDown={(e) => {
        if (e.key !== 'Escape') return;
        if (menuOpen) setMenuOpen(false);
        else close();
      }}
    >
      <div className="pane-bar">
        <span className="pane-bar-title">{info.title || info.name}</span>
        {notice && <span className="pane-bar-notice">{notice}</span>}
        <div className="pane-bar-actions">
          <button
            type="button"
            className="dashboard-bar-btn"
            onClick={handlePopOut}
            title="Pop out into its own window (can be moved to a second screen)"
          >
            <ExternalLink size={13} /> Pop out
          </button>
          <button type="button" className="dashboard-bar-btn" onClick={handlePresentation} title="Full screen">
            <Maximize2 size={13} /> Full screen
          </button>
          <button type="button" className="dashboard-bar-btn" onClick={handleReload} title="Reload the dashboard file">
            <RefreshCw size={13} /> Reload
          </button>
          <div className="dashboard-menu-wrap" ref={menuRef}>
            <button
              type="button"
              className="dashboard-bar-btn"
              onClick={() => setMenuOpen((o) => !o)}
              title="More actions"
              aria-label="More actions"
              aria-haspopup="menu"
              aria-expanded={menuOpen}
            >
              <MoreHorizontal size={13} />
            </button>
            {menuOpen && (
              <div className="dashboard-dropdown align-right" role="menu">
                {menuItem('Export standalone file', <Download size={14} />, () => { void handleExportStandalone(); })}
                {menuItem('Download source', <FileCode size={14} />, () => { void handleDownloadSource(); })}
                {menuItem('Check', <CheckCircle2 size={14} />, () => { void handleCheck(); })}
                {menuItem(
                  info.open === 'window' ? 'Open in this pane from now on' : 'Always open in a window',
                  <AppWindow size={14} />,
                  () => { void handleToggleAlwaysWindow(); },
                )}
                <div className="dashboard-dropdown-sep" />
                {menuItem('Delete', <Trash2 size={14} />, () => { void handleDelete(); }, 'danger')}
              </div>
            )}
          </div>
          <button
            type="button"
            className="dashboard-bar-btn dashboard-overlay-close"
            onClick={close}
            title="Close the dashboard (Escape)"
            aria-label="Close the dashboard"
          >
            <X size={14} />
          </button>
        </div>
      </div>

      {report && <DashboardCheckBox report={report} onClose={() => setReport(null)} />}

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
          onClose={close}
        />
      </div>
    </div>
  );
}

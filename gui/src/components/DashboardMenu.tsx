/**
 * DashboardMenu.tsx — Toolbar "Dashboards" drop-down menu (docs/plans/dashboards.md §4.2).
 *
 * Lists the dashboards of the current model, lets the user import HTML (and optional
 * asset images), and offers actions on the currently shown dashboard: Export standalone
 * file, Download source, Check, and Delete.
 */

import { useCallback, useEffect, useRef, useState } from 'react';
import {
  LayoutDashboard,
  ChevronDown,
  Plus,
  Upload,
  Download,
  FileCode,
  CheckCircle2,
  Trash2,
  ExternalLink,
} from 'lucide-react';
import { api } from '../api/client';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import type { DashboardInfo } from '../api/types';
import { downloadBlob } from '../utils/download';
import { toErrMsg } from '../utils/errors';
import { closeDashboardPopup, openDashboardPopup } from '../utils/sessionChannel';
import { syncEditorCode } from '../utils/sessionActions';
import AddDashboardModal from './AddDashboardModal';

/** Sanitize a filename stem into a valid dashboard identifier `[A-Za-z0-9_-]+`. */
function sanitizeDashboardName(filename: string): string {
  const stem = filename.replace(/\.html?$/i, '');
  const clean = stem.replace(/[^A-Za-z0-9_-]+/g, '_').replace(/^_+|_+$/g, '');
  return clean || 'dashboard';
}

export default function DashboardMenu() {
  const sessionId = useModelStore((s) => s.sessionId);
  const dashboards = useModelStore((s) => s.dashboards);
  const setDashboards = useModelStore((s) => s.setDashboards);
  const setSessionId = useModelStore((s) => s.setSessionId);
  const setDirty = useModelStore((s) => s.setDirty);
  const bumpDashboardsRevision = useModelStore((s) => s.bumpDashboardsRevision);
  const addConsoleLine = useModelStore((s) => s.addConsoleLine);

  const bottomTab = useUIStore((s) => s.bottomTab);
  const setBottomTab = useUIStore((s) => s.setBottomTab);
  const setDashboardPoppedOut = useUIStore((s) => s.setDashboardPoppedOut);

  const [open, setOpen] = useState(false);
  const [addModalOpen, setAddModalOpen] = useState(false);
  const menuRef = useRef<HTMLDivElement>(null);
  const fileInputRef = useRef<HTMLInputElement>(null);

  const activeName = bottomTab.startsWith('dashboard:') ? bottomTab.slice('dashboard:'.length) : '';
  const activeDashboard = dashboards.find((d) => d.name === activeName) ?? null;

  useEffect(() => {
    if (!open) return;
    const onDocClick = (e: MouseEvent) => {
      if (menuRef.current && !menuRef.current.contains(e.target as Node)) setOpen(false);
    };
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') setOpen(false);
    };
    document.addEventListener('mousedown', onDocClick);
    document.addEventListener('keydown', onKey);
    return () => {
      document.removeEventListener('mousedown', onDocClick);
      document.removeEventListener('keydown', onKey);
    };
  }, [open]);

  const handleOpenDashboard = useCallback(
    (d: DashboardInfo) => {
      setOpen(false);
      setBottomTab(`dashboard:${d.name}`);
      if (d.open === 'window') {
        const win = openDashboardPopup(d, sessionId);
        if (win) setDashboardPoppedOut(d.name, true);
        else addConsoleLine(`>>> [Warning] Pop-up blocked for dashboard ${d.name}; opened in bottom tab.`);
      }
    },
    [sessionId, setBottomTab, setDashboardPoppedOut, addConsoleLine],
  );

  const handleImportClick = useCallback(() => {
    setOpen(false);
    fileInputRef.current?.click();
  }, []);

  const handleFilesSelected = useCallback(
    async (e: React.ChangeEvent<HTMLInputElement>) => {
      const files = Array.from(e.target.files ?? []);
      e.target.value = '';
      if (files.length === 0) return;

      const htmlFiles = files.filter((f) => /\.html?$/i.test(f.name));
      const assetFiles = files.filter((f) => /\.(svg|png|jpe?g|webp)$/i.test(f.name));

      try {
        await syncEditorCode();  // the check of the server is made against the session's code
        for (const af of assetFiles) {
          await api.putDashboardAsset(af.name, af);
          setDirty(true);
          addConsoleLine(`>>> Imported dashboard asset: assets/${af.name}`);
        }
        let lastImported = '';
        for (const hf of htmlFiles) {
          const name = sanitizeDashboardName(hf.name);
          if (dashboards.some((d) => d.name === name) && !window.confirm(`Replace the dashboard "${name}"?`)) continue;
          const html = await hf.text();
          const res = await api.putDashboard(name, html);
          lastImported = name;
          setDirty(true);
          addConsoleLine(`>>> Imported dashboard "${name}" (${res.check.errors} error(s), ${res.check.warnings} warning(s))`);
          for (const iss of res.check.issues) {
            const sev = iss.severity === 'error' ? 'ERROR' : iss.severity === 'warning' ? '[Warning]' : '[Info]';
            const loc = iss.line > 0 ? ` line ${iss.line}` : '';
            addConsoleLine(`    ${sev}${loc} ${iss.element}: ${iss.message}${iss.suggestion ? ` (${iss.suggestion})` : ''}`);
          }
        }
        const list = await api.getDashboards();
        if (list.sessionId) setSessionId(list.sessionId);
        setDashboards(list.dashboards);
        bumpDashboardsRevision();
        if (lastImported) setBottomTab(`dashboard:${lastImported}`);
      } catch (err: unknown) {
        addConsoleLine(`>>> ERROR importing dashboard: ${toErrMsg(err)}`);
      }
    },
    [dashboards, addConsoleLine, setDirty, setSessionId, setDashboards, bumpDashboardsRevision, setBottomTab],
  );

  const handleExportStandalone = useCallback(async () => {
    if (!activeDashboard) return;
    setOpen(false);
    try {
      const blob = await api.downloadDashboardStandalone(activeDashboard.name);
      downloadBlob(blob, `${activeDashboard.name}_standalone.html`);
      addConsoleLine(`>>> Exported standalone dashboard: ${activeDashboard.name}_standalone.html`);
    } catch (err: unknown) {
      addConsoleLine(`>>> ERROR exporting dashboard: ${toErrMsg(err)}`);
    }
  }, [activeDashboard, addConsoleLine]);

  const handleDownloadSource = useCallback(async () => {
    if (!activeDashboard) return;
    setOpen(false);
    try {
      const html = await api.getDashboardHtml(activeDashboard.name);
      downloadBlob(new Blob([html], { type: 'text/html;charset=utf-8' }), `${activeDashboard.name}.html`);
      addConsoleLine(`>>> Downloaded dashboard source: ${activeDashboard.name}.html`);
    } catch (err: unknown) {
      addConsoleLine(`>>> ERROR downloading dashboard: ${toErrMsg(err)}`);
    }
  }, [activeDashboard, addConsoleLine]);

  const handleCheckActive = useCallback(async () => {
    if (!activeDashboard) return;
    setOpen(false);
    try {
      await syncEditorCode();
      const html = await api.getDashboardHtml(activeDashboard.name);
      const rep = await api.checkDashboard(html);
      setBottomTab('console');
      if (rep.issues.length === 0) {
        addConsoleLine(`>>> SUCCESS: Dashboard "${activeDashboard.name}" passed check with no issues.`);
      } else {
        addConsoleLine(`>>> Dashboard "${activeDashboard.name}" check: ${rep.errors} error(s), ${rep.warnings} warning(s), ${rep.info} info`);
        for (const iss of rep.issues) {
          const sev = iss.severity === 'error' ? 'ERROR' : iss.severity === 'warning' ? '[Warning]' : '[Info]';
          const loc = iss.line > 0 ? ` line ${iss.line}` : '';
          addConsoleLine(`    ${sev}${loc} ${iss.element}: ${iss.message}${iss.suggestion ? ` (${iss.suggestion})` : ''}`);
        }
      }
    } catch (err: unknown) {
      addConsoleLine(`>>> ERROR checking dashboard: ${toErrMsg(err)}`);
    }
  }, [activeDashboard, setBottomTab, addConsoleLine]);

  const handleDeleteActive = useCallback(async () => {
    if (!activeDashboard) return;
    setOpen(false);
    if (!window.confirm(`Delete the dashboard "${activeDashboard.name}"?`)) return;
    try {
      closeDashboardPopup(activeDashboard.name);
      setDashboardPoppedOut(activeDashboard.name, false);
      await api.deleteDashboard(activeDashboard.name);
      const list = await api.getDashboards();
      setDashboards(list.dashboards);
      setDirty(true);
      setBottomTab('console');
      addConsoleLine(`>>> Deleted dashboard "${activeDashboard.name}"`);
    } catch (err: unknown) {
      addConsoleLine(`>>> ERROR deleting dashboard: ${toErrMsg(err)}`);
    }
  }, [activeDashboard, setDashboardPoppedOut, setDashboards, setDirty, setBottomTab, addConsoleLine]);

  return (
    <div className="dashboard-menu-wrap" ref={menuRef}>
      <button
        type="button"
        className={`toolbar-btn${activeDashboard ? ' active' : ''}`}
        onClick={() => setOpen((o) => !o)}
        title="Model dashboards"
      >
        <LayoutDashboard size={16} />
        Dashboards
        {dashboards.length > 0 && <span className="dashboard-count-badge">{dashboards.length}</span>}
        <ChevronDown size={13} />
      </button>

      <input
        ref={fileInputRef}
        type="file"
        multiple
        accept=".html,.htm,.svg,.png,.jpg,.jpeg,.webp"
        style={{ display: 'none' }}
        onChange={handleFilesSelected}
      />

      {open && (
        <div className="dashboard-dropdown" role="menu">
          {dashboards.length > 0 && (
            <>
              <div className="dashboard-dropdown-section">Model dashboards</div>
              {dashboards.map((d) => (
                <button
                  key={d.name}
                  type="button"
                  className={`dashboard-dropdown-item${activeName === d.name ? ' active' : ''}`}
                  onClick={() => handleOpenDashboard(d)}
                  role="menuitem"
                >
                  <span>{d.title || d.name}</span>
                  {d.open === 'window' && <ExternalLink size={12} className="dashboard-item-hint" />}
                </button>
              ))}
              <div className="dashboard-dropdown-sep" />
            </>
          )}

          <button
            type="button"
            className="dashboard-dropdown-item"
            onClick={() => {
              setOpen(false);
              setAddModalOpen(true);
            }}
            role="menuitem"
          >
            <Plus size={14} /> Add dashboard…
          </button>

          <button type="button" className="dashboard-dropdown-item" onClick={handleImportClick} role="menuitem">
            <Upload size={14} /> Import HTML…
          </button>

          {activeDashboard && (
            <>
              <div className="dashboard-dropdown-sep" />
              <div className="dashboard-dropdown-section">Current: {activeDashboard.name}</div>
              <button type="button" className="dashboard-dropdown-item" onClick={handleExportStandalone} role="menuitem">
                <Download size={14} /> Export standalone file
              </button>
              <button type="button" className="dashboard-dropdown-item" onClick={handleDownloadSource} role="menuitem">
                <FileCode size={14} /> Download source
              </button>
              <button type="button" className="dashboard-dropdown-item" onClick={handleCheckActive} role="menuitem">
                <CheckCircle2 size={14} /> Check
              </button>
              <button type="button" className="dashboard-dropdown-item danger" onClick={handleDeleteActive} role="menuitem">
                <Trash2 size={14} /> Delete
              </button>
            </>
          )}
        </div>
      )}

      {addModalOpen && <AddDashboardModal onClose={() => setAddModalOpen(false)} />}
    </div>
  );
}

/**
 * DashboardMenu.tsx — Toolbar "Dashboards" drop-down menu.
 *
 * One click on a dashboard of the model opens it in the overlay pane over the editor
 * (DashboardOverlay.tsx, which has the actions on it), or in its own window when its page asks for one
 * (`<cs-dashboard open="window">`). The menu also adds and imports dashboards.
 */

import { useCallback, useEffect, useRef, useState } from 'react';
import { ChevronDown, ExternalLink, LayoutDashboard, Plus, Upload } from 'lucide-react';
import { api } from '../api/client';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import type { DashboardInfo } from '../api/types';
import { toErrMsg } from '../utils/errors';
import { focusDashboardPopup, openDashboardPopup } from '../utils/sessionChannel';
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

  const activeName = useUIStore((s) => s.openDashboard);
  const setOpenDashboard = useUIStore((s) => s.setOpenDashboard);
  const poppedOut = useUIStore((s) => s.poppedOutDashboards);
  const setDashboardPoppedOut = useUIStore((s) => s.setDashboardPoppedOut);

  const [open, setOpen] = useState(false);
  const [addModalOpen, setAddModalOpen] = useState(false);
  const menuRef = useRef<HTMLDivElement>(null);
  const fileInputRef = useRef<HTMLInputElement>(null);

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
      if (poppedOut[d.name] || d.open === 'window') {
        if (focusDashboardPopup(d.name)) return;
        if (openDashboardPopup(d, sessionId)) {
          setDashboardPoppedOut(d.name, true);
          return;
        }
        addConsoleLine(`>>> [Warning] Pop-up blocked for dashboard ${d.name}; shown over the editor.`);
      }
      setOpenDashboard(d.name);
    },
    [poppedOut, sessionId, setOpenDashboard, setDashboardPoppedOut, addConsoleLine],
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
        if (lastImported) setOpenDashboard(lastImported);
      } catch (err: unknown) {
        addConsoleLine(`>>> ERROR importing dashboard: ${toErrMsg(err)}`);
      }
    },
    [dashboards, addConsoleLine, setDirty, setSessionId, setDashboards, bumpDashboardsRevision, setOpenDashboard],
  );

  return (
    <div className="dashboard-menu-wrap" ref={menuRef}>
      <button
        type="button"
        className={`toolbar-btn${activeName ? ' active' : ''}`}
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
                  {(d.open === 'window' || poppedOut[d.name]) && <ExternalLink size={12} className="dashboard-item-hint" />}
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
        </div>
      )}

      {addModalOpen && <AddDashboardModal onClose={() => setAddModalOpen(false)} />}
    </div>
  );
}

/**
 * AddDashboardModal.tsx — Three-route "Add dashboard" dialog (docs/plans/dashboards.md §4.3):
 *   1. With an AI assistant (recommended): generate prompt, copy, paste/drop HTML, live check + fix-up prompt.
 *   2. From a template: 4 model-aware templates, Download HTML or Add directly.
 *   3. Import HTML file (and optional asset images): check, then add.
 */

import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import { X, Copy, Check, Sparkles, FileCode, Upload, Download, AlertTriangle, CheckCircle2 } from 'lucide-react';
import { api } from '../api/client';
import type { DashboardCheckReport } from '../api/types';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import {
  DASHBOARD_TEMPLATES,
  extractHtmlFromLlmAnswer,
  generateDashboardTemplate,
  type TemplateKind,
} from '../dashboard/templates';
import { sanitizeRefName, suggestUniqueRefName } from '../utils/diagrams';
import { downloadBlob } from '../utils/download';
import { toErrMsg } from '../utils/errors';
import { copyToClipboard } from '../utils/includes';
import { syncEditorCode } from '../utils/sessionActions';

interface AddDashboardModalProps {
  onClose: () => void;
}

type RouteTab = 'ai' | 'template' | 'import';

export default function AddDashboardModal({ onClose }: AddDashboardModalProps) {
  const modelName = useModelStore((s) => s.modelName);
  const parsedVariables = useModelStore((s) => s.parsedVariables);
  const diagrams = useModelStore((s) => s.diagrams);
  const integralTable = useModelStore((s) => s.integralTable);
  const dashboards = useModelStore((s) => s.dashboards);
  const setDashboards = useModelStore((s) => s.setDashboards);
  const setSessionId = useModelStore((s) => s.setSessionId);
  const setDirty = useModelStore((s) => s.setDirty);
  const bumpDashboardsRevision = useModelStore((s) => s.bumpDashboardsRevision);
  const addConsoleLine = useModelStore((s) => s.addConsoleLine);
  const setBottomTab = useUIStore((s) => s.setBottomTab);

  const defaultName = useMemo(
    () => suggestUniqueRefName('main', dashboards.map((d) => d.name)),
    [dashboards],
  );

  const [route, setRoute] = useState<RouteTab>('ai');
  const [dashName, setDashName] = useState(defaultName);

  // Route 1: AI assistant
  const [userRequest, setUserRequest] = useState('');
  const [includeCode, setIncludeCode] = useState(true);
  const [includeValues, setIncludeValues] = useState(true);
  const [promptText, setPromptText] = useState('');
  const [promptLoading, setPromptLoading] = useState(false);
  const [promptCopied, setPromptCopied] = useState(false);
  const [pastedHtml, setPastedHtml] = useState('');
  const [checkReport, setCheckReport] = useState<DashboardCheckReport | null>(null);
  const [fixupCopied, setFixupCopied] = useState(false);
  const [saving, setSaving] = useState(false);
  const [errorMsg, setErrorMsg] = useState('');

  // Route 2: Templates
  const [selectedTemplate, setSelectedTemplate] = useState<TemplateKind>('blank');

  // Route 3: Import file
  const [importHtml, setImportHtml] = useState('');
  const [importAssets, setImportAssets] = useState<File[]>([]);
  const [importCheck, setImportCheck] = useState<DashboardCheckReport | null>(null);
  const fileInputRef = useRef<HTMLInputElement>(null);

  // Close on Escape
  useEffect(() => {
    const onKey = (e: KeyboardEvent) => {
      if (e.key === 'Escape') onClose();
    };
    window.addEventListener('keydown', onKey);
    return () => window.removeEventListener('keydown', onKey);
  }, [onClose]);

  const regeneratePrompt = useCallback(async () => {
    setPromptLoading(true);
    setErrorMsg('');
    try {
      await syncEditorCode();
      const res = await api.getDashboardPrompt({
        request: userRequest,
        dashboardName: sanitizeRefName(dashName, 'main'),
        includeCode,
        includeValues,
      });
      setPromptText(res.prompt);
    } catch (err: unknown) {
      setErrorMsg(toErrMsg(err));
    } finally {
      setPromptLoading(false);
    }
  }, [userRequest, dashName, includeCode, includeValues]);

  // Generate prompt on mount and when options change (debounced)
  useEffect(() => {
    if (route !== 'ai') return;
    const t = window.setTimeout(() => {
      void regeneratePrompt();
    }, 250);
    return () => window.clearTimeout(t);
  }, [route, regeneratePrompt]);

  // Live check when pasted HTML changes (debounced)
  useEffect(() => {
    const html = extractHtmlFromLlmAnswer(pastedHtml);
    if (!html) {
      setCheckReport(null);
      return;
    }
    const t = window.setTimeout(() => {
      syncEditorCode().then(() => api.checkDashboard(html)).then(setCheckReport).catch(() => {});
    }, 300);
    return () => window.clearTimeout(t);
  }, [pastedHtml]);

  const handleCopyPrompt = async () => {
    if (!promptText) return;
    await copyToClipboard(promptText);
    setPromptCopied(true);
    window.setTimeout(() => setPromptCopied(false), 1800);
  };

  const handleCopyFixup = async (rep: DashboardCheckReport | null) => {
    if (!rep?.fixupPrompt) return;
    await copyToClipboard(rep.fixupPrompt);
    setFixupCopied(true);
    window.setTimeout(() => setFixupCopied(false), 1800);
  };

  const saveDashboardAndOpen = async (htmlRaw: string, assets: File[] = []) => {
    const html = extractHtmlFromLlmAnswer(htmlRaw);
    if (!html) {
      setErrorMsg('Please paste or select an HTML dashboard first.');
      return;
    }
    const cleanName = sanitizeRefName(dashName, 'main');
    if (dashboards.some((d) => d.name === cleanName) && !window.confirm(`Replace the dashboard "${cleanName}"?`)) return;
    setSaving(true);
    setErrorMsg('');
    try {
      await syncEditorCode();
      for (const af of assets) {
        await api.putDashboardAsset(af.name, af);
      }
      const res = await api.putDashboard(cleanName, html);
      const list = await api.getDashboards();
      if (list.sessionId) setSessionId(list.sessionId);
      setDashboards(list.dashboards);
      setDirty(true);
      bumpDashboardsRevision();
      setBottomTab(`dashboard:${cleanName}`);
      addConsoleLine(
        `>>> Added dashboard "${cleanName}" (${res.check.errors} error(s), ${res.check.warnings} warning(s))`,
      );
      for (const iss of res.check.issues) {
        const sev = iss.severity === 'error' ? 'ERROR' : iss.severity === 'warning' ? '[Warning]' : '[Info]';
        const loc = iss.line > 0 ? ` line ${iss.line}` : '';
        addConsoleLine(`    ${sev}${loc} ${iss.element}: ${iss.message}`);
      }
      onClose();
    } catch (err: unknown) {
      setErrorMsg(toErrMsg(err));
    } finally {
      setSaving(false);
    }
  };

  const templateHtml = useMemo(
    () =>
      generateDashboardTemplate(selectedTemplate, {
        modelName,
        variables: parsedVariables,
        diagrams: diagrams.diagrams,
        integralTable,
      }),
    [selectedTemplate, modelName, parsedVariables, diagrams.diagrams, integralTable],
  );

  const handleDownloadTemplate = () => {
    const cleanName = sanitizeRefName(dashName, 'main');
    downloadBlob(new Blob([templateHtml], { type: 'text/html;charset=utf-8' }), `${cleanName}.html`);
  };

  const handleImportFiles = async (files: File[]) => {
    const htmlFile = files.find((f) => /\.html?$/i.test(f.name));
    const assetFiles = files.filter((f) => /\.(svg|png|jpe?g|webp)$/i.test(f.name));
    if (assetFiles.length > 0) setImportAssets(assetFiles);
    if (htmlFile) {
      const txt = await htmlFile.text();
      setImportHtml(txt);
      const stem = sanitizeRefName(htmlFile.name.replace(/\.html?$/i, ''), dashName);
      setDashName(stem);
      const rep = await syncEditorCode().then(() => api.checkDashboard(txt)).catch(() => null);
      setImportCheck(rep);
    }
  };

  const renderCheckSummary = (rep: DashboardCheckReport | null) => {
    if (!rep) return null;
    return (
      <div className={`dash-check-box ${rep.ok ? 'ok' : 'has-errors'}`}>
        <div className="dash-check-header">
          {rep.ok && rep.warnings === 0 ? (
            <span className="dash-check-ok">
              <CheckCircle2 size={14} /> Check passed — no issues found
            </span>
          ) : (
            <span className="dash-check-warn">
              <AlertTriangle size={14} /> {rep.errors} error(s), {rep.warnings} warning(s), {rep.info} info
            </span>
          )}
          {rep.fixupPrompt && (
            <button
              type="button"
              className="dashboard-bar-btn"
              onClick={() => { void handleCopyFixup(rep); }}
            >
              {fixupCopied ? <Check size={12} /> : <Copy size={12} />}
              {fixupCopied ? 'Fix-up prompt copied' : 'Copy a fix-up prompt'}
            </button>
          )}
        </div>
        {rep.issues.length > 0 && (
          <ul className="dash-check-list">
            {rep.issues.slice(0, 12).map((iss, idx) => (
              <li key={idx} className={`sev-${iss.severity}`}>
                <strong>{iss.severity}</strong>
                {iss.line > 0 ? ` (line ${iss.line})` : ''} <code>{iss.element}</code>: {iss.message}
                {iss.suggestion ? <span className="dash-check-sugg"> — {iss.suggestion}</span> : null}
              </li>
            ))}
          </ul>
        )}
      </div>
    );
  };

  return (
    <div className="dash-modal-backdrop" onMouseDown={(e) => { if (e.target === e.currentTarget) onClose(); }}>
      <div className="dash-modal" role="dialog" aria-modal="true" aria-label="Add dashboard">
        <div className="dash-modal-header">
          <h2>Add dashboard</h2>
          <button type="button" className="dash-modal-close" onClick={onClose} aria-label="Close">
            <X size={16} />
          </button>
        </div>

        <div className="dash-modal-tabs">
          <button
            type="button"
            className={`dash-modal-tab${route === 'ai' ? ' active' : ''}`}
            onClick={() => setRoute('ai')}
          >
            <Sparkles size={14} /> With an AI assistant
          </button>
          <button
            type="button"
            className={`dash-modal-tab${route === 'template' ? ' active' : ''}`}
            onClick={() => setRoute('template')}
          >
            <FileCode size={14} /> From a template
          </button>
          <button
            type="button"
            className={`dash-modal-tab${route === 'import' ? ' active' : ''}`}
            onClick={() => setRoute('import')}
          >
            <Upload size={14} /> Import HTML file
          </button>
        </div>

        <div className="dash-modal-body">
          <div className="dash-field-row">
            <label htmlFor="dash-name-input">Dashboard name:</label>
            <input
              id="dash-name-input"
              type="text"
              value={dashName}
              onChange={(e) => setDashName(e.target.value)}
              placeholder="main"
            />
          </div>

          {errorMsg && <div className="dash-modal-error">{errorMsg}</div>}

          {route === 'ai' && (
            <div className="dash-route-ai">
              <div className="dash-field-col">
                <label htmlFor="dash-req-input">1. What should the dashboard show?</label>
                <textarea
                  id="dash-req-input"
                  rows={2}
                  value={userRequest}
                  onChange={(e) => setUserRequest(e.target.value)}
                  placeholder="e.g. the cycle on a schematic with T, P and h at each state, COP in big, sliders for T_ev and T_cond, and the p-h diagram"
                />
              </div>

              <div className="dash-options-row">
                <label>
                  <input type="checkbox" checked={includeCode} onChange={(e) => setIncludeCode(e.target.checked)} />
                  Include model code
                </label>
                <label>
                  <input type="checkbox" checked={includeValues} onChange={(e) => setIncludeValues(e.target.checked)} />
                  Include solved values
                </label>
              </div>

              <div className="dash-field-col">
                <div className="dash-field-header">
                  <label>2. Copy this prompt into ChatGPT, Claude, Gemini, Le Chat, or a local LLM:</label>
                  <button
                    type="button"
                    className="dashboard-bar-btn primary"
                    onClick={() => { void handleCopyPrompt(); }}
                    disabled={promptLoading || !promptText}
                  >
                    {promptCopied ? <Check size={12} /> : <Copy size={12} />}
                    {promptCopied ? 'Copied!' : 'Copy prompt'}
                  </button>
                </div>
                <textarea
                  className="dash-code-box"
                  rows={6}
                  readOnly
                  value={promptLoading ? 'Building prompt...' : promptText}
                />
              </div>

              <div className="dash-field-col">
                <label htmlFor="dash-paste-html">3. Paste or drop the HTML returned by the assistant:</label>
                <textarea
                  id="dash-paste-html"
                  className="dash-code-box"
                  rows={6}
                  value={pastedHtml}
                  onChange={(e) => setPastedHtml(e.target.value)}
                  onDragOver={(e) => e.preventDefault()}
                  onDrop={(e) => {
                    e.preventDefault();
                    const file = e.dataTransfer.files?.[0];
                    if (file) {
                      void file.text().then(setPastedHtml);
                    }
                  }}
                  placeholder="Paste the HTML (or ```html ... ``` fenced block) here..."
                />
              </div>

              {renderCheckSummary(checkReport)}

              <div className="dash-modal-footer">
                <button type="button" className="toolbar-btn" onClick={onClose}>
                  Cancel
                </button>
                <button
                  type="button"
                  className="toolbar-btn primary"
                  disabled={saving || !pastedHtml.trim()}
                  onClick={() => { void saveDashboardAndOpen(pastedHtml); }}
                >
                  {saving ? 'Saving...' : 'Save & Open'}
                </button>
              </div>
            </div>
          )}

          {route === 'template' && (
            <div className="dash-route-template">
              <div className="dash-template-grid">
                {DASHBOARD_TEMPLATES.map((tpl) => (
                  <button
                    key={tpl.id}
                    type="button"
                    className={`dash-template-card${selectedTemplate === tpl.id ? ' active' : ''}`}
                    onClick={() => setSelectedTemplate(tpl.id)}
                  >
                    <strong>{tpl.title}</strong>
                    <span>{tpl.description}</span>
                  </button>
                ))}
              </div>
              <textarea className="dash-code-box" rows={10} readOnly value={templateHtml} />
              <div className="dash-modal-footer">
                <button type="button" className="toolbar-btn" onClick={handleDownloadTemplate}>
                  <Download size={14} /> Download HTML
                </button>
                <button
                  type="button"
                  className="toolbar-btn primary"
                  disabled={saving}
                  onClick={() => { void saveDashboardAndOpen(templateHtml); }}
                >
                  {saving ? 'Adding...' : 'Add to model'}
                </button>
              </div>
            </div>
          )}

          {route === 'import' && (
            <div className="dash-route-import">
              <input
                ref={fileInputRef}
                type="file"
                multiple
                accept=".html,.htm,.svg,.png,.jpg,.jpeg,.webp"
                style={{ display: 'none' }}
                onChange={(e) => {
                  const files = Array.from(e.target.files ?? []);
                  e.target.value = '';
                  if (files.length > 0) void handleImportFiles(files);
                }}
              />
              <div
                className="dash-dropzone"
                onClick={() => fileInputRef.current?.click()}
                onDragOver={(e) => e.preventDefault()}
                onDrop={(e) => {
                  e.preventDefault();
                  const files = Array.from(e.dataTransfer.files ?? []);
                  if (files.length > 0) void handleImportFiles(files);
                }}
              >
                <Upload size={20} />
                <p>Click or drop a dashboard <code>.html</code> file (and optional images) here</p>
                {importAssets.length > 0 && (
                  <span className="dash-dropzone-meta">
                    Assets queued: {importAssets.map((f) => f.name).join(', ')}
                  </span>
                )}
              </div>

              {renderCheckSummary(importCheck)}

              <div className="dash-modal-footer">
                <button type="button" className="toolbar-btn" onClick={onClose}>
                  Cancel
                </button>
                <button
                  type="button"
                  className="toolbar-btn primary"
                  disabled={saving || !importHtml.trim()}
                  onClick={() => { void saveDashboardAndOpen(importHtml, importAssets); }}
                >
                  {saving ? 'Saving...' : 'Save & Open'}
                </button>
              </div>
            </div>
          )}
        </div>
      </div>
    </div>
  );
}

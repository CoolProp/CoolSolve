import { useState, useEffect, useCallback, useRef } from 'react';
import {
  Play, FolderOpen, Save, SaveAll, Check, RefreshCw, Bug, Sun, Moon,
  ChevronDown, ChevronUp, Square, Zap,
  Braces, Quote, FilePlus, Undo, Pencil, FileText, Library, Info,
} from 'lucide-react';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import { api } from '../api/client';
import { editorInstance, toggleBraceComment, toggleQuoteComment } from './editorUtils';
import { exportAllPlots } from '../utils/exportPlots';
import { toErrMsg } from '../utils/errors';
import { openLibraryModel, libraryModelPageUrl } from '../utils/library';
import { showSessionModel } from '../utils/sessionModel';
import { flushDiagramsPut } from '../utils/diagrams';
import { downloadBlob } from '../utils/download';
import { useFilePersistence } from '../hooks/useFilePersistence';
import {
  closeActiveSolveStream,
  runSolve,
  stopSolve,
  updateGuesses,
} from '../utils/sessionActions';
import { broadcastSessionMessage, WINDOW_ID } from '../utils/sessionChannel';
import LibraryMenu from './LibraryMenu';
import DashboardMenu from './DashboardMenu';

export default function Toolbar() {
  const solving = useModelStore((s) => s.solving);
  const addConsoleLine = useModelStore((s) => s.addConsoleLine);
  const eescode = useModelStore((s) => s.eescode);
  const modelName = useModelStore((s) => s.modelName);
  const dirty = useModelStore((s) => s.dirty);
  const libraryId = useModelStore((s) => s.libraryId);
  const setModelName = useModelStore((s) => s.setModelName);
  const setDirty = useModelStore((s) => s.setDirty);
  const canGoBack = useModelStore((s) => s.canGoBack);
  const setCanGoBack = useModelStore((s) => s.setCanGoBack);
  const clearModel = useModelStore((s) => s.clearModel);
  const lastResult = useModelStore((s) => s.lastResult);
  const tryHarderAvailable = useModelStore((s) => s.tryHarderAvailable);
  const deepSearchRunning = useModelStore((s) => s.deepSearchRunning);

  const theme = useUIStore((s) => s.theme);
  const toggleTheme = useUIStore((s) => s.toggleTheme);
  const bottomPanelOpen = useUIStore((s) => s.bottomPanelOpen);
  const toggleBottomPanel = useUIStore((s) => s.toggleBottomPanel);

  const {
    handleSave,
    handleSaveAs,
    handleOpen,
    saveStatus,
    recentlySaved,
    activeFileName,
  } = useFilePersistence();

  const [editingName, setEditingName] = useState(false);
  const [nameInput, setNameInput] = useState('');
  const nameInputRef = useRef<HTMLInputElement>(null);

  const displayName = activeFileName || modelName;

  // Update page title when active file, model name, or dirty state changes
  useEffect(() => {
    const dirtyPrefix = dirty ? '* ' : '';
    document.title = displayName ? `${dirtyPrefix}CoolSolve: ${displayName}` : `${dirtyPrefix}CoolSolve`;
  }, [displayName, dirty]);

  // Focus name input when editing starts
  useEffect(() => {
    if (editingName && nameInputRef.current) {
      nameInputRef.current.focus();
      nameInputRef.current.select();
    }
  }, [editingName]);

  // Cleanup SSE on unmount
  useEffect(() => {
    return () => {
      closeActiveSolveStream();
    };
  }, []);

  // Solve handler — delegates to shared sessionActions.ts (used by Toolbar, F2, and dashboards)
  const handleSolve = useCallback(
    async (debug = false, deepSearch = false) => {
      await runSolve(debug, deepSearch);
    },
    [],
  );

  // ================================================================
  // New — clear everything
  // ================================================================
  const handleNew = useCallback(async () => {
    try {
      await flushDiagramsPut();  // the diagrams of the model left go into the Back snapshot
      const res = await api.newModel();
      clearModel();
      broadcastSessionMessage(useModelStore.getState().sessionId, { type: 'model-changed', from: WINDOW_ID });
      // The dashboard, and the diagram and plot tabs (`kind:name`), went with the model
      useUIStore.getState().setOpenDashboard('');
      if (useUIStore.getState().bottomTab.includes(':')) useUIStore.getState().setBottomTab('console');
      setCanGoBack(res.hadContent);
      addConsoleLine('>>> New model');
    } catch (err: unknown) {
      addConsoleLine(`>>> ERROR: ${toErrMsg(err)}`);
    }
  }, [clearModel, addConsoleLine, setCanGoBack]);

  // ================================================================
  // Back — restore previous model
  // ================================================================
  const handleBack = useCallback(async () => {
    try {
      await flushDiagramsPut();
      const res = await api.goBack();
      if (res.success) {
        // The previous model with its solve result and integral trajectory
        await showSessionModel();
        setCanGoBack(false);
        addConsoleLine('>>> Restored previous model');
      }
    } catch (err: unknown) {
      addConsoleLine(`>>> ERROR: ${toErrMsg(err)}`);
    }
  }, [addConsoleLine, setCanGoBack]);

  // Stop/cancel solve
  const handleStopSolve = useCallback(async () => {
    await stopSolve();
  }, []);

  // Update guesses
  const handleUpdateGuesses = useCallback(async () => {
    await updateGuesses();
  }, []);

  // Comment toggles
  const handleBraceComment = useCallback(() => {
    toggleBraceComment(editorInstance);
  }, []);

  const handleQuoteComment = useCallback(() => {
    toggleQuoteComment(editorInstance);
  }, []);

  // Compile LaTeX report to PDF (with embedded plot images)
  const handleLatexReport = useCallback(async () => {
    try {
      addConsoleLine('>>> Exporting plots...');
      let plots: { name: string; data: string }[] = [];
      try {
        plots = await exportAllPlots();
      } catch (plotErr: unknown) {
        addConsoleLine(`    Plot export error: ${toErrMsg(plotErr)} (continuing without plots)`);
      }
      if (plots.length > 0) {
        addConsoleLine(`    Captured ${plots.length} plot(s): ${plots.map((p) => p.name).join(', ')}`);
      } else {
        addConsoleLine('    No visible plots to embed');
      }

      addConsoleLine('>>> Compiling LaTeX report to PDF...');
      const pdfBlob = await api.compileLatexReport({ plots });
      addConsoleLine(`    Received ${pdfBlob.size} bytes (type: ${pdfBlob.type})`);

      const filename = (modelName || 'model') + '_report.pdf';
      downloadBlob(pdfBlob, filename);
      addConsoleLine(`>>> PDF report downloaded: ${filename}`);
    } catch (err: unknown) {
      // If compilation fails (e.g. pdflatex not installed), offer the .tex file
      addConsoleLine(`>>> PDF compilation failed: ${toErrMsg(err)}`);
      addConsoleLine('>>> Falling back to .tex download...');
      try {
        const res = await api.getLatexReport();
        if (res.available && res.content) {
          const blob = new Blob([res.content], { type: 'application/x-tex' });
          const filename = (modelName || 'model') + '_report.tex';
          downloadBlob(blob, filename);
          addConsoleLine(`>>> LaTeX source downloaded: ${filename}`);
        } else {
          addConsoleLine('>>> No LaTeX report available');
        }
      } catch {
        addConsoleLine('>>> Could not download .tex fallback either');
      }
    }
  }, [modelName, addConsoleLine]);

  // Keyboard shortcuts
  useEffect(() => {
    const handler = (e: KeyboardEvent) => {
      const key = e.key.toLowerCase();
      if ((e.ctrlKey || e.metaKey) && e.key === 'Enter') {
        e.preventDefault();
        if (!solving) handleSolve(e.shiftKey, tryHarderAvailable && !e.shiftKey);
      } else if ((e.ctrlKey || e.metaKey) && !e.altKey && key === 's') {
        e.preventDefault();
        if (e.shiftKey) {
          void handleSaveAs();
        } else {
          void handleSave();
        }
      } else if ((e.ctrlKey || e.metaKey) && !e.shiftKey && !e.altKey && key === 'o') {
        e.preventDefault();
        void handleOpen();
      } else if ((e.ctrlKey || e.metaKey) && !e.shiftKey && !e.altKey && key === 'n') {
        e.preventDefault();
        void handleNew();
      } else if ((e.ctrlKey || e.metaKey) && !e.shiftKey && !e.altKey && key === 'g') {
        e.preventDefault();
        void handleUpdateGuesses();
      } else if (e.key === 'Escape' && solving) {
        e.preventDefault();
        void handleStopSolve();
      }
    };
    window.addEventListener('keydown', handler);
    return () => window.removeEventListener('keydown', handler);
  }, [solving, handleSolve, handleSave, handleSaveAs, handleOpen, handleNew, handleUpdateGuesses, handleStopSolve, tryHarderAvailable]);

  // EES function keys (https://fchartsoftware.com/ees/eeshelp/windows_keys.htm).
  // Only F2 is implemented; the others are listed for future work:
  //   F1 help · F2 solve · F3 solve the parametric table · F4 / F5 min/max (table)
  //   F6 / F7 uncertainty propagation (table) · F8 unit check · F9 variable info
  //   F10 formatted equations · F11 residuals · F12 find next
  // F2 does what the Solve button does (Try Harder after a failed run). It is
  // caught in the capture phase and stopped there: Monaco binds F2 to "Rename
  // Symbol" and would otherwise consume it while the editor has the focus.
  useEffect(() => {
    const handler = (e: KeyboardEvent) => {
      if (e.key !== 'F2' || e.ctrlKey || e.metaKey || e.altKey || e.shiftKey) return;
      e.preventDefault();
      e.stopPropagation();
      if (!solving && eescode.trim()) handleSolve(false, tryHarderAvailable);
    };
    window.addEventListener('keydown', handler, true);
    return () => window.removeEventListener('keydown', handler, true);
  }, [solving, eescode, handleSolve, tryHarderAvailable]);

  return (
    <div className="toolbar">
      {/* File group */}
      <div className="toolbar-group">
        <button className="toolbar-btn" onClick={handleNew} title="New model (Ctrl+N)">
          <FilePlus size={16} /> New
        </button>
        <button className="toolbar-btn" onClick={handleOpen} title="Open ZIP file (Ctrl+O)">
          <FolderOpen size={16} /> Open
        </button>
        <button
          className={`toolbar-btn${recentlySaved ? ' saved-confirm' : ''}`}
          onClick={handleSave}
          disabled={!eescode.trim() || saveStatus === 'saving'}
          title={
            activeFileName
              ? `Save to ${activeFileName} (Ctrl+S)`
              : 'Save model bundle (Ctrl+S)'
          }
        >
          {recentlySaved ? <Check size={16} /> : <Save size={16} />}
          {saveStatus === 'saving' ? 'Saving...' : recentlySaved ? 'Saved' : 'Save'}
          {dirty && !recentlySaved && <span className="unsaved-dot" aria-label="Unsaved changes" />}
        </button>
        <button
          className="toolbar-btn"
          onClick={handleSaveAs}
          disabled={!eescode.trim() || saveStatus === 'saving'}
          title="Save As new file (Ctrl+Shift+S)"
        >
          <SaveAll size={16} /> Save As
        </button>
        <button className="toolbar-btn" onClick={handleBack} disabled={!canGoBack} title="Restore previous model">
          <Undo size={16} /> Back
        </button>
      </div>

      <div className="toolbar-separator" />

      {/* Model library (verified models, by taxonomy) and model dashboards */}
      <LibraryMenu onOpen={(id) => { openLibraryModel(id); }} />
      <DashboardMenu />

      <div className="toolbar-separator" />

      {/* Solve group */}
      <div className="toolbar-group">
        <button
          className={`toolbar-btn primary${tryHarderAvailable ? ' try-harder' : ''}`}
          onClick={() => handleSolve(false, tryHarderAvailable)}
          disabled={solving || !eescode.trim()}
          title={
            solving
              ? (deepSearchRunning ? 'Trying harder...' : 'Solving...')
              : tryHarderAvailable
                ? 'Try Harder: try other methods and other starting values (F2 or Ctrl+Enter)'
                : 'Solve (F2 or Ctrl+Enter)'
          }
        >
          {solving ? <span className="spinner" /> : tryHarderAvailable ? <Zap size={16} /> : <Play size={16} />}
          {solving
            ? (deepSearchRunning ? 'Searching...' : 'Solving...')
            : tryHarderAvailable
              ? 'Try Harder'
              : 'Solve'}
        </button>
        <button
          className="toolbar-btn"
          onClick={() => handleSolve(true)}
          disabled={solving || !eescode.trim()}
          title="Debug Solve (Ctrl+Shift+Enter)"
        >
          <Bug size={16} /> Debug
        </button>
        {solving && (
          <button
            className="toolbar-btn danger"
            onClick={handleStopSolve}
            title="Stop solve (Escape)"
          >
            <Square size={16} /> Stop
          </button>
        )}
      </div>

      <div className="toolbar-separator" />

      {/* Guesses */}
      <div className="toolbar-group">
        <button className="toolbar-btn" onClick={handleUpdateGuesses} title="Update guesses (Ctrl+G)">
          <RefreshCw size={16} /> Update Guesses
        </button>
      </div>

      <div className="toolbar-separator" />

      {/* Comment toggles */}
      <div className="toolbar-group">
        <button className="toolbar-btn" onClick={handleBraceComment} title="Toggle { } comment (Ctrl+/)">
          <Braces size={16} /> {'{}'}
        </button>
        <button className="toolbar-btn" onClick={handleQuoteComment} title='Toggle &quot; &quot; comment (Ctrl+Shift+/)'>
          <Quote size={16} /> &quot;&quot;
        </button>
      </div>

      <div className="toolbar-separator" />

      {/* LaTeX report */}
      <div className="toolbar-group">
        <button
          className="toolbar-btn"
          onClick={handleLatexReport}
          disabled={!lastResult?.success || !lastResult?.latexReportAvailable}
          title={
            !lastResult?.success
              ? 'Solve a model first to generate a LaTeX report'
              : !lastResult?.latexReportAvailable
                ? 'Enable enableLatexReport in coolsolve.conf to generate LaTeX reports'
                : 'Compile and download PDF report (with plots)'
          }
        >
          <FileText size={16} /> LaTeX
        </button>
      </div>

      <div className="toolbar-separator" />

      {/* Language Reference */}
      <div className="toolbar-group">
        <a
          className="toolbar-btn"
          href="/docs/#docs%2Flanguage_reference.md"
          target="_blank"
          rel="noopener noreferrer"
          title="Open Language Reference (syntax, functions, fluids)"
        >
          <Library size={16} /> Language Reference
        </a>
      </div>

      <div className="toolbar-spacer" />

      {/* Status — active file / editable model name & dirty/saved indicators */}
      <div
        className="toolbar-status"
        title={
          activeFileName
            ? `Active file: ${activeFileName}${dirty ? ' (unsaved changes)' : ''} — Click to rename model`
            : `Click to rename model${dirty ? ' (unsaved changes)' : ''}`
        }
      >
        {editingName ? (
          <input
            ref={nameInputRef}
            className="model-name-input"
            value={nameInput}
            onChange={(e) => setNameInput(e.target.value)}
            onBlur={() => {
              const trimmed = nameInput.trim();
              if (trimmed && trimmed !== modelName) {
                setModelName(trimmed);
                setDirty(true);
                api.setModelName(trimmed).catch(() => {});
              }
              setEditingName(false);
            }}
            onKeyDown={(e) => {
              if (e.key === 'Enter') {
                (e.target as HTMLInputElement).blur();
              } else if (e.key === 'Escape') {
                setEditingName(false);
              }
            }}
          />
        ) : (
          <span
            className="model-name-display"
            onClick={() => {
              setNameInput(modelName || '');
              setEditingName(true);
            }}
          >
            <span className="model-name-text">{modelName || 'Untitled'}</span>
            {dirty && <span className="dirty-indicator" title="Unsaved changes">*</span>}
            <Pencil size={12} />
          </span>
        )}
        {recentlySaved && (
          <span className="save-toast" role="status" aria-live="polite">
            <Check size={12} /> Saved
          </span>
        )}
        {libraryId && (
          <a
            className="model-library-link"
            href={libraryModelPageUrl(libraryId)}
            target="_blank"
            rel="noopener noreferrer"
            title={`Library model ${libraryId}: description, verification, README`}
          >
            <Info size={13} />
          </a>
        )}
      </div>

      <div className="toolbar-separator" />

      {/* Theme & panels */}
      <button className="toolbar-btn" onClick={toggleTheme} title="Toggle theme">
        {theme === 'dark' ? <Sun size={16} /> : <Moon size={16} />}
      </button>
      <button className="toolbar-btn" onClick={toggleBottomPanel} title="Toggle console">
        {bottomPanelOpen ? <ChevronDown size={16} /> : <ChevronUp size={16} />}
      </button>
    </div>
  );
}

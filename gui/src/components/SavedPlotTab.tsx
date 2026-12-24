/**
 * SavedPlotTab.tsx — Bottom-panel tab displaying either a saved CoolPlot
 * diagram (`diagrams.json`) via `DiagramView`, or a saved integral/parametric
 * plot (`plots.json`) via the shared Plotly figure builder (`plots/figures.ts`).
 *
 * Redraws live after every solve; offers Rename, Duplicate, Delete, Copy name
 * (for `<cs-plot ref="...">`), and (for diagrams) Edit in Diagrams tab.
 */

import { useCallback, useMemo, useState } from 'react';
import { Copy, CopyPlus, Pencil, Trash2, Check } from 'lucide-react';
import { api } from '../api/client';
import type { DiagramViewSI, IntegralTableData } from '../api/types';
import {
  buildContourFigure,
  buildLineFigure,
  DEFAULT_DARK_PLOT_THEME,
  DEFAULT_LIGHT_PLOT_THEME,
  formatPlotNumber,
} from '../plots/figures';
import { useModelStore } from '../stores/modelStore';
import { useUIStore } from '../stores/uiStore';
import { sanitizeRefName, suggestUniqueRefName, syncDiagramsNow } from '../utils/diagrams';
import { copyToClipboard } from '../utils/includes';
import Plot from './PlotlyChart';
import DiagramView from './diagram/DiagramView';
import { sceneInput, withView } from './diagram/definition';

interface SavedPlotTabProps {
  kind: 'diagram' | 'plot';
  refName: string;
}

/** Parse CSV string into IntegralTableData (fallback when restored from ZIP). */
function parseIntegralCsv(csv: string): IntegralTableData | null {
  if (!csv || !csv.trim()) return null;
  const lines = csv.split(/\r?\n/).filter((l) => l.trim().length > 0);
  if (lines.length < 2) return null;
  const header = lines[0].split(',').map((s) => s.trim());
  if (header.length === 0) return null;
  const data: Record<string, number[]> = {};
  for (const h of header) data[h] = [];
  for (let i = 1; i < lines.length; i++) {
    const cells = lines[i].split(',');
    for (let c = 0; c < header.length; c++) {
      const v = Number((cells[c] ?? '').trim());
      data[header[c]].push(Number.isFinite(v) ? v : NaN);
    }
  }
  return {
    integrationVar: header[0],
    columns: header,
    data,
    numRows: data[header[0]].length,
    csvName: 'integral.csv',
  };
}

export default function SavedPlotTab({ kind, refName }: SavedPlotTabProps) {
  const diagrams = useModelStore((s) => s.diagrams);
  const savedPlots = useModelStore((s) => s.savedPlots);
  const lastResult = useModelStore((s) => s.lastResult);
  const integralTable = useModelStore((s) => s.integralTable);
  const integralCSV = useModelStore((s) => s.integralCSV);
  const parametricStudies = useModelStore((s) => s.parametricStudies);
  const setActiveDiagramIndex = useModelStore((s) => s.setActiveDiagramIndex);
  const setDiagramDefinitionAt = useModelStore((s) => s.setDiagramDefinitionAt);
  const saveDiagramAs = useModelStore((s) => s.saveDiagramAs);
  const renameDiagramAt = useModelStore((s) => s.renameDiagramAt);
  const deleteDiagramAt = useModelStore((s) => s.deleteDiagramAt);
  const upsertSavedPlot = useModelStore((s) => s.upsertSavedPlot);
  const removeSavedPlot = useModelStore((s) => s.removeSavedPlot);
  const addConsoleLine = useModelStore((s) => s.addConsoleLine);

  const theme = useUIStore((s) => s.theme);
  const setRightTab = useUIStore((s) => s.setRightTab);
  const setBottomTab = useUIStore((s) => s.setBottomTab);

  const [copied, setCopied] = useState(false);
  const [renaming, setRenaming] = useState<string | null>(null);

  const diagramIndex = useMemo(
    () => (kind === 'diagram' ? diagrams.diagrams.findIndex((d) => d.name === refName) : -1),
    [kind, diagrams.diagrams, refName],
  );
  const diagramDef = diagramIndex >= 0 ? diagrams.diagrams[diagramIndex] : null;
  const savedPlot = useMemo(
    () => (kind === 'plot' ? savedPlots.find((p) => p.id === refName) ?? null : null),
    [kind, savedPlots, refName],
  );

  const allRefs = useMemo(
    () => [...diagrams.diagrams.map((d) => d.name), ...savedPlots.map((p) => p.id)],
    [diagrams.diagrams, savedPlots],
  );

  const handleCopyName = useCallback(async () => {
    await copyToClipboard(refName);
    setCopied(true);
    window.setTimeout(() => setCopied(false), 1500);
  }, [refName]);

  const handleEditInDiagramsTab = useCallback(() => {
    if (diagramIndex < 0) return;
    setActiveDiagramIndex(diagramIndex);
    setRightTab('diagrams');
  }, [diagramIndex, setActiveDiagramIndex, setRightTab]);

  const handleRenameConfirm = useCallback(async () => {
    if (renaming === null) return;
    const nextName = sanitizeRefName(renaming, refName);
    setRenaming(null);
    if (!nextName || nextName === refName) return;
    // Taking another item's name would replace it (a plot) or hide it (a diagram)
    if (allRefs.some((n) => n !== refName && n.toLowerCase() === nextName.toLowerCase())) {
      addConsoleLine(`>>> ERROR: "${refName}" not renamed, the name "${nextName}" is already used`);
      setBottomTab('console');
      return;
    }

    if (kind === 'diagram' && diagramIndex >= 0) {
      renameDiagramAt(diagramIndex, nextName);
      await syncDiagramsNow();
      setBottomTab(`diagram:${nextName}`);
    } else if (kind === 'plot' && savedPlot) {
      const updated = { ...savedPlot, id: nextName, title: savedPlot.title || nextName };
      // The new one first: a failure then loses nothing
      await api.putSavedPlot(nextName, updated);
      await api.deleteSavedPlot(savedPlot.id).catch(() => {});
      removeSavedPlot(savedPlot.id);
      upsertSavedPlot(updated);
      setBottomTab(`plot:${nextName}`);
    }
  }, [renaming, refName, allRefs, kind, diagramIndex, savedPlot, renameDiagramAt, setBottomTab, removeSavedPlot, upsertSavedPlot, addConsoleLine]);

  const handleDuplicate = useCallback(async () => {
    const newName = suggestUniqueRefName(refName, allRefs);
    if (kind === 'diagram' && diagramDef) {
      saveDiagramAs(JSON.parse(JSON.stringify({ ...diagramDef, name: newName })));
      await syncDiagramsNow();
      setBottomTab(`diagram:${newName}`);
    } else if (kind === 'plot' && savedPlot) {
      const copy = { ...savedPlot, id: newName, title: `${savedPlot.title || savedPlot.id} (copy)` };
      await api.putSavedPlot(newName, copy);
      upsertSavedPlot(copy);
      setBottomTab(`plot:${newName}`);
    }
  }, [refName, allRefs, kind, diagramDef, savedPlot, saveDiagramAs, setBottomTab, upsertSavedPlot]);

  const handleDelete = useCallback(async () => {
    if (kind === 'diagram' && diagramIndex >= 0) {
      deleteDiagramAt(diagramIndex);
      await syncDiagramsNow();
      addConsoleLine(`>>> Deleted saved diagram "${refName}"`);
      setBottomTab('console');
    } else if (kind === 'plot' && savedPlot) {
      await api.deleteSavedPlot(savedPlot.id).catch(() => {});
      removeSavedPlot(savedPlot.id);
      addConsoleLine(`>>> Deleted saved plot "${refName}"`);
      setBottomTab('console');
    }
  }, [kind, diagramIndex, savedPlot, deleteDiagramAt, removeSavedPlot, refName, addConsoleLine, setBottomTab]);

  // --- Diagram view ---
  const diagramInput = useMemo(
    () => (diagramDef ? sceneInput(diagramDef, theme) : null),
    [diagramDef, theme],
  );
  const handleDiagramViewChange = useCallback(
    (view: DiagramViewSI | null) => {
      if (diagramDef && diagramIndex >= 0) {
        setDiagramDefinitionAt(diagramIndex, { ...diagramDef, spec: withView(diagramDef.spec, view) });
      }
    },
    [diagramDef, diagramIndex, setDiagramDefinitionAt],
  );

  // --- Saved Plotly figure (integral or parametric) ---
  const plotTheme = theme === 'dark' ? DEFAULT_DARK_PLOT_THEME : DEFAULT_LIGHT_PLOT_THEME;
  const resolvedIntegral = useMemo(
    () => (integralTable && integralTable.numRows > 0 ? integralTable : parseIntegralCsv(integralCSV)),
    [integralTable, integralCSV],
  );
  const latestParam = parametricStudies.length > 0 ? parametricStudies[parametricStudies.length - 1].result : null;

  const builtFigure = useMemo(() => {
    if (kind !== 'plot' || !savedPlot) return null;
    if (savedPlot.kind === 'integral') {
      if (!resolvedIntegral) return null;
      const xCol = savedPlot.x || resolvedIntegral.integrationVar;
      const yCols = savedPlot.y && savedPlot.y.length > 0 ? savedPlot.y : [];
      const xArr = resolvedIntegral.data[xCol] ?? [];
      const series = yCols
        .filter((yc) => Array.isArray(resolvedIntegral.data[yc]))
        .map((yc) => {
          const yArr = resolvedIntegral.data[yc];
          const n = Math.min(xArr.length, yArr.length);
          return { name: yc, x: xArr.slice(0, n), y: yArr.slice(0, n) };
        });
      if (series.length === 0) return null;
      return buildLineFigure(
        {
          title: savedPlot.title || savedPlot.id,
          xLabel: xCol,
          yLabel: yCols.join(', '),
          logX: savedPlot.logX,
          logY: savedPlot.logY,
          series,
        },
        plotTheme,
      );
    }

    if (savedPlot.kind === 'parametric') {
      if (!latestParam) return null;
      const dim = latestParam.sweepVariables.length;
      if (dim === 1) {
        const sweepName = savedPlot.x || latestParam.sweepVariables[0].name;
        const yCols = savedPlot.y && savedPlot.y.length > 0 ? savedPlot.y : [];
        const sorted = [...latestParam.results].sort(
          (a, b) => (a.overrides[sweepName] ?? 0) - (b.overrides[sweepName] ?? 0),
        );
        const series = yCols.map((yc) => {
          const xs: number[] = [];
          const ys: number[] = [];
          const hovertext: string[] = [];
          for (const pt of sorted) {
            if (!pt.success || !pt.variables) continue;
            const xv = pt.overrides[sweepName] ?? pt.variables[sweepName];
            const yv = pt.variables[yc];
            if (xv !== undefined && yv !== undefined) {
              xs.push(xv);
              ys.push(yv);
              hovertext.push(`${sweepName}=${formatPlotNumber(xv)}, ${yc}=${formatPlotNumber(yv)}`);
            }
          }
          return { name: yc, x: xs, y: ys, hovertext, mode: 'lines+markers' as const };
        });
        if (series.every((s) => s.x.length === 0)) return null;
        return buildLineFigure(
          {
            title: savedPlot.title || savedPlot.id,
            xLabel: sweepName,
            yLabel: yCols.join(', '),
            logX: savedPlot.logX,
            logY: savedPlot.logY,
            series,
          },
          plotTheme,
        );
      }
      if (dim === 2 && savedPlot.z) {
        const s0 = latestParam.sweepVariables[0];
        const s1 = latestParam.sweepVariables[1];
        const zMat: (number | null)[][] = s1.values.map((yv) =>
          s0.values.map((xv) => {
            const pt = latestParam.results.find(
              (r) => r.overrides[s0.name] === xv && r.overrides[s1.name] === yv,
            );
            return pt?.success && pt.variables ? (pt.variables[savedPlot.z!] ?? null) : null;
          }),
        );
        return buildContourFigure(
          {
            title: savedPlot.title || savedPlot.id,
            xLabel: s0.name,
            yLabel: s1.name,
            zLabel: savedPlot.z,
            x: s0.values,
            y: s1.values,
            z: zMat,
            kind: savedPlot.plotType === 'contour' ? 'contour' : 'heatmap',
          },
          plotTheme,
        );
      }
    }
    return null;
  }, [kind, savedPlot, resolvedIntegral, latestParam, plotTheme]);

  if (kind === 'diagram' && !diagramDef) {
    return <div className="dashboard-empty">Saved diagram &ldquo;{refName}&rdquo; not found.</div>;
  }
  if (kind === 'plot' && !savedPlot) {
    return <div className="dashboard-empty">Saved plot &ldquo;{refName}&rdquo; not found.</div>;
  }

  return (
    <div className="dashboard-tab saved-plot-tab">
      <div className="dashboard-tab-bar">
        {renaming !== null ? (
          <span className="diagram-save-inline">
            <input
              type="text"
              className="diagram-save-input"
              value={renaming}
              onChange={(e) => setRenaming(e.target.value)}
              onKeyDown={(e) => {
                if (e.key === 'Enter') { void handleRenameConfirm(); }
                else if (e.key === 'Escape') setRenaming(null);
              }}
              autoFocus
            />
            <button type="button" className="dashboard-bar-btn primary" onClick={() => { void handleRenameConfirm(); }}>
              Rename
            </button>
            <button type="button" className="dashboard-bar-btn" onClick={() => setRenaming(null)}>
              Cancel
            </button>
          </span>
        ) : (
          <span className="dashboard-tab-title">
            {kind === 'diagram' ? `${diagramDef!.name} (${diagramDef!.fluid}, ${diagramDef!.spec.diagram})` : (savedPlot!.title || savedPlot!.id)}
          </span>
        )}

        <div className="dashboard-tab-actions">
          {kind === 'diagram' && (
            <button
              type="button"
              className="dashboard-bar-btn"
              onClick={handleEditInDiagramsTab}
              title="Open this diagram in the right-panel Diagrams tab for editing"
            >
              <Pencil size={12} /> Edit in Diagrams tab
            </button>
          )}
          <button
            type="button"
            className="dashboard-bar-btn"
            onClick={() => { void handleCopyName(); }}
            title={`Copy ref name "${refName}" for <cs-plot ref="${refName}">`}
          >
            {copied ? <Check size={12} /> : <Copy size={12} />} {copied ? 'Copied' : 'Copy name'}
          </button>
          <button
            type="button"
            className="dashboard-bar-btn"
            onClick={() => setRenaming(refName)}
            title="Rename"
          >
            Rename
          </button>
          <button
            type="button"
            className="dashboard-bar-btn"
            onClick={() => { void handleDuplicate(); }}
            title="Duplicate"
          >
            <CopyPlus size={12} /> Duplicate
          </button>
          <button
            type="button"
            className="dashboard-bar-btn"
            onClick={() => { void handleDelete(); }}
            title="Delete"
          >
            <Trash2 size={12} /> Delete
          </button>
        </div>
      </div>

      {kind === 'diagram' ? (
        <div className="saved-diagram-host">
          <DiagramView
            input={diagramInput}
            revision={lastResult}
            onViewChange={handleDiagramViewChange}
          />
        </div>
      ) : builtFigure ? (
        <div className="saved-plotly-host">
          <Plot
            data={builtFigure.data as Plotly.Data[]}
            layout={builtFigure.layout as Partial<Plotly.Layout>}
            config={{ responsive: true, displaylogo: false }}
            useResizeHandler
            style={{ width: '100%', height: '100%' }}
          />
        </div>
      ) : (
        <div className="dashboard-empty">
          No {savedPlot?.kind} results yet. Run a {savedPlot?.kind === 'parametric' ? 'parametric study' : 'solve'} to draw this plot.
        </div>
      )}
    </div>
  );
}

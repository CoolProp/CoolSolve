/**
 * Shared Plotly figure builders used by IntegralTable, ParametricStudy,
 * SavedPlotTab, and the standalone/hosted dashboard runtime.
 *
 * Returns plain Plotly data/layout objects (no React or Plotly runtime
 * dependency) so the dashboard runtime can stay lightweight and share the
 * exact same figure definitions with the GUI tabs.
 */

export interface PlotThemeColors {
  fg: string;
  muted: string;
  grid: string;
  card: string;
  accent: string;
  seriesColors: string[];
  bandColor: string;
}

export const DEFAULT_LIGHT_PLOT_THEME: PlotThemeColors = {
  fg: '#0f172a',
  muted: '#64748b',
  grid: '#e2e8f0',
  card: '#ffffff',
  accent: '#2563eb',
  seriesColors: ['#2563eb', '#dc2626', '#16a34a', '#ea580c', '#9333ea', '#0891b2'],
  bandColor: 'rgba(234, 88, 12, 0.14)',
};

export const DEFAULT_DARK_PLOT_THEME: PlotThemeColors = {
  fg: '#e2e8f0',
  muted: '#94a3b8',
  grid: '#24314d',
  card: '#111a2e',
  accent: '#60a5fa',
  seriesColors: ['#60a5fa', '#f87171', '#4ade80', '#fb923c', '#c084fc', '#22d3ee'],
  bandColor: 'rgba(251, 146, 60, 0.18)',
};

export interface LineSeriesInput {
  name: string;
  x: number[];
  y: number[];
  color?: string;
  mode?: 'lines' | 'lines+markers' | 'markers';
  hovertext?: string[];
}

export interface PlotBandInput {
  x0: number;
  x1: number;
  label?: string;
}

export interface LineFigureSpec {
  title?: string;
  xLabel: string;
  yLabel: string;
  logX?: boolean;
  logY?: boolean;
  xRange?: [number, number];
  yRange?: [number, number];
  series: LineSeriesInput[];
  bands?: PlotBandInput[];
  cursor?: {
    x: number;
    y: number;
    verticalLine?: boolean;
  };
  showLegend?: boolean;
  height?: number;
}

export interface BuiltFigure {
  data: Record<string, unknown>[];
  layout: Record<string, unknown>;
  cursorTraceIndex: number;
  cursorShapeIndex: number;
}

export interface ContourFigureSpec {
  title?: string;
  xLabel: string;
  yLabel: string;
  zLabel: string;
  x: number[];
  y: number[];
  z: (number | null)[][];
  kind: 'contour' | 'heatmap';
  height?: number;
}

const themeColors = (t: PlotThemeColors): string[] =>
  [t.fg, t.muted, t.grid, t.card, t.accent, t.bandColor, ...t.seriesColors];

/** A copy of a figure with the dark theme's colors replaced by the light ones, for white paper. */
export function toLightFigure<T>(figure: T): T {
  const lightColors = themeColors(DEFAULT_LIGHT_PLOT_THEME);
  const light = new Map(themeColors(DEFAULT_DARK_PLOT_THEME).map((c, i) => [c, lightColors[i]]));
  return JSON.parse(JSON.stringify(figure), (_key, v) => light.get(v) ?? v);
}

/** Format a number cleanly for hover text and labels. */
export function formatPlotNumber(val: number): string {
  if (!Number.isFinite(val)) return '—';
  if (Number.isInteger(val) && Math.abs(val) < 1e9) return val.toString();
  if (val !== 0 && (Math.abs(val) < 0.01 || Math.abs(val) >= 1e6)) return val.toExponential(4);
  return val.toPrecision(5);
}

/** Convert a display range to Plotly's axis range (log10 exponents for log axes). */
function toPlotlyRange(range: [number, number], isLog: boolean): [number, number] | undefined {
  if (!Number.isFinite(range[0]) || !Number.isFinite(range[1])) return undefined;
  if (isLog) {
    if (range[0] <= 0 || range[1] <= 0) return undefined;
    return [Math.log10(range[0]), Math.log10(range[1])];
  }
  return range;
}

/**
 * Build a Plotly line/scatter figure for integral trajectories, 1-D parametric
 * studies, or dashboard `<cs-plot x="..." y="...">` elements.
 */
export function buildLineFigure(
  spec: LineFigureSpec,
  theme: PlotThemeColors = DEFAULT_LIGHT_PLOT_THEME,
): BuiltFigure {
  const data: Record<string, unknown>[] = [];
  const palette = theme.seriesColors.length > 0 ? theme.seriesColors : DEFAULT_LIGHT_PLOT_THEME.seriesColors;

  spec.series.forEach((s, idx) => {
    const color = s.color ?? palette[idx % palette.length];
    const mode = s.mode ?? (s.x.length <= 60 ? 'lines+markers' : 'lines');
    const trace: Record<string, unknown> = {
      x: s.x,
      y: s.y,
      type: 'scatter',
      mode,
      name: s.name,
      line: { color, width: 2 },
      marker: { color, size: 5 },
    };
    if (s.hovertext) {
      trace.text = s.hovertext;
      trace.hoverinfo = 'text';
    }
    data.push(trace);
  });

  const shapes: Record<string, unknown>[] = [];
  const annotations: Record<string, unknown>[] = [];

  for (const b of spec.bands ?? []) {
    if (!Number.isFinite(b.x0) || !Number.isFinite(b.x1)) continue;
    shapes.push({
      type: 'rect',
      xref: 'x',
      yref: 'paper',
      x0: b.x0,
      x1: b.x1,
      y0: 0,
      y1: 1,
      fillcolor: theme.bandColor,
      line: { width: 0 },
      layer: 'below',
    });
    // On a log axis, Plotly places shapes by value but annotations by log10(value)
    if (b.label && !(spec.logX && b.x0 <= 0)) {
      annotations.push({
        x: spec.logX ? Math.log10(b.x0) : b.x0,
        y: 1,
        xref: 'x',
        yref: 'paper',
        xanchor: 'left',
        yanchor: 'top',
        text: b.label,
        showarrow: false,
        font: { size: 10, color: theme.accent },
      });
    }
  }

  let cursorTraceIndex = -1;
  let cursorShapeIndex = -1;
  if (spec.cursor) {
    const valid = Number.isFinite(spec.cursor.x) && Number.isFinite(spec.cursor.y);
    cursorTraceIndex = data.length;
    data.push({
      x: valid ? [spec.cursor.x] : [],
      y: valid ? [spec.cursor.y] : [],
      type: 'scatter',
      mode: 'markers',
      name: 'current',
      showlegend: false,
      hoverinfo: 'skip',
      marker: {
        size: 10,
        color: theme.accent,
        line: { color: theme.card, width: 2 },
      },
    });
    if (spec.cursor.verticalLine) {
      cursorShapeIndex = shapes.length;
      shapes.push({
        type: 'line',
        xref: 'x',
        yref: 'paper',
        x0: valid ? spec.cursor.x : 0,
        x1: valid ? spec.cursor.x : 0,
        y0: 0,
        y1: 1,
        visible: valid,
        line: { color: theme.accent, width: 1.5, dash: 'dot' },
      });
    }
  }

  const xaxis: Record<string, unknown> = {
    title: { text: spec.xLabel, font: { size: 11, color: theme.fg } },
    type: spec.logX ? 'log' : 'linear',
    gridcolor: theme.grid,
    zerolinecolor: theme.grid,
    linecolor: theme.muted,
    tickfont: { size: 10, color: theme.muted },
  };
  if (spec.xRange) {
    const r = toPlotlyRange(spec.xRange, !!spec.logX);
    if (r) xaxis.range = r;
  }

  const yaxis: Record<string, unknown> = {
    title: { text: spec.yLabel, font: { size: 11, color: theme.fg } },
    type: spec.logY ? 'log' : 'linear',
    gridcolor: theme.grid,
    zerolinecolor: theme.grid,
    linecolor: theme.muted,
    tickfont: { size: 10, color: theme.muted },
  };
  if (spec.yRange) {
    const r = toPlotlyRange(spec.yRange, !!spec.logY);
    if (r) yaxis.range = r;
  }

  const showLegend = spec.showLegend ?? spec.series.length > 1;
  const layout: Record<string, unknown> = {
    xaxis,
    yaxis,
    margin: { t: spec.title ? 34 : 18, r: 16, b: 46, l: 58 },
    paper_bgcolor: 'transparent',
    plot_bgcolor: 'transparent',
    font: { family: 'system-ui, sans-serif', size: 11, color: theme.fg },
    hovermode: 'closest',
    showlegend: showLegend,
    legend: { orientation: 'h', y: 1.08, x: 1, xanchor: 'right', font: { size: 10 } },
    shapes,
    annotations,
  };
  if (spec.title) {
    layout.title = { text: spec.title, x: 0.02, xanchor: 'left', font: { size: 12, color: theme.fg } };
  }
  if (spec.height) {
    layout.height = spec.height;
  }

  return { data, layout, cursorTraceIndex, cursorShapeIndex };
}

/**
 * Build a 2-D contour or heatmap Plotly figure for 2-D parametric studies.
 */
export function buildContourFigure(
  spec: ContourFigureSpec,
  theme: PlotThemeColors = DEFAULT_LIGHT_PLOT_THEME,
): BuiltFigure {
  const trace: Record<string, unknown> = {
    x: spec.x,
    y: spec.y,
    z: spec.z,
    type: spec.kind,
    colorscale: 'Viridis',
    colorbar: { title: { text: spec.zLabel, font: { size: 11, color: theme.fg } }, tickfont: { color: theme.muted } },
  };
  const layout: Record<string, unknown> = {
    xaxis: { title: { text: spec.xLabel, font: { size: 11, color: theme.fg } }, tickfont: { color: theme.muted } },
    yaxis: { title: { text: spec.yLabel, font: { size: 11, color: theme.fg } }, tickfont: { color: theme.muted } },
    margin: { t: spec.title ? 34 : 20, r: 24, b: 48, l: 58 },
    paper_bgcolor: 'transparent',
    plot_bgcolor: 'transparent',
    font: { family: 'system-ui, sans-serif', size: 11, color: theme.fg },
  };
  if (spec.title) {
    layout.title = { text: spec.title, x: 0.02, xanchor: 'left', font: { size: 12, color: theme.fg } };
  }
  if (spec.height) {
    layout.height = spec.height;
  }
  return { data: [trace], layout, cursorTraceIndex: -1, cursorShapeIndex: -1 };
}

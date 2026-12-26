/**
 * `<cs-plot>`: CoolPlot thermodynamic diagrams (server-drawn SVG) and
 * Plotly interactive charts (integral trajectories, parametric sweeps, saved plots),
 * with a lightweight SVG fallback when offline without inlined Plotly.
 */

import {
  buildContourFigure,
  buildLineFigure,
  DEFAULT_DARK_PLOT_THEME,
  DEFAULT_LIGHT_PLOT_THEME,
  type PlotBandInput,
  type PlotThemeColors,
} from '../plots/figures';
import { compileExpression, splitList } from './expr';
import type { DiagramAxisMapping, DiagramPlotData, RuntimeEnv, SavedPlotData } from './types';
import { prettyUnit, unitScale } from './units';

const SVG_NS = 'http://www.w3.org/2000/svg';
const PLOTLY_CDN_URL = 'https://cdn.plot.ly/plotly-cartesian-3.4.0.min.js';

interface PlotlyGlobal {
  react: (el: HTMLElement, data: unknown[], layout: unknown, config?: unknown) => Promise<void>;
  restyle: (el: HTMLElement, update: Record<string, unknown>, traces: number[]) => Promise<void>;
  relayout: (el: HTMLElement, update: Record<string, unknown>) => Promise<void>;
  Plots?: { resize: (el: HTMLElement) => void };
}

declare global {
  interface Window {
    Plotly?: PlotlyGlobal;
  }
}

let plotCounter = 0;
let plotlyLoadPromise: Promise<PlotlyGlobal | null> | null = null;

/** Lazily obtain `window.Plotly` (already inlined, local `./plotly.js` in GUI, or pinned CDN). */
function ensurePlotly(hosted: boolean): Promise<PlotlyGlobal | null> {
  if (window.Plotly) return Promise.resolve(window.Plotly);
  if (plotlyLoadPromise) return plotlyLoadPromise;

  plotlyLoadPromise = new Promise<PlotlyGlobal | null>((resolve) => {
    const script = document.createElement('script');
    script.async = true;
    script.src = hosted ? 'plotly.js' : PLOTLY_CDN_URL;
    script.onload = () => resolve(window.Plotly ?? null);
    script.onerror = () => resolve(null);
    document.head.appendChild(script);
  });
  return plotlyLoadPromise;
}

function isDarkTheme(): boolean {
  const explicit = document.documentElement.dataset.theme;
  if (explicit === 'dark') return true;
  if (explicit === 'light') return false;
  return typeof window.matchMedia === 'function' && window.matchMedia('(prefers-color-scheme: dark)').matches;
}

function readPlotTheme(): PlotThemeColors {
  const base = isDarkTheme() ? DEFAULT_DARK_PLOT_THEME : DEFAULT_LIGHT_PLOT_THEME;
  const cs = getComputedStyle(document.documentElement);
  const pick = (varName: string, fallback: string) => cs.getPropertyValue(varName).trim() || fallback;
  return {
    fg: pick('--cs-fg', base.fg),
    muted: pick('--cs-muted', base.muted),
    grid: pick('--cs-line', base.grid),
    card: pick('--cs-card', base.card),
    accent: pick('--cs-accent', base.accent),
    seriesColors: [
      pick('--cs-s0', base.seriesColors[0]),
      pick('--cs-s1', base.seriesColors[1]),
      pick('--cs-s2', base.seriesColors[2]),
      pick('--cs-cycle', base.seriesColors[3]),
      ...base.seriesColors.slice(4),
    ],
    bandColor: base.bandColor,
  };
}

function axisLabel(name: string, unit: string): string {
  const pu = prettyUnit(unit);
  return pu ? `${name} [${pu}]` : name;
}

// ------------------------------------------------------------------ diagrams

interface DiagramFrame {
  xKey: string;
  yKey: string;
  at: (xv: number, yv: number) => [number, number] | null;
}

/** Map CoolSolve model values to the viewBox of a CoolPlot SVG via `axes` + `rect.cp-background`. */
export function diagramFrame(
  svg: SVGSVGElement,
  axes: { x?: DiagramAxisMapping; y?: DiagramAxisMapping },
): DiagramFrame | null {
  const bg = svg.querySelector('rect.cp-background');
  const parseLimits = (attr: string) =>
    (svg.getAttribute(attr) ?? '').trim().split(/\s+/).map(Number);
  const [x0, x1] = parseLimits('data-x-limits');
  const [y0, y1] = parseLimits('data-y-limits');
  if (!bg || ![x0, x1, y0, y1].every(Number.isFinite)) return null;

  const bx = +(bg.getAttribute('x') ?? 0);
  const by = +(bg.getAttribute('y') ?? 0);
  const bw = +(bg.getAttribute('width') ?? 0);
  const bh = +(bg.getAttribute('height') ?? 0);
  const logx = svg.getAttribute('data-x-log') === '1';
  const logy = svg.getAttribute('data-y-log') === '1';
  const ax = axes.x ?? { key: '' };
  const ay = axes.y ?? { key: '' };
  const frac = (d: number, lo: number, hi: number, log: boolean) =>
    log ? Math.log(d / lo) / Math.log(hi / lo) : (d - lo) / (hi - lo);

  return {
    xKey: ax.key ?? '',
    yKey: ay.key ?? '',
    at(xv: number, yv: number): [number, number] | null {
      if (!Number.isFinite(xv) || !Number.isFinite(yv)) return null;
      const dx = xv * (ax.scale ?? 1) + (ax.offset ?? 0);
      const dy = yv * (ay.scale ?? 1) + (ay.offset ?? 0);
      if ((logx && dx <= 0) || (logy && dy <= 0)) return null;
      const fx = frac(dx, x0, x1, logx);
      const fy = frac(dy, y0, y1, logy);
      return Number.isFinite(fx) && Number.isFinite(fy) ? [bx + bw * fx, by + bh * (1 - fy)] : null;
    },
  };
}

function renderDiagramInto(el: HTMLElement, ref: string, p: DiagramPlotData, env: RuntimeEnv): () => void {
  const id = `cs-d${++plotCounter}`;
  const title = el.getAttribute('title') || p.title || '';
  const rawSvg = isDarkTheme() && p.svgDark ? p.svgDark : p.svg;
  const prefixed = rawSvg
    .replace(/\bid="([^"]+)"/g, `id="${id}-$1"`)
    .replace(/url\(#([^)]+)\)/g, `url(#${id}-$1)`);

  el.innerHTML = (title ? `<div class="cs-diagram-title">${escapeHtml(title)}</div>` : '') + prefixed;
  const svg = el.querySelector('svg');
  if (!svg) {
    env.addProblem(`<cs-plot ref="${ref}">: invalid diagram SVG`);
    return () => {};
  }
  svg.removeAttribute('width');
  svg.removeAttribute('height');
  svg.classList.add('cs-diagram');

  const frame = diagramFrame(svg, p.axes ?? {});
  if (!frame) {
    env.addProblem(`<cs-plot ref="${ref}">: the chart has no plot area or axis limits`);
    return () => {};
  }

  const overlay = document.createElementNS(SVG_NS, 'g');
  overlay.setAttribute('class', 'cs-diagram-overlay');
  svg.appendChild(overlay);

  // State hover tooltips, on CoolPlot's own markers and on those of the parametric overlay
  const stateCircles: { circle: SVGCircleElement; title: SVGTitleElement; vars: Record<string, string>; head: string }[] =
    [];
  for (const s of p.states ?? []) {
    const c = document.createElementNS(SVG_NS, 'circle');
    c.setAttribute('r', '9');
    c.setAttribute('class', 'cs-diagram-state');
    const titleEl = document.createElementNS(SVG_NS, 'title');
    c.appendChild(titleEl);
    overlay.appendChild(c);
    stateCircles.push({ circle: c, title: titleEl, vars: s.vars, head: `State ${s.label || s.number}` });
  }
  const placeStates = () => {
    for (const { circle, title: tip, vars, head } of stateCircles) {
      const xVar = vars[frame.xKey];
      const yVar = vars[frame.yKey];
      const at = xVar && yVar ? frame.at(env.value(xVar), env.value(yVar)) : null;
      circle.style.display = at ? '' : 'none';
      if (!at) continue;
      circle.setAttribute('cx', String(at[0]));
      circle.setAttribute('cy', String(at[1]));
      const lines = Object.values(vars).map((n) => {
        const u = prettyUnit(env.unitsOf(n));
        return `${n} = ${env.format(env.value(n))}${u ? ` ${u}` : ''}`;
      });
      tip.textContent = [head, ...lines].join('\n');
    }
  };

  // Optional diagram cursor: cursor="h_x, P_x" (tracks player on a CoolPlot diagram)
  let cursorDot: SVGCircleElement | null = null;
  let cursorVars: [string, string] | null = null;
  const cursorAttr = el.getAttribute('cursor');
  if (cursorAttr) {
    const parts = splitList(cursorAttr).filter(Boolean);
    if (parts.length === 2) {
      cursorVars = [parts[0], parts[1]];
      for (const n of cursorVars) {
        if (!env.known(n)) env.addProblem(`<cs-plot ref="${ref}" cursor>: unknown variable "${n}"`);
      }
      cursorDot = document.createElementNS(SVG_NS, 'circle');
      cursorDot.setAttribute('r', '6');
      cursorDot.setAttribute('class', 'cs-diagram-cursor');
      cursorDot.style.display = 'none';
      overlay.appendChild(cursorDot);
    }
  }

  // Optional parametric player overlay: draw the current run's cycle over the fluid lines
  const paramGroup = document.createElementNS(SVG_NS, 'g');
  paramGroup.setAttribute('class', 'cs-diagram-param-cycle');
  overlay.appendChild(paramGroup);

  return () => {
    placeStates();
    if (cursorDot && cursorVars) {
      const at = frame.at(env.value(cursorVars[0]), env.value(cursorVars[1]));
      if (at) {
        cursorDot.style.display = '';
        cursorDot.setAttribute('cx', String(at[0]));
        cursorDot.setAttribute('cy', String(at[1]));
      } else {
        cursorDot.style.display = 'none';
      }
    }

    const paramRun = env.getPlayerSource() === 'parametric' ? env.getParametricRun() : null;
    const serverCycleItems = svg.querySelectorAll('[data-item^="cycle/"]');
    if (paramRun && p.states && p.states.length > 0) {
      serverCycleItems.forEach((n) => ((n as SVGElement).style.display = 'none'));
      // Group states by cycle and sort by state number so multi-cycle overlays stay clean
      const byCycle = new Map<string, NonNullable<DiagramPlotData['states']>>();
      for (const s of p.states) {
        const ck = String(s.cycle ?? 0);
        const arr = byCycle.get(ck) ?? [];
        arr.push(s);
        byCycle.set(ck, arr);
      }
      let markup = '';
      for (const states of byCycle.values()) {
        states.sort((a, b) => a.number - b.number);
        const pts: [number, number][] = [];
        for (const s of states) {
          const xVar = s.vars[frame.xKey];
          const yVar = s.vars[frame.yKey];
          if (!xVar || !yVar) continue;
          const at = frame.at(env.value(xVar), env.value(yVar));
          if (!at) continue;
          pts.push(at);
          markup += `<circle cx="${at[0].toFixed(2)}" cy="${at[1].toFixed(2)}" r="4.5" class="cs-diagram-param-pt"/>`;
        }
        if (pts.length >= 2) {
          const d =
            pts.map((pt, i) => `${i === 0 ? 'M' : 'L'}${pt[0].toFixed(2)} ${pt[1].toFixed(2)}`).join(' ') + ' Z';
          markup = `<path d="${d}" class="cs-diagram-param-path"/>` + markup;
        }
      }
      paramGroup.innerHTML = markup;
    } else {
      serverCycleItems.forEach((n) => ((n as SVGElement).style.display = ''));
      if (paramGroup.childNodes.length > 0) paramGroup.innerHTML = '';
    }
  };
}

// ------------------------------------------------ lightweight SVG fallback

const PW = 520;
const PH = 300;
const M = { l: 58, r: 14, t: 26, b: 42 };

function niceTicks(lo: number, hi: number, log: boolean): number[] {
  if (!Number.isFinite(lo) || !Number.isFinite(hi) || hi <= lo) return [];
  if (log) {
    const out: number[] = [];
    for (let e = Math.floor(Math.log10(lo)); e <= Math.ceil(Math.log10(hi)); e++) {
      for (const m of Math.log10(hi / lo) < 2.5 ? [1, 2, 5] : [1]) {
        const v = m * Math.pow(10, e);
        if (v >= lo * 0.999 && v <= hi * 1.001) out.push(v);
      }
    }
    return out;
  }
  const raw = (hi - lo) / 5;
  const p = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = ([1, 2, 2.5, 5, 10].map((m) => m * p).find((s) => s >= raw) ?? raw) || 1;
  const out: number[] = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) {
    out.push(+v.toPrecision(12));
  }
  return out;
}

function extent(arrs: number[][], log: boolean): [number, number] {
  let lo = Infinity;
  let hi = -Infinity;
  for (const a of arrs) {
    for (const v of a) {
      if (Number.isFinite(v) && (!log || v > 0)) {
        if (v < lo) lo = v;
        if (v > hi) hi = v;
      }
    }
  }
  if (!Number.isFinite(lo) || !Number.isFinite(hi)) return log ? [1, 10] : [0, 1];
  if (log) return [lo / 1.15, hi * 1.15];
  const pad = (hi - lo) * 0.05 || 1;
  return [lo - pad, hi + pad];
}

interface ResolvedSeriesPlot {
  title: string;
  xlabel: string;
  ylabel: string;
  logx: boolean;
  logy: boolean;
  xRange?: [number, number];
  yRange?: [number, number];
  xscale: number;
  yscale: number;
  series: { name: string; x: number[]; y: number[]; cls: string }[];
  bands: PlotBandInput[];
  cursor: { x: string; y: string; vertical: boolean } | null;
}

function renderSvgFallback(
  el: HTMLElement,
  spec: ResolvedSeriesPlot,
  env: RuntimeEnv,
): () => void {
  el.innerHTML = '';
  const svg = document.createElementNS(SVG_NS, 'svg');
  svg.setAttribute('viewBox', `0 0 ${PW} ${PH}`);
  svg.setAttribute('class', 'cs-plot-svg');
  el.appendChild(svg);

  const xs = spec.series.map((s) => s.x);
  const ys = spec.series.map((s) => s.y);
  const [x0, x1] = spec.xRange ?? extent(xs, spec.logx);
  const [y0, y1] = spec.yRange ?? extent(ys, spec.logy);
  const clipId = `cs-clip-${++plotCounter}`;

  const fx = (v: number) =>
    M.l + (PW - M.l - M.r) * (spec.logx ? Math.log(v / x0) / Math.log(x1 / x0) : (v - x0) / (x1 - x0));
  const fy = (v: number) =>
    PH - M.b - (PH - M.t - M.b) * (spec.logy ? Math.log(v / y0) / Math.log(y1 / y0) : (v - y0) / (y1 - y0));

  let g = `<text class="cs-plot-title" x="${M.l}" y="16">${escapeHtml(spec.title)}</text>`;
  for (const band of spec.bands) {
    if (!Number.isFinite(band.x0) || !Number.isFinite(band.x1)) continue;
    const bx0 = fx(band.x0);
    const bx1 = fx(band.x1);
    g +=
      `<rect class="cs-plot-band" x="${Math.min(bx0, bx1)}" y="${M.t}" width="${Math.abs(bx1 - bx0)}" height="${PH - M.t - M.b}"/>` +
      `<text class="cs-plot-bandlabel" x="${Math.min(bx0, bx1) + 3}" y="${M.t + 11}">${escapeHtml(band.label ?? '')}</text>`;
  }
  for (const v of niceTicks(x0, x1, spec.logx)) {
    g +=
      `<line class="cs-grid" x1="${fx(v)}" x2="${fx(v)}" y1="${M.t}" y2="${PH - M.b}"/>` +
      `<text class="cs-tick" x="${fx(v)}" y="${PH - M.b + 14}" text-anchor="middle">${env.format(v)}</text>`;
  }
  for (const v of niceTicks(y0, y1, spec.logy)) {
    g +=
      `<line class="cs-grid" x1="${M.l}" x2="${PW - M.r}" y1="${fy(v)}" y2="${fy(v)}"/>` +
      `<text class="cs-tick" x="${M.l - 5}" y="${fy(v) + 4}" text-anchor="end">${env.format(v)}</text>`;
  }
  g +=
    `<rect class="cs-frame" x="${M.l}" y="${M.t}" width="${PW - M.l - M.r}" height="${PH - M.t - M.b}"/>` +
    `<text class="cs-axis" x="${(M.l + PW - M.r) / 2}" y="${PH - 6}" text-anchor="middle">${escapeHtml(spec.xlabel)}</text>` +
    `<text class="cs-axis" transform="rotate(-90)" x="${-(M.t + PH - M.b) / 2}" y="14" text-anchor="middle">${escapeHtml(spec.ylabel)}</text>` +
    `<clipPath id="${clipId}"><rect x="${M.l}" y="${M.t}" width="${PW - M.l - M.r}" height="${PH - M.t - M.b}"/></clipPath>` +
    `<g clip-path="url(#${clipId})">`;

  for (const s of spec.series) {
    let d = '';
    let pen = false;
    s.x.forEach((xv, j) => {
      const yv = s.y[j];
      const ok = Number.isFinite(xv) && Number.isFinite(yv) && (!spec.logx || xv > 0) && (!spec.logy || yv > 0);
      if (ok) d += `${pen ? 'L' : 'M'}${fx(xv).toFixed(1)} ${fy(yv).toFixed(1)}`;
      pen = ok;
    });
    g += `<path class="cs-series ${s.cls}" d="${d}"/>`;
  }
  g += '</g><g class="cs-cursor"><line class="cs-cursor-line"/><circle r="5"/></g>';
  svg.innerHTML = g;

  const cur = svg.querySelector('.cs-cursor') as SVGGElement | null;
  if (!spec.cursor || !cur) {
    cur?.remove();
    return () => {};
  }
  const line = cur.querySelector('line')!;
  const dot = cur.querySelector('circle')!;
  return () => {
    const xv = env.value(spec.cursor!.x) * spec.xscale;
    const yv = env.value(spec.cursor!.y) * spec.yscale;
    if (!Number.isFinite(xv) || !Number.isFinite(yv) || (spec.logx && xv <= 0) || (spec.logy && yv <= 0)) {
      cur.style.display = 'none';
      return;
    }
    cur.style.display = '';
    dot.setAttribute('cx', String(fx(xv)));
    dot.setAttribute('cy', String(fy(yv)));
    if (spec.cursor!.vertical) {
      line.setAttribute('x1', String(fx(xv)));
      line.setAttribute('x2', String(fx(xv)));
      line.setAttribute('y1', String(M.t));
      line.setAttribute('y2', String(PH - M.b));
    }
  };
}

// ------------------------------------------------ Plotly interactive chart

/**
 * The chart container of `el`, kept across data updates: `Plotly.react` then updates the chart in
 * place (a new one each time leaks the old, and loses the user's zoom).
 */
function plotlyHost(el: HTMLElement): HTMLElement {
  let host = el.querySelector<HTMLElement>(':scope > .cs-plotly-host');
  if (!host) {
    el.innerHTML = '';
    host = document.createElement('div');
    host.className = 'cs-plotly-host';
    el.appendChild(host);
  }
  return host;
}

/** The toolbar of a chart shows on hover; without a mouse Plotly would leave it over the legend. */
const plotConfig = () => ({
  responsive: true,
  displaylogo: false,
  displayModeBar: window.matchMedia('(hover: hover)').matches ? ('hover' as const) : false,
});

function renderPlotlyLine(
  el: HTMLElement,
  plotly: PlotlyGlobal,
  spec: ResolvedSeriesPlot,
  env: RuntimeEnv,
): () => void {
  const host = plotlyHost(el);
  const initX = spec.cursor ? env.value(spec.cursor.x) * spec.xscale : NaN;
  const initY = spec.cursor ? env.value(spec.cursor.y) * spec.yscale : NaN;

  const built = buildLineFigure(
    {
      title: spec.title || undefined,
      xLabel: spec.xlabel,
      yLabel: spec.ylabel,
      logX: spec.logx,
      logY: spec.logy,
      xRange: spec.xRange,
      yRange: spec.yRange,
      series: spec.series.map((s) => ({ name: s.name, x: s.x, y: s.y })),
      bands: spec.bands,
      cursor: spec.cursor ? { x: initX, y: initY, verticalLine: spec.cursor.vertical } : undefined,
      height: +(el.getAttribute('height') ?? 0) || 260,
    },
    readPlotTheme(),
  );

  void plotly.react(host, built.data, { ...built.layout, uirevision: 'keep' }, {
    ...plotConfig(),
    modeBarButtonsToRemove: ['lasso2d', 'select2d'],
  });

  if (!spec.cursor || built.cursorTraceIndex < 0) return () => {};

  let lastX = initX;
  let lastY = initY;
  let rafPending = false;
  return () => {
    const xv = env.value(spec.cursor!.x) * spec.xscale;
    const yv = env.value(spec.cursor!.y) * spec.yscale;
    if (xv === lastX && yv === lastY) return;
    lastX = xv;
    lastY = yv;
    if (rafPending) return;
    rafPending = true;
    requestAnimationFrame(() => {
      rafPending = false;
      const ok = Number.isFinite(lastX) && Number.isFinite(lastY) && (!spec.logx || lastX > 0) && (!spec.logy || lastY > 0);
      void plotly.restyle(host, { x: [ok ? [lastX] : []], y: [ok ? [lastY] : []] }, [built.cursorTraceIndex]);
      if (built.cursorShapeIndex >= 0) {
        const prefix = `shapes[${built.cursorShapeIndex}]`;
        void plotly.relayout(host, {
          [`${prefix}.x0`]: ok ? lastX : 0,
          [`${prefix}.x1`]: ok ? lastX : 0,
          [`${prefix}.visible`]: ok,
        });
      }
    });
  };
}

function renderPlotlyContour(
  el: HTMLElement,
  plotly: PlotlyGlobal,
  p: SavedPlotData,
  env: RuntimeEnv,
): void {
  const data = env.getData();
  const param = data?.parametric;
  if (!param || param.sweep.length < 2 || !p.z) {
    env.addProblem(`<cs-plot ref="${el.getAttribute('ref')}">: no 2-D parametric study data available`);
    return;
  }
  const s0 = param.sweep[0];
  const s1 = param.sweep[1];
  const xSet = [...new Set(param.runs.map((r) => r[s0]).filter(Number.isFinite))].sort((a, b) => a - b);
  const ySet = [...new Set(param.runs.map((r) => r[s1]).filter(Number.isFinite))].sort((a, b) => a - b);
  const zMat: (number | null)[][] = ySet.map((yv) =>
    xSet.map((xv) => {
      const run = param.runs.find((r) => r[s0] === xv && r[s1] === yv);
      return run && Number.isFinite(run[p.z!]) ? run[p.z!] : null;
    }),
  );

  const host = plotlyHost(el);
  const built = buildContourFigure(
    {
      title: el.getAttribute('title') || p.title || `${p.z} vs (${s0}, ${s1})`,
      xLabel: axisLabel(s0, env.unitsOf(s0)),
      yLabel: axisLabel(s1, env.unitsOf(s1)),
      zLabel: axisLabel(p.z, env.unitsOf(p.z)),
      x: xSet,
      y: ySet,
      z: zMat,
      kind: p.plotType === 'contour' ? 'contour' : 'heatmap',
      height: +(el.getAttribute('height') ?? 0) || 280,
    },
    readPlotTheme(),
  );

  void plotly.react(host, built.data, { ...built.layout, uirevision: 'keep' }, plotConfig());
}

// ------------------------------------------------ series resolution helpers

function parseRangeAttr(el: HTMLElement, attr: string, env: RuntimeEnv): [number, number] | undefined {
  const raw = el.getAttribute(attr);
  if (!raw) return undefined;
  const parts = raw.split(/[,;]/).map((s) => (s.trim() ? Number(s) : NaN));
  if (parts.length === 2 && parts.every(Number.isFinite)) return [parts[0], parts[1]];
  env.addProblem(`<cs-plot> ${attr}="${raw}": expected "lo, hi"`);
  return undefined;
}

function resolveColumnsPlot(
  el: HTMLElement,
  env: RuntimeEnv,
  saved?: SavedPlotData,
): ResolvedSeriesPlot | null {
  const data = env.getData();
  const source = saved?.kind ?? (el.getAttribute('source') === 'parametric' ? 'parametric' : 'integral');
  let xname = '';
  const ynames = saved?.y?.length ? saved.y : splitList(el.getAttribute('y') ?? '').filter(Boolean);
  let getSeries: (col: string) => number[] | null;
  // Before the first solve, having no results yet is not a problem of the page
  const noResults = (what: string) => {
    if (env.currentStatus().state !== 'unsolved') env.addProblem(`<cs-plot>: the model has no ${what}`);
    return null;
  };

  if (source === 'parametric') {
    const param = data?.parametric;
    if (!param || param.runs.length === 0) return noResults('parametric study results');
    xname = saved?.x || el.getAttribute('x') || param.sweep[0] || '';
    const findKey = (name: string) => {
      const lc = name.toLowerCase();
      return Object.keys(param.runs[0] ?? {}).find((k) => k.toLowerCase() === lc);
    };
    getSeries = (col) => {
      const k = findKey(col);
      return k ? param.runs.map((r) => r[k]) : null;
    };
  } else {
    if (!data?.integral) return noResults('integral table');
    xname = saved?.x || el.getAttribute('x') || data.integral.var;
    // An input is constant during the integration: a horizontal line
    const rows = data.integral.columns[data.integral.var]?.length ?? 0;
    getSeries = (col) => {
      const rec = env.getVar(col);
      return env.getColumn(col) ?? (rec?.input && typeof rec.value === 'number' ? Array<number>(rows).fill(rec.value) : null);
    };
  }

  if (!xname || ynames.length === 0) {
    env.addProblem('<cs-plot>: missing x or y column attribute');
    return null;
  }

  const xRaw = getSeries(xname);
  if (!xRaw) {
    env.addProblem(`<cs-plot>: "${xname}" is not a column of the ${source} table`);
    return null;
  }
  const yRaws: number[][] = [];
  for (const yn of ynames) {
    const arr = getSeries(yn);
    if (!arr) {
      env.addProblem(`<cs-plot>: "${yn}" is not a column of the ${source} table`);
      return null;
    }
    yRaws.push(arr);
  }

  const xu = el.getAttribute('x-unit') ?? saved?.xUnit;
  const yu = el.getAttribute('y-unit') ?? saved?.yUnit;
  const x = unitScale(env.unitsOf(xname), xu, xname, env.addProblem);
  const xscale = x.scale;
  const ys = ynames.map((n) => unitScale(env.unitsOf(n), yu, n, env.addProblem));
  const sameUnit = ys.every((y) => y.unit === ys[0].unit);

  const series = ynames.map((n, j) => ({
    name: n,
    x: xRaw.map((v) => v * xscale),
    y: yRaws[j].map((v) => v * ys[j].scale),
    cls: `cs-s${j}`,
  }));

  const bands: PlotBandInput[] = [];
  const bandAttr = el.getAttribute('band-x');
  if (bandAttr) {
    const parts = bandAttr.split(';').map((s) => s.trim());
    if (parts.length === 2) {
      try {
        const a = compileExpression(parts[0]);
        const b = compileExpression(parts[1]);
        for (const n of [...a.names, ...b.names]) {
          if (!env.known(n)) env.addProblem(`band-x: unknown variable "${n}"`);
        }
        bands.push({
          x0: a.fn(env.value) * xscale,
          x1: b.fn(env.value) * xscale,
          label: el.getAttribute('band-label') ?? '',
        });
      } catch (e) {
        env.addProblem(`band-x: ${(e as Error).message}`);
      }
    }
  }

  const hasCursor = el.hasAttribute('cursor');
  const indepVar = source === 'integral' ? env.getIntegralVar() : (data?.parametric?.sweep[0]?.toLowerCase() ?? null);
  return {
    title: el.getAttribute('title') || saved?.title || '',
    xlabel: axisLabel(xname, x.unit),
    // The legend names the curves of a plot with several
    ylabel: sameUnit
      ? (ynames.length > 1 && prettyUnit(ys[0].unit)) || axisLabel(ynames.join(', '), ys[0].unit)
      : ynames.map((n, j) => axisLabel(n, ys[j].unit)).join(', '),
    logx: el.hasAttribute('log-x') || !!saved?.logX,
    logy: el.hasAttribute('log-y') || !!saved?.logY,
    xRange: parseRangeAttr(el, 'x-range', env),
    yRange: parseRangeAttr(el, 'y-range', env),
    xscale,
    yscale: ys[0].scale,
    series,
    bands,
    cursor: hasCursor ? { x: xname, y: ynames[0], vertical: xname.toLowerCase() === indepVar } : null,
  };
}

function escapeHtml(s: string): string {
  return s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
}

/** Initialize a `<cs-plot>` element and wire both data updates and frame updates. */
export function setupPlot(el: HTMLElement, env: RuntimeEnv): void {
  let frameUpdater: () => void = () => {};
  let renderGeneration = 0;

  const rebuild = () => {
    const gen = ++renderGeneration;
    frameUpdater = () => {};
    const data = env.getData();
    if (!data) return;

    const ref = el.getAttribute('ref');
    if (ref) {
      const p = data.plots?.[ref];
      if (!p) {
        env.addProblem(`<cs-plot ref="${ref}">: no saved plot or diagram of that name`);
        return;
      }
      if (p.kind === 'diagram') {
        frameUpdater = renderDiagramInto(el, ref, p, env);
        frameUpdater();
        return;
      }
      // Saved parametric 2-D contour/heatmap
      if (p.kind === 'parametric' && (p.plotType === 'contour' || p.plotType === 'heatmap')) {
        void ensurePlotly(env.isHosted()).then((plotly) => {
          if (gen !== renderGeneration) return;
          if (plotly) renderPlotlyContour(el, plotly, p, env);
          else env.addProblem(`<cs-plot ref="${ref}">: Plotly is required for 2-D contour plots`);
        });
        return;
      }
      // Saved 1-D integral or parametric line plot
      const spec = resolveColumnsPlot(el, env, p);
      if (!spec) return;
      renderSeriesWithPlotlyOrSvg(el, spec, env, gen, () => gen === renderGeneration, (u) => {
        frameUpdater = u;
        u();
      });
      return;
    }

    // Inline `<cs-plot x="..." y="...">`
    const spec = resolveColumnsPlot(el, env);
    if (!spec) return;
    renderSeriesWithPlotlyOrSvg(el, spec, env, gen, () => gen === renderGeneration, (u) => {
      frameUpdater = u;
      u();
    });
  };

  rebuild();
  env.addUpdater(() => frameUpdater());
  env.addDataListener(rebuild);
}

function renderSeriesWithPlotlyOrSvg(
  el: HTMLElement,
  spec: ResolvedSeriesPlot,
  env: RuntimeEnv,
  _gen: number,
  isCurrent: () => boolean,
  setUpdater: (u: () => void) => void,
): void {
  if (window.Plotly) {
    setUpdater(renderPlotlyLine(el, window.Plotly, spec, env));
    return;
  }
  // Draw immediate SVG fallback, then upgrade seamlessly to Plotly if available
  setUpdater(renderSvgFallback(el, spec, env));
  void ensurePlotly(env.isHosted()).then((plotly) => {
    if (!plotly || !isCurrent()) return;
    setUpdater(renderPlotlyLine(el, plotly, spec, env));
  });
}

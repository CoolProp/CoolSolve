/**
 * CoolSolve dashboard runtime (v1) — entry point built by Vite into
 * `gui/dist/dashboard/coolsolve-dashboard.js`.
 *
 * Works both hosted inside the CoolSolve GUI (`<iframe sandbox="allow-scripts">`,
 * communicating via `postMessage`) and standalone (inlined snapshot or
 * companion `results.js`, including `file://`).
 */

import {
  actionUnavailableReason,
  DASHBOARD_ACTIONS,
  setupActions,
  setupBindings,
  setupButton,
  setupInput,
  setupStatus,
  setupTable,
  setupValue,
} from './elements';
import { setupLayoutHelper } from './layout';
import { createPlayerState, interpolateColumn, makePlayerController, setupPlayer } from './player';
import { setupPlot } from './plots';
import { setupSchematic } from './schematic';
import { setupStage } from './stage';
import { injectDefaultStyle } from './style';
import type {
  CoolSolveAPI,
  DashboardData,
  DashboardStatus,
  FrameContext,
  HostStatus,
  RuntimeEnv,
  VariableRecord,
} from './types';

declare global {
  interface Window {
    CoolSolve?: CoolSolveAPI;
    COOLSOLVE_DATA?: DashboardData;
  }
}

/**
 * What the page is built from: names, units, kinds, tables and plots, not the values. Data of another
 * shape (first solve, model edited) need a new build.
 */
function dataShape(d: DashboardData): string {
  return JSON.stringify([
    Object.entries(d.variables ?? {})
      .map(([k, v]) => [k, v.units, v.input, v.type, v.options])
      .sort(),
    d.integral && [
      d.integral.var,
      Object.keys(d.integral.columns ?? {}).sort(),
      Object.values(d.integral.columns ?? {}).some((c) => c.length > 0),
    ],
    d.parametric && [d.parametric.sweep, Object.keys(d.parametric.runs[0] ?? {}).sort()],
    Object.entries(d.plots ?? {})
      .map(([k, p]) => [k, p.kind])
      .sort(),
  ]);
}

/** JSON has no NaN: a non-finite cell arrives as null, which arithmetic would read as 0. */
function restoreNaN(d: DashboardData): void {
  for (const col of Object.values(d.integral?.columns ?? {})) {
    col.forEach((v, i) => {
      if (v === null) col[i] = NaN;
    });
  }
  for (const run of d.parametric?.runs ?? []) {
    for (const k of Object.keys(run)) {
      if (run[k] === null) run[k] = NaN;
    }
  }
}

/** Classes of the default style that a page may write as elements. */
const LAYOUT_CLASSES = ['cs-header', 'cs-page', 'cs-card', 'cs-kpis', 'cs-list', 'cs-inputs', 'cs-buttons'];

/**
 * `<cs-value name="T"/>`: HTML has no self-closing custom elements, the browser puts what follows inside it.
 * The elements that hold no other element give it back.
 */
function closeElements(): void {
  // <cs-list> for <div class="cs-list">
  for (const el of Array.from(document.querySelectorAll(LAYOUT_CLASSES.join()))) el.classList.add(el.localName);
  for (const el of Array.from(document.querySelectorAll('cs-value, cs-input, cs-status, cs-plot, cs-player, cs-table'))) {
    if (el.children.length > 0) el.after(...Array.from(el.childNodes));
  }
  // A button may hold the markup of its label
  for (const el of Array.from(document.querySelectorAll('cs-button'))) {
    if (el.querySelector('cs-button, cs-status, cs-value, cs-input, cs-plot, div, section, button')) {
      el.after(...Array.from(el.childNodes));
    }
  }
}

function initRuntime(): void {
  let data: DashboardData | null = null;
  let hosted = false;
  let hostStatus: Partial<DashboardStatus> = {};
  let lookup = new Map<string, VariableRecord>();
  let columns = new Map<string, number[]>();
  let integralVar: string | null = null;
  let builtShape: string | null = null;
  /** The last integral table received: the page is built from its columns. */
  let lastTable: DashboardData['integral'];
  let noResults = '';
  let autosolveTimer: number | null = null;

  const updaters: (() => void)[] = [];
  const statusListeners: (() => void)[] = [];
  const dataListeners: (() => void)[] = [];
  const frameHooks: ((ctx: FrameContext) => void)[] = [];
  const dataHooks: ((d: DashboardData) => void)[] = [];
  const statusHooks: ((s: HostStatus) => void)[] = [];
  const problems = new Set<string>();
  const playerState = createPlayerState();

  function addProblem(msg: string): void {
    problems.add(msg);
  }

  function showProblems(): void {
    let badge = document.querySelector('.cs-problems') as HTMLDetailsElement | null;
    if (problems.size === 0) {
      badge?.remove();
      return;
    }
    if (!badge) {
      badge = document.createElement('details');
      badge.className = 'cs-problems';
      document.body.appendChild(badge);
    }
    badge.innerHTML =
      `<summary>${problems.size} binding problem${problems.size > 1 ? 's' : ''}</summary><ul>` +
      [...problems].map((p) => `<li>${p.replace(/</g, '&lt;')}</li>`).join('') +
      '</ul>';
  }

  function known(name: string): boolean {
    const k = name.toLowerCase();
    if (lookup.has(k) || columns.has(k)) return true;
    const firstRun = data?.parametric?.runs?.[0];
    if (firstRun) {
      for (const rk of Object.keys(firstRun)) {
        if (rk.toLowerCase() === k) return true;
      }
    }
    return false;
  }

  /** Linearly interpolated run at `playerState.t` across sorted 1-D parametric runs. */
  function getParametricRun(): Record<string, number> | null {
    if (playerState.source !== 'parametric' || !data?.parametric?.runs?.length || !Number.isFinite(playerState.t)) {
      return null;
    }
    const sweepVar = data.parametric.sweep[0];
    if (!sweepVar) return null;
    const sorted = [...data.parametric.runs]
      .filter((r) => Number.isFinite(r[sweepVar]))
      .sort((a, b) => a[sweepVar] - b[sweepVar]);
    if (sorted.length === 0) return null;
    const t = playerState.t;
    if (t <= sorted[0][sweepVar]) return sorted[0];
    if (t >= sorted[sorted.length - 1][sweepVar]) return sorted[sorted.length - 1];
    let lo = 0;
    let hi = sorted.length - 1;
    while (hi - lo > 1) {
      const mid = (lo + hi) >> 1;
      if (sorted[mid][sweepVar] <= t) lo = mid;
      else hi = mid;
    }
    const r0 = sorted[lo];
    const r1 = sorted[hi];
    const span = r1[sweepVar] - r0[sweepVar];
    const w = span !== 0 ? (t - r0[sweepVar]) / span : 0;
    const out: Record<string, number> = {};
    for (const k of Object.keys(r0)) {
      const v0 = r0[k];
      const v1 = r1[k];
      if (Number.isFinite(v0) && Number.isFinite(v1)) out[k] = v0 + w * (v1 - v0);
      else if (Number.isFinite(v0)) out[k] = v0;
    }
    return out;
  }

  function value(name: string): number {
    const k = name.toLowerCase();
    if (playerState.source === 'parametric' && Number.isFinite(playerState.t)) {
      const run = getParametricRun();
      if (run) {
        for (const [rk, rv] of Object.entries(run)) {
          if (rk.toLowerCase() === k && Number.isFinite(rv)) return rv;
        }
      }
    }
    if (columns.has(k) && integralVar && Number.isFinite(playerState.t)) {
      const x = columns.get(integralVar);
      const col = columns.get(k);
      if (x?.length && col) return interpolateColumn(x, col, playerState.t);
    }
    const rec = lookup.get(k);
    return rec && typeof rec.value === 'number' ? rec.value : NaN;
  }

  function stringValue(name: string): string {
    const rec = lookup.get(name.toLowerCase());
    if (!rec) return '';
    return typeof rec.value === 'string' ? rec.value : String(rec.value);
  }

  function unitsOf(name: string): string {
    const k = name.toLowerCase();
    const rec = lookup.get(k);
    if (rec?.units) return rec.units;
    const iUnits = data?.integral?.units;
    if (iUnits) {
      for (const [uk, uv] of Object.entries(iUnits)) {
        if (uk.toLowerCase() === k) return uv;
      }
    }
    return '';
  }

  function format(v: number, decimals?: number | string | null): string {
    if (typeof v !== 'number' || !Number.isFinite(v)) return '—';
    if (decimals !== null && decimals !== undefined && decimals !== '') return v.toFixed(+decimals);
    const a = Math.abs(v);
    if (a !== 0 && (a >= 1e6 || a < 1e-3)) return v.toExponential(3);
    return String(parseFloat(v.toPrecision(4)));
  }

  function currentStatus(): HostStatus {
    return Object.assign({ state: 'unsolved' }, data?.status, hostStatus, { hosted });
  }

  function statusChanged(): void {
    for (const f of statusListeners) f();
    const s = currentStatus();
    for (const f of statusHooks) {
      try {
        f(s);
      } catch (e) {
        addProblem(`onStatus: ${(e as Error).message}`);
        showProblems();
      }
    }
  }

  const ctx: FrameContext = {
    get: value,
    getString: stringValue,
    format,
    get t() {
      return playerState.t;
    },
    get playing() {
      return playerState.playing;
    },
    get data() {
      return data;
    },
  };

  function render(): void {
    for (const u of updaters) u();
    for (const f of frameHooks) {
      try {
        f(ctx);
      } catch (e) {
        addProblem(`onFrame: ${(e as Error).message}`);
        showProblems();
      }
    }
  }

  function post(msg: Record<string, unknown>): void {
    if (hosted) {
      window.parent.postMessage(Object.assign({ source: 'coolsolve-dashboard', version: 1 }, msg), '*');
    }
  }

  function isAutosolveEnabled(): boolean {
    const root = document.querySelector('cs-dashboard');
    return root?.getAttribute('autosolve') === 'true';
  }

  function scheduleAutosolve(): void {
    if (!hosted || !isAutosolveEnabled()) return;
    if (autosolveTimer !== null) window.clearTimeout(autosolveTimer);
    autosolveTimer = window.setTimeout(() => {
      autosolveTimer = null;
      if (hostStatus.state === 'solving') post({ type: 'action', action: 'stop' });
      post({ type: 'action', action: 'solve' });
    }, 400);
  }

  const playerController = makePlayerController(playerState, () => render());

  const api: CoolSolveAPI = {
    onFrame(fn) {
      frameHooks.push(fn);
      if (data) {
        try {
          fn(ctx);
        } catch (e) {
          addProblem(`onFrame: ${(e as Error).message}`);
          showProblems();
        }
      }
    },
    onData(fn) {
      dataHooks.push(fn);
      if (data) {
        try {
          fn(data);
        } catch (e) {
          addProblem(`onData: ${(e as Error).message}`);
          showProblems();
        }
      }
    },
    onStatus(fn) {
      statusHooks.push(fn);
      if (data) {
        try {
          fn(currentStatus());
        } catch (e) {
          addProblem(`onStatus: ${(e as Error).message}`);
          showProblems();
        }
      }
    },
    value,
    format,
    setInputs(values) {
      if (!hosted) {
        console.info('[CoolSolve] inputs change only when the dashboard is opened from the CoolSolve GUI');
        return;
      }
      // Update local variable cache & input widgets immediately (e.g. preset buttons)
      for (const [k, v] of Object.entries(values)) {
        const rec = lookup.get(k.toLowerCase());
        if (rec) rec.value = v;
      }
      for (const fn of dataListeners) fn();
      post({ type: 'set-input', values });
      scheduleAutosolve();
    },
    setInput(name, v) {
      api.setInputs({ [name]: v });
    },
    action(name) {
      if (!DASHBOARD_ACTIONS[name]) {
        addProblem(`CoolSolve.action("${name}"): unknown action`);
        showProblems();
        return;
      }
      const why = actionUnavailableReason(name, env);
      if (why) {
        console.info(`[CoolSolve] ${name}: ${why}`);
        return;
      }
      if (autosolveTimer !== null && name === 'solve') {
        window.clearTimeout(autosolveTimer);
        autosolveTimer = null;
      }
      post({ type: 'action', action: name });
    },
    get hosted() {
      return hosted;
    },
    get player() {
      return playerController;
    },
  };

  window.CoolSolve = api;

  const env: RuntimeEnv = {
    getData: () => data,
    isHosted: () => hosted,
    getHostStatus: () => hostStatus,
    currentStatus,
    known,
    getVar: (n) => lookup.get(n.toLowerCase()),
    getColumn: (n) => columns.get(n.toLowerCase()),
    getIntegralVar: () => integralVar,
    getParametricRun,
    getPlayerSource: () => playerState.source,
    value,
    stringValue,
    unitsOf,
    format,
    addProblem,
    addUpdater: (fn) => updaters.push(fn),
    addStatusListener: (fn) => statusListeners.push(fn),
    addDataListener: (fn) => dataListeners.push(fn),
    render,
    post,
    api,
  };

  function applyThemeSetting(hostTheme?: string): void {
    const root = document.querySelector('cs-dashboard');
    const pref = root?.getAttribute('theme') || 'auto';
    if (pref === 'light' || pref === 'dark') {
      document.documentElement.dataset.theme = pref;
    } else if (hostTheme === 'light' || hostTheme === 'dark') {
      document.documentElement.dataset.theme = hostTheme;
    }
  }

  function start(d: DashboardData): void {
    // A solve that is running, was stopped or failed has no integral table, but the page still fits the
    // model: an empty table takes its place
    const noTable = !d.integral && lastTable && d.status?.state !== 'solved' ? lastTable : null;
    const shape = dataShape(noTable ? { ...d, integral: noTable } : d);
    if (builtShape !== null && shape !== builtShape) {
      // The reloaded page posts `ready` again and is built once with the new data
      location.reload();
      return;
    }
    if (noTable) {
      const columns = Object.fromEntries(Object.keys(noTable.columns).map((k) => [k, []]));
      d.integral = { ...noTable, columns };
    } else {
      lastTable = d.integral;
    }
    restoreNaN(d);
    data = d;
    lookup = new Map(Object.entries(data.variables ?? {}).map(([k, v]) => [k.toLowerCase(), v]));
    columns = new Map(
      data.integral ? Object.entries(data.integral.columns ?? {}).map(([k, v]) => [k.toLowerCase(), v]) : [],
    );
    integralVar = data.integral ? data.integral.var.toLowerCase() : null;

    if (builtShape === null) {
      builtShape = shape;
      closeElements();
      for (const el of Array.from(document.querySelectorAll('cs-schematic'))) setupSchematic(el as HTMLElement, env);
      for (const el of Array.from(document.querySelectorAll('cs-table'))) setupTable(el as HTMLElement, env);
      for (const s of Array.from(document.querySelectorAll('cs-stage'))) setupStage(s as HTMLElement);
      for (const el of Array.from(document.querySelectorAll('cs-player'))) {
        setupPlayer(el as HTMLElement, playerState, env, playerController);
      }
      for (const el of Array.from(document.querySelectorAll('cs-value'))) setupValue(el as HTMLElement, env);
      for (const el of Array.from(document.querySelectorAll('cs-input'))) setupInput(el as HTMLElement, env);
      for (const el of Array.from(document.querySelectorAll('cs-button'))) setupButton(el as HTMLElement, env);
      for (const el of Array.from(document.querySelectorAll('cs-status'))) setupStatus(el as HTMLElement, env);
      for (const el of Array.from(document.querySelectorAll('cs-plot'))) setupPlot(el as HTMLElement, env);
      setupBindings(document, env);
      setupActions(document, env);
      setupLayoutHelper();
    } else {
      for (const fn of dataListeners) fn();
    }

    for (const el of Array.from(document.querySelectorAll('[data-cs-model-title]'))) {
      el.textContent = data.model?.title || data.model?.name || '';
    }

    document.documentElement.classList.toggle('cs-hosted', hosted);
    document.documentElement.classList.toggle('cs-standalone', !hosted);

    for (const fn of dataHooks) {
      try {
        fn(data);
      } catch (e) {
        addProblem(`onData: ${(e as Error).message}`);
      }
    }

    statusChanged();
    render();
    showProblems();
  }

  window.addEventListener('message', (e: MessageEvent) => {
    const m = e.data as Record<string, unknown> | null;
    if (!m || m.source !== 'coolsolve-host' || e.source !== window.parent) return;
    // Any message of the host, not only the data (slow to build), stops the standalone fallback
    hosted = true;
    if (typeof m.theme === 'string') applyThemeSetting(m.theme);
    if (m.type === 'data' && m.data && typeof m.data === 'object') {
      problems.delete(noResults);
      const incoming = m.data as DashboardData;
      hostStatus = Object.assign({}, hostStatus, incoming.status);
      start(incoming);
    } else if (m.type === 'status' && m.status && typeof m.status === 'object') {
      hostStatus = Object.assign({}, hostStatus, m.status as Partial<DashboardStatus>);
      if (data) statusChanged();
    }
  });

  // Key events stay in the iframe: forward the solve and stop shortcuts of the GUI
  document.addEventListener('keydown', (e) => {
    if (!hosted || e.defaultPrevented) return;
    const mod = e.ctrlKey || e.metaKey;
    if ((e.key === 'F2' && !mod && !e.altKey && !e.shiftKey) || (e.key === 'Enter' && mod)) {
      e.preventDefault();
      // A value still being typed is sent first
      if (e.target instanceof HTMLInputElement) e.target.blur();
      api.action('solve');
    } else if (e.key === 'Escape') {
      if (hostStatus.state === 'solving') api.action('stop');
      // The first Escape leaves the field being edited, the next one the dashboard
      else if (e.target instanceof HTMLInputElement || e.target instanceof HTMLSelectElement) e.target.blur();
      else post({ type: 'close' });
    }
  });

  function loadStandalone(): void {
    applyThemeSetting();
    if (window.COOLSOLVE_DATA) {
      start(window.COOLSOLVE_DATA);
      return;
    }
    const inline = document.getElementById('coolsolve-data');
    if (inline && inline.textContent) {
      try {
        start(JSON.parse(inline.textContent) as DashboardData);
      } catch (e) {
        addProblem(`coolsolve-data JSON: ${(e as Error).message}`);
        showProblems();
      }
      return;
    }
    const root = document.querySelector('cs-dashboard');
    const s = document.createElement('script');
    s.src = root?.getAttribute('results') || 'results.js';
    s.onload = () => {
      if (window.COOLSOLVE_DATA) start(window.COOLSOLVE_DATA);
    };
    s.onerror = () => {
      if (hosted) return;
      noResults = `no results: ${s.src} not found (open the dashboard from CoolSolve, or export it as a standalone file)`;
      addProblem(noResults);
      showProblems();
    };
    document.head.appendChild(s);
  }

  function boot(): void {
    injectDefaultStyle();
    applyThemeSetting();
    if (window.parent !== window) {
      const plots = Array.from(document.querySelectorAll('cs-plot[ref]')).map((el) => ({
        ref: el.getAttribute('ref') ?? '',
        width: +(el.getAttribute('width') ?? 640) || 640,
        height: +(el.getAttribute('height') ?? 440) || 440,
      }));
      window.parent.postMessage({ source: 'coolsolve-dashboard', version: 1, type: 'ready', plots }, '*');
      window.setTimeout(() => {
        if (!hosted) loadStandalone();
      }, 400);
    } else {
      loadStandalone();
    }
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', boot);
  else boot();
}

initRuntime();

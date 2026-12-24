/**
 * `<cs-player>`: playback controls for `INTEGRAL` trajectories (default) or
 * 1-D parametric sweeps (`source="parametric"`), with linear interpolation,
 * `duration` / `realtime` modes, keyboard shortcuts, and `CoolSolve.player`.
 */

import type { PlayerController, RuntimeEnv } from './types';
import { prettyUnit } from './units';

export interface PlayerState {
  source: 'integral' | 'parametric';
  t: number;
  t0: number;
  t1: number;
  playing: boolean;
  speed: number;
  loop: boolean;
  duration: number;
  realtime: boolean;
  lastVarName: string | null;
  listeners: Set<(ev: { t: number; playing: boolean; source: 'integral' | 'parametric' }) => void>;
  elements: Set<HTMLElement>;
  /** The keyboard and the frame loop are bound once per page, not once per `<cs-player>`. */
  bound: boolean;
}

export function createPlayerState(): PlayerState {
  return {
    source: 'integral',
    t: NaN,
    t0: NaN,
    t1: NaN,
    playing: false,
    speed: 1,
    loop: true,
    duration: 10,
    realtime: false,
    lastVarName: null,
    listeners: new Set(),
    elements: new Set(),
    bound: false,
  };
}

export function notifyPlayerChange(state: PlayerState): void {
  const detail = { t: state.t, playing: state.playing, source: state.source };
  for (const fn of state.listeners) {
    try {
      fn(detail);
    } catch {
      // Listener errors must not stop playback
    }
  }
  for (const el of state.elements) {
    el.dispatchEvent(new CustomEvent('cs-player-change', { detail, bubbles: true }));
  }
}

/** Linearly interpolate an integral column at `t` against monotonic abscissa `x`. */
export function interpolateColumn(x: number[], col: number[], t: number): number {
  const n = Math.min(x.length, col.length);
  if (n === 0) return NaN;
  if (!(t > x[0])) return col[0];
  if (t >= x[n - 1]) return col[n - 1];
  let lo = 0;
  let hi = n - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (x[mid] <= t) lo = mid;
    else hi = mid;
  }
  const span = x[hi] - x[lo];
  const w = span !== 0 ? (t - x[lo]) / span : 0;
  return col[lo] + w * (col[hi] - col[lo]);
}

/** Initialize `<cs-player>` elements and bind playback loop + keyboard shortcuts. */
export function setupPlayer(
  el: HTMLElement,
  state: PlayerState,
  env: RuntimeEnv,
  controller: { play: () => void; pause: () => void; seek: (t: number) => void },
): void {
  const srcAttr = el.getAttribute('source') === 'parametric' ? 'parametric' : 'integral';
  if (state.elements.size > 0 && state.source !== srcAttr) {
    env.addProblem('<cs-player>: one source per page');
    return;
  }
  state.elements.add(el);
  state.source = srcAttr;
  state.duration = +(el.getAttribute('duration') ?? 10) || 10;
  state.realtime = el.hasAttribute('realtime');
  state.loop = !el.hasAttribute('no-loop');

  const getAxis = (): { varName: string; values: number[] } | null => {
    const d = env.getData();
    if (!d) return null;
    if (state.source === 'parametric') {
      const sweepVar = d.parametric?.sweep?.[0];
      if (!sweepVar || !d.parametric?.runs?.length) return null;
      const vals = d.parametric.runs
        .map((r) => r[sweepVar])
        .filter(Number.isFinite)
        .sort((a, b) => a - b);
      return vals.length > 0 ? { varName: sweepVar, values: vals } : null;
    }
    if (!d.integral) return null;
    const vals = env.getColumn(d.integral.var);
    return vals && vals.length > 0 ? { varName: d.integral.var, values: vals } : null;
  };

  const syncBounds = (preservePosition: boolean) => {
    const axis = getAxis();
    if (!axis) {
      // The position and the playback go on with the table of the next solve
      state.t0 = NaN;
      state.t1 = NaN;
      return null;
    }
    state.t0 = axis.values[0];
    state.t1 = axis.values[axis.values.length - 1];
    const sameVar = state.lastVarName !== null && state.lastVarName.toLowerCase() === axis.varName.toLowerCase();
    state.lastVarName = axis.varName;
    if (preservePosition && sameVar && Number.isFinite(state.t)) {
      state.t = Math.min(state.t1, Math.max(state.t0, state.t));
    } else {
      state.t = state.t0;
    }
    return axis;
  };

  if (!syncBounds(false)) {
    // Results which appear later change the shape of the data: the runtime then reloads the page
    el.innerHTML = `<span class="cs-muted">No ${state.source} data: nothing to animate.</span>`;
    return;
  }

  setupPlayerControls(el, state, env, controller, getAxis, syncBounds);
}

function setupPlayerControls(
  el: HTMLElement,
  state: PlayerState,
  env: RuntimeEnv,
  controller: { play: () => void; pause: () => void; seek: (t: number) => void },
  getAxis: () => { varName: string; values: number[] } | null,
  syncBounds: (preserve: boolean) => { varName: string; values: number[] } | null,
): void {
  el.innerHTML =
    '<button type="button" data-a="start" title="Start (Home)">⏮</button>' +
    '<button type="button" data-a="back" title="Previous row (←)">◀︎◀︎</button>' +
    '<button type="button" data-a="play" class="cs-play" title="Play / pause (space)">▶</button>' +
    '<button type="button" data-a="fwd" title="Next row (→)">▶︎▶︎</button>' +
    '<input type="range" min="0" max="1000" step="1" value="0" aria-label="position">' +
    '<span class="cs-player-time"></span>' +
    '<select title="Speed"><option>0.25</option><option>0.5</option><option selected>1</option><option>2</option><option>4</option></select>' +
    `<label title="Loop"><input type="checkbox" ${state.loop ? 'checked' : ''}> loop</label>`;

  const playBtn = el.querySelector('.cs-play') as HTMLButtonElement;
  const range = el.querySelector('input[type=range]') as HTMLInputElement;
  const timeEl = el.querySelector('.cs-player-time') as HTMLSpanElement;
  const speedSel = el.querySelector('select') as HTMLSelectElement;
  const loopBox = el.querySelector('input[type=checkbox]') as HTMLInputElement;

  const step = (dir: number) => {
    const axis = getAxis();
    if (!axis || axis.values.length === 0) return;
    const x = axis.values;
    const span = state.t1 - state.t0;
    const eps = 1e-9 * Math.abs(span || 1);
    let k = 0;
    while (k + 1 < x.length && x[k + 1] <= state.t + eps) k++;
    if (dir > 0) k = Math.min(x.length - 1, k + 1);
    else if (Math.abs(x[k] - state.t) <= eps) k = Math.max(0, k - 1);
    controller.seek(x[k]);
  };

  const toggle = () => {
    if (state.playing) controller.pause();
    else controller.play();
  };

  el.addEventListener('click', (e) => {
    const btn = (e.target as HTMLElement).closest('button');
    const a = btn?.dataset.a;
    if (a === 'play') toggle();
    else if (a === 'start') controller.seek(state.t0);
    else if (a === 'back') {
      controller.pause();
      step(-1);
    } else if (a === 'fwd') {
      controller.pause();
      step(1);
    }
  });

  range.addEventListener('input', () => {
    controller.pause();
    controller.seek(state.t0 + ((state.t1 - state.t0) * Number(range.value)) / 1000);
  });
  speedSel.addEventListener('change', () => {
    state.speed = +speedSel.value || 1;
  });
  loopBox.addEventListener('change', () => {
    state.loop = loopBox.checked;
  });

  if (!state.bound) {
    state.bound = true;
    bindPlayback(state, env, controller, toggle, step);
    env.addDataListener(() => {
      syncBounds(true);
    });
  }

  env.addUpdater(() => {
    const axis = getAxis();
    playBtn.textContent = state.playing ? '❚❚' : '▶';
    if (axis) {
      const span = state.t1 - state.t0;
      const frac = span !== 0 && Number.isFinite(state.t) ? (state.t - state.t0) / span : 0;
      range.value = String(Math.round(1000 * Math.max(0, Math.min(1, frac))));
      const unit = prettyUnit(env.unitsOf(axis.varName));
      timeEl.textContent = `${axis.varName} = ${env.format(state.t, 1)}${unit ? ` ${unit}` : ''}`;
    } else {
      timeEl.textContent = '—';
    }
  });

  if (el.hasAttribute('autoplay')) state.playing = true;
}

/** Keyboard shortcuts and frame loop of the page. */
function bindPlayback(
  state: PlayerState,
  env: RuntimeEnv,
  controller: { pause: () => void; seek: (t: number) => void },
  toggle: () => void,
  step: (dir: number) => void,
): void {
  document.addEventListener('keydown', (e) => {
    const target = e.target instanceof Element ? e.target : null;
    if (e.defaultPrevented || e.ctrlKey || e.metaKey || e.altKey) return;
    if (/^(INPUT|SELECT|TEXTAREA)$/.test(target?.tagName ?? '')) return;
    if (e.key === ' ') {
      // Space presses a focused button or link; on the player's own buttons it stays play / pause
      const pressable = target?.closest('button, a[href], summary, [role=button], [contenteditable]');
      if (pressable && !pressable.closest('cs-player')) return;
      e.preventDefault();
      toggle();
    } else if (e.key === 'ArrowRight') {
      controller.pause();
      step(1);
    } else if (e.key === 'ArrowLeft') {
      controller.pause();
      step(-1);
    } else if (e.key === 'Home') {
      controller.seek(state.t0);
    }
  });

  let lastTs: number | null = null;
  const loop = (now: number) => {
    if (state.playing && Number.isFinite(state.t0) && Number.isFinite(state.t1) && state.t1 > state.t0) {
      if (lastTs !== null) {
        const dtSec = Math.min(0.2, (now - lastTs) / 1000);
        const rate = state.realtime ? 1 : (state.t1 - state.t0) / state.duration;
        state.t += rate * dtSec * state.speed;
        if (state.t >= state.t1) {
          if (state.loop) state.t = state.t0 + ((state.t - state.t0) % (state.t1 - state.t0));
          else {
            state.t = state.t1;
            state.playing = false;
          }
        }
      }
      lastTs = now;
      env.render();
      notifyPlayerChange(state);
    } else {
      lastTs = null;
    }
    requestAnimationFrame(loop);
  };
  requestAnimationFrame(loop);
}

export function makePlayerController(state: PlayerState, onSeek: () => void): PlayerController {
  return {
    play() {
      if (!Number.isFinite(state.t0) || !Number.isFinite(state.t1)) return;
      if (state.t >= state.t1) state.t = state.t0;
      state.playing = true;
      onSeek();
      notifyPlayerChange(state);
    },
    pause() {
      state.playing = false;
      onSeek();
      notifyPlayerChange(state);
    },
    seek(t: number) {
      if (!Number.isFinite(state.t0) || !Number.isFinite(state.t1)) return;
      state.t = Math.min(state.t1, Math.max(state.t0, t));
      onSeek();
      notifyPlayerChange(state);
    },
    onChange(fn) {
      state.listeners.add(fn);
      return () => {
        state.listeners.delete(fn);
      };
    },
    get t() {
      return state.t;
    },
    get t0() {
      return state.t0;
    },
    get t1() {
      return state.t1;
    },
    get playing() {
      return state.playing;
    },
  };
}

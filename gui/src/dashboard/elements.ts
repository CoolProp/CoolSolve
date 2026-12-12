/**
 * Dashboard custom elements (`cs-value`, `cs-input`, `cs-button`, `cs-status`)
 * and `data-cs-*` attribute bindings (HTML and SVG).
 */

import { parseColormap, sampleColormap } from './colormap';
import { compileExpression } from './expr';
import type { RuntimeEnv } from './types';
import { prettyUnit, unitScale } from './units';

const SVG_NS = 'http://www.w3.org/2000/svg';

export const DASHBOARD_ACTIONS: Record<string, string> = {
  solve: 'Solve',
  'update-guesses': 'Update guesses',
  stop: 'Stop',
  'reset-inputs': 'Reset inputs',
};

function compileBinding(src: string, where: string, env: RuntimeEnv): () => number {
  try {
    const { fn, names } = compileExpression(src);
    for (const n of names) {
      if (!env.known(n)) env.addProblem(`${where}: unknown variable "${n}"`);
    }
    return () => fn(env.value);
  } catch (e) {
    env.addProblem(`${where}: ${(e as Error).message}`);
    return () => NaN;
  }
}

/** Return empty string when an action is currently available, otherwise the tooltip reason. */
export function actionUnavailableReason(action: string | null, env: RuntimeEnv): string {
  if (!env.isHosted()) return 'Available when the dashboard is opened from the CoolSolve GUI';
  const st = env.getHostStatus();
  if (action && st.actions && st.actions[action] === false) {
    return `${DASHBOARD_ACTIONS[action] ?? action}: not available now`;
  }
  return '';
}

function escapeHtml(s: string): string {
  return s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

// ---------------------------------------------------------------- <cs-value>

export function setupValue(el: HTMLElement, env: RuntimeEnv): void {
  const expr = el.getAttribute('expr');
  const name = el.getAttribute('name') || expr || '';
  const where = `<cs-value ${expr ? 'expr' : 'name'}="${name}">`;
  const rec = expr ? undefined : env.getVar(name);
  const isStringVar = !expr && rec?.type === 'string';

  const getNum = isStringVar ? () => NaN : compileBinding(name, where, env);
  const from = el.getAttribute('units') || (expr ? '' : env.unitsOf(name));
  const to = el.getAttribute('unit');
  const scale = el.hasAttribute('scale')
    ? +(el.getAttribute('scale') ?? 1)
    : unitScale(from, to, name, env.addProblem);
  const shown = isStringVar ? '' : prettyUnit(to || from);
  const decimals = el.getAttribute('decimals');
  const label = el.getAttribute('label');
  const warnAbove = el.getAttribute('warn-above');
  const warnBelow = el.getAttribute('warn-below');

  el.innerHTML =
    (label ? `<span class="cs-label">${escapeHtml(label)}</span>` : '') +
    '<span class="cs-num"></span>' +
    (shown && !el.hasAttribute('hide-unit') ? `<span class="cs-unit">${escapeHtml(shown)}</span>` : '');

  const numEl = el.querySelector('.cs-num') as HTMLSpanElement;
  el.title = expr ? expr : `${name}${rec?.input ? ' (input)' : ''}`;

  env.addUpdater(() => {
    if (isStringVar) {
      numEl.textContent = env.stringValue(name) || '—';
      return;
    }
    const v = getNum() * scale;
    numEl.textContent = env.format(v, decimals);
    const warn =
      (warnAbove !== null && Number.isFinite(v) && v > +warnAbove) ||
      (warnBelow !== null && Number.isFinite(v) && v < +warnBelow);
    el.classList.toggle('cs-warn', warn);
  });
}

// ---------------------------------------------------------------- <cs-input>

export function setupInput(el: HTMLElement, env: RuntimeEnv): void {
  const name = el.getAttribute('name') ?? '';
  const rec = env.getVar(name);
  const label = el.getAttribute('label') || name;
  let reason = '';
  if (!rec) reason = `${name} is not a variable of the model`;
  else if (!rec.input) {
    reason = `${name} is not a directly defined input (only "${name} = value" lines can be dashboard inputs)`;
  }
  if (reason) env.addProblem(`<cs-input name="${name}">: ${reason}`);

  const isString = rec?.type === 'string' || el.getAttribute('widget') === 'select' || el.getAttribute('widget') === 'radio';
  if (isString) {
    setupStringInput(el, name, label, rec?.options ?? [], reason, env);
    return;
  }

  const from = rec?.units ?? '';
  const to = el.getAttribute('unit');
  const scale = unitScale(from, to, name, env.addProblem);
  const shown = prettyUnit(to || from);
  const widget = el.getAttribute('widget') === 'number' ? 'number' : 'slider';
  const rawVal = typeof rec?.value === 'number' ? rec.value * scale : NaN;
  const min = el.getAttribute('min') ?? (Number.isFinite(rawVal) ? String(rawVal - Math.abs(rawVal) * 0.5 - 1) : '0');
  const max = el.getAttribute('max') ?? (Number.isFinite(rawVal) ? String(rawVal + Math.abs(rawVal) * 0.5 + 1) : '1');
  const step = el.getAttribute('step') || 'any';

  if (widget === 'number') {
    el.innerHTML =
      `<label class="cs-input-number"><span class="cs-label">${escapeHtml(label)}</span>` +
      `<input type="number" min="${escapeHtml(min)}" max="${escapeHtml(max)}" step="${escapeHtml(step)}">` +
      `<span class="cs-unit">${escapeHtml(shown)}</span></label>`;
  } else {
    el.innerHTML =
      `<label><span class="cs-label">${escapeHtml(label)}</span>` +
      `<input type="range" min="${escapeHtml(min)}" max="${escapeHtml(max)}" step="${escapeHtml(step)}">` +
      `<input type="number" step="${escapeHtml(step)}"><span class="cs-unit">${escapeHtml(shown)}</span></label>`;
  }

  const range = el.querySelector('input[type=range]') as HTMLInputElement | null;
  const box = el.querySelector('input[type=number]') as HTMLInputElement;

  const syncFromData = () => {
    const cur = env.getVar(name);
    if (!cur || typeof cur.value !== 'number') return;
    const disp = cur.value * scale;
    const formatted = Number.isFinite(disp) ? String(+disp.toPrecision(12)) : '';
    if (document.activeElement !== box) box.value = formatted;
    if (range && document.activeElement !== range) range.value = formatted;
  };
  syncFromData();

  const send = (dispStr: string) => {
    const dispVal = Number(dispStr);
    if (!Number.isFinite(dispVal)) return;
    if (range) range.value = dispStr;
    box.value = dispStr;
    env.api.setInput(name, dispVal / scale);
  };

  if (range) {
    range.addEventListener('input', () => {
      box.value = range.value;
    });
    range.addEventListener('change', () => send(range.value));
  }
  box.addEventListener('change', () => send(box.value));

  const enable = () => {
    const why = reason || (env.isHosted() ? '' : 'Open this dashboard in CoolSolve to change inputs and solve');
    box.disabled = !!why;
    if (range) range.disabled = !!why;
    el.title = why;
  };
  enable();
  env.addStatusListener(enable);
  env.addDataListener(syncFromData);
}

function setupStringInput(
  el: HTMLElement,
  name: string,
  label: string,
  modelOptions: string[],
  reason: string,
  env: RuntimeEnv,
): void {
  const widget = el.getAttribute('widget') === 'radio' ? 'radio' : 'select';
  const attrOpts = (el.getAttribute('options') ?? '')
    .split(',')
    .map((s) => s.trim())
    .filter(Boolean);
  const curVal = env.stringValue(name);
  const options = attrOpts.length > 0 ? attrOpts : modelOptions.length > 0 ? modelOptions : curVal ? [curVal] : [];

  if (widget === 'radio') {
    const groupName = `cs-radio-${name.replace(/[^a-zA-Z0-9_-]/g, '_')}-${Math.random().toString(36).slice(2, 7)}`;
    el.innerHTML =
      `<div class="cs-radio-group"><span class="cs-label">${escapeHtml(label)}</span><div class="cs-radios">` +
      options
        .map(
          (opt) =>
            `<label class="cs-radio-opt"><input type="radio" name="${groupName}" value="${escapeHtml(opt)}"><span>${escapeHtml(opt)}</span></label>`,
        )
        .join('') +
      '</div></div>';

    const radios = Array.from(el.querySelectorAll('input[type=radio]')) as HTMLInputElement[];
    const sync = () => {
      const v = env.stringValue(name);
      for (const r of radios) r.checked = r.value === v;
    };
    sync();
    for (const r of radios) {
      r.addEventListener('change', () => {
        if (r.checked) env.api.setInput(name, r.value);
      });
    }
    const enable = () => {
      const why = reason || (env.isHosted() ? '' : 'Open this dashboard in CoolSolve to change inputs and solve');
      for (const r of radios) r.disabled = !!why;
      el.title = why;
    };
    enable();
    env.addStatusListener(enable);
    env.addDataListener(sync);
    return;
  }

  el.innerHTML =
    `<label class="cs-input-select"><span class="cs-label">${escapeHtml(label)}</span>` +
    '<select>' +
    options.map((opt) => `<option value="${escapeHtml(opt)}">${escapeHtml(opt)}</option>`).join('') +
    '</select></label>';
  const sel = el.querySelector('select') as HTMLSelectElement;
  const sync = () => {
    const v = env.stringValue(name);
    if (v && Array.from(sel.options).some((o) => o.value === v)) sel.value = v;
  };
  sync();
  sel.addEventListener('change', () => env.api.setInput(name, sel.value));
  const enable = () => {
    const why = reason || (env.isHosted() ? '' : 'Open this dashboard in CoolSolve to change inputs and solve');
    sel.disabled = !!why;
    el.title = why;
  };
  enable();
  env.addStatusListener(enable);
  env.addDataListener(sync);
}

// --------------------------------------------------------------- <cs-button>

export function setupButton(el: HTMLElement, env: RuntimeEnv): void {
  const action = el.getAttribute('action') ?? '';
  if (!DASHBOARD_ACTIONS[action]) {
    env.addProblem(`<cs-button action="${action}">: unknown action`);
  }
  const btn = document.createElement('button');
  btn.type = 'button';
  const customLabel = el.textContent?.trim() ?? '';
  el.textContent = '';
  el.appendChild(btn);
  btn.addEventListener('click', () => env.api.action(action));

  const update = () => {
    const why = !DASHBOARD_ACTIONS[action] ? `unknown action "${action}"` : actionUnavailableReason(action, env);
    btn.disabled = !!why;
    btn.title = why;
    const st = env.getHostStatus();
    btn.textContent =
      customLabel ||
      (action === 'solve' && st.canTryHarder ? 'Try Harder' : DASHBOARD_ACTIONS[action] || action);
  };
  update();
  env.addStatusListener(update);
}

// --------------------------------------------------------------- <cs-status>

export function setupStatus(el: HTMLElement, env: RuntimeEnv): void {
  const show = () => {
    const s = env.currentStatus();
    const when = s.solvedAt ? new Date(s.solvedAt).toLocaleString() : '';
    const detail = env.isHosted()
      ? s.message || ''
      : `snapshot${when ? ` of ${when}` : ''}`;
    el.innerHTML =
      `<span class="cs-pill cs-${escapeHtml(s.state)}">${escapeHtml(s.state)}</span> ` +
      `<span class="cs-muted">${escapeHtml(detail)}</span>`;
  };
  show();
  env.addStatusListener(show);
}

// -------------------------------------------------------- [data-cs-action/set]

const SET_PART_RE =
  /^\s*([A-Za-z_][\w$#]*(?:\[\s*-?\d+(?:\s*,\s*-?\d+)*\s*\])?)\s*=\s*(?:'([^']*)'|"([^"]*)"|([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?))\s*$/;

function parseSetSpec(src: string, where: string, env: RuntimeEnv): Record<string, number | string> | null {
  const values: Record<string, number | string> = {};
  let ok = true;
  const bad = (why: string) => {
    env.addProblem(`${where}: ${why}`);
    ok = false;
  };
  for (const part of src.split(';')) {
    if (!part.trim()) continue;
    const m = part.match(SET_PART_RE);
    if (!m) {
      bad(`"${part.trim()}" is not "name = constant"`);
      continue;
    }
    const cleanName = m[1].replace(/\s+/g, '');
    const rec = env.getVar(cleanName);
    const isString = m[4] === undefined;
    if (!rec) bad(`${cleanName} is not a variable of the model`);
    else if (!rec.input) bad(`${cleanName} is not a directly defined input`);
    else if (isString !== (rec.type === 'string')) {
      bad(`${cleanName} takes a ${rec.type === 'string' ? 'quoted string' : 'number'}`);
    }
    values[cleanName] = isString ? (m[2] ?? m[3] ?? '') : +m[4];
  }
  return ok ? values : null;
}

export function setupActions(root: ParentNode, env: RuntimeEnv): void {
  for (const el of Array.from(root.querySelectorAll('[data-cs-action], [data-cs-set]'))) {
    const action = el.getAttribute('data-cs-action');
    const setAttr = el.getAttribute('data-cs-set');
    let broken = '';
    if (action !== null && !DASHBOARD_ACTIONS[action]) {
      env.addProblem(`data-cs-action="${action}": unknown action`);
      broken = `unknown action "${action}"`;
    }
    const values = setAttr === null ? null : parseSetSpec(setAttr, `data-cs-set="${setAttr}"`, env);
    if (setAttr !== null && !values) broken = 'invalid data-cs-set (see the problem badge)';

    const isNativeBtn = el instanceof HTMLButtonElement;
    if (!isNativeBtn) {
      el.setAttribute('role', 'button');
      el.setAttribute('tabindex', '0');
    }
    el.classList.add('cs-action');

    const what = [
      values && `Set ${Object.entries(values).map(([k, v]) => `${k} = ${v}`).join(', ')}`,
      action && (values ? (DASHBOARD_ACTIONS[action] ?? action).toLowerCase() : DASHBOARD_ACTIONS[action] ?? action),
    ]
      .filter(Boolean)
      .join(' and ');
    const ownTitle = el.getAttribute('title');
    let why = '';

    const fire = () => {
      if (why) return;
      if (values) env.api.setInputs(values);
      if (action) env.api.action(action);
    };

    el.addEventListener('click', fire);
    if (!isNativeBtn) {
      el.addEventListener('keydown', (e) => {
        const ke = e as KeyboardEvent;
        if (ke.key === 'Enter' || ke.key === ' ') {
          ke.preventDefault();
          fire();
        }
      });
    }

    const enable = () => {
      why = broken || actionUnavailableReason(action, env);
      el.classList.toggle('cs-disabled', !!why);
      el.setAttribute('aria-disabled', why ? 'true' : 'false');
      if (isNativeBtn) el.disabled = !!why;
      if (el instanceof SVGElement) {
        let tip = el.querySelector(':scope > title.cs-tip');
        if (!tip) {
          tip = document.createElementNS(SVG_NS, 'title');
          tip.setAttribute('class', 'cs-tip');
          el.prepend(tip);
        }
        tip.textContent = why || what;
      } else if (el instanceof HTMLElement) {
        if (why || ownTitle) el.title = why || ownTitle || '';
        else el.removeAttribute('title');
      }
    };
    enable();
    env.addStatusListener(enable);
  }
}

// ------------------------------------------------------------ [data-cs-*]

export function setupBindings(root: ParentNode, env: RuntimeEnv): void {
  for (const el of Array.from(root.querySelectorAll('[data-cs-value]'))) {
    const h = el as HTMLElement;
    const name = h.dataset.csValue ?? '';
    const get = compileBinding(name, `data-cs-value="${name}"`, env);
    const from = env.unitsOf(name);
    const to = h.dataset.csUnit;
    const scale = h.dataset.csScale ? +h.dataset.csScale : unitScale(from, to, name, env.addProblem);
    const unit = 'csHideUnit' in h.dataset ? '' : prettyUnit(to || from);
    env.addUpdater(() => {
      el.textContent = env.format(get() * scale, h.dataset.csDecimals) + (unit ? ` ${unit}` : '');
    });
  }

  for (const prop of ['fill', 'stroke'] as const) {
    for (const el of Array.from(root.querySelectorAll(`[data-cs-${prop}]`))) {
      const src = el.getAttribute(`data-cs-${prop}`) ?? '';
      const get = compileBinding(src, `data-cs-${prop}="${src}"`, env);
      const stops = parseColormap(el.getAttribute('data-cs-colormap') || '0:#3b82f6,100:#ef4444');
      env.addUpdater(() => {
        (el as HTMLElement | SVGElement).style[prop] = sampleColormap(stops, get());
      });
    }
  }

  for (const el of Array.from(root.querySelectorAll('[data-cs-show]'))) {
    const expr = el.getAttribute('data-cs-show') ?? '';
    const get = compileBinding(expr, `data-cs-show="${expr}"`, env);
    env.addUpdater(() => {
      (el as HTMLElement | SVGElement).style.visibility = get() ? '' : 'hidden';
    });
  }

  // Compose transform bindings per element so translate + rotate + scale-y can combine cleanly
  const transformEls = Array.from(
    root.querySelectorAll('[data-cs-rotate], [data-cs-translate], [data-cs-scale-y]'),
  );
  for (const el of transformEls) {
    const rotAttr = el.getAttribute('data-cs-rotate');
    const trAttr = el.getAttribute('data-cs-translate');
    const syAttr = el.getAttribute('data-cs-scale-y');

    const getRot = rotAttr !== null ? compileBinding(rotAttr, `data-cs-rotate="${rotAttr}"`, env) : null;
    let getTx: (() => number) | null = null;
    let getTy: (() => number) | null = null;
    if (trAttr !== null) {
      const parts = trAttr.split(',').map((s) => s.trim());
      getTx = compileBinding(parts[0] || '0', `data-cs-translate="${trAttr}"`, env);
      getTy = compileBinding(parts[1] || '0', `data-cs-translate="${trAttr}"`, env);
    }
    const getSy = syAttr !== null ? compileBinding(syAttr, `data-cs-scale-y="${syAttr}"`, env) : null;
    const originParts = (el.getAttribute('data-cs-origin') || '0 0').trim().split(/[\s,]+/).map(Number);
    const ox = Number.isFinite(originParts[0]) ? originParts[0] : 0;
    const oy = Number.isFinite(originParts[1]) ? originParts[1] : 0;
    const originStr = `${ox} ${oy}`;

    const fmtTr = (v: number) => String(+v.toFixed(4));
    env.addUpdater(() => {
      if (el instanceof SVGElement) {
        const ops: string[] = [];
        if (getTx && getTy) {
          const dx = getTx();
          const dy = getTy();
          if (Number.isFinite(dx) && Number.isFinite(dy)) ops.push(`translate(${fmtTr(dx)} ${fmtTr(dy)})`);
        }
        if (getRot) {
          const deg = getRot();
          if (Number.isFinite(deg)) ops.push(`rotate(${fmtTr(deg)} ${originStr})`);
        }
        if (getSy) {
          const sy = getSy();
          if (Number.isFinite(sy)) ops.push(`translate(${ox} ${oy}) scale(1 ${fmtTr(sy)}) translate(${-ox} ${-oy})`);
        }
        if (ops.length > 0) el.setAttribute('transform', ops.join(' '));
      } else if (el instanceof HTMLElement) {
        const ops: string[] = [];
        if (getTx && getTy) {
          const dx = getTx();
          const dy = getTy();
          if (Number.isFinite(dx) && Number.isFinite(dy)) ops.push(`translate(${fmtTr(dx)}px, ${fmtTr(dy)}px)`);
        }
        if (getRot) {
          const deg = getRot();
          if (Number.isFinite(deg)) ops.push(`rotate(${fmtTr(deg)}deg)`);
        }
        if (getSy) {
          const sy = getSy();
          if (Number.isFinite(sy)) ops.push(`scaleY(${fmtTr(sy)})`);
        }
        if (ops.length > 0) {
          if (el.hasAttribute('data-cs-origin')) el.style.transformOrigin = `${ox}px ${oy}px`;
          el.style.transform = ops.join(' ');
        }
      }
    });
  }

  for (const el of Array.from(root.querySelectorAll('[data-cs-flow]'))) {
    const expr = el.getAttribute('data-cs-flow') ?? '';
    const get = compileBinding(expr, `data-cs-flow="${expr}"`, env);
    const ref = +(el.getAttribute('data-cs-flow-ref') || 1) || 1;
    el.classList.add('cs-flow');
    env.addUpdater(() => {
      const v = get();
      const s = (el as HTMLElement | SVGElement).style;
      s.animationDuration = v > 0 ? `${Math.min(20, ref / v)}s` : '0s';
      s.animationPlayState = v > 0 ? 'running' : 'paused';
    });
  }
}

/**
 * Interactive layout helper (press `L` or open with `#layout`): shows stage
 * design coordinates under the cursor and lets authors drag placed children to
 * copy updated start tags back into their HTML file.
 */

import { placeChild } from './stage';

/** Selection copy: the sandboxed iframe of the GUI has no access to `navigator.clipboard`. */
function copyText(text: string): boolean {
  const area = document.createElement('textarea');
  area.value = text;
  document.body.appendChild(area);
  area.select();
  const ok = document.execCommand('copy');
  area.remove();
  return ok;
}

export function setupLayoutHelper(): void {
  let on = false;
  const tip = document.createElement('div');
  tip.className = 'cs-layout-tip';
  document.body.appendChild(tip);

  const toggle = () => {
    on = !on;
    document.body.classList.toggle('cs-layout', on);
    tip.style.display = on ? 'block' : 'none';
  };

  document.addEventListener('keydown', (e) => {
    const tag = (e.target as HTMLElement | null)?.tagName ?? '';
    if (/^(INPUT|SELECT|TEXTAREA)$/.test(tag) || e.ctrlKey || e.metaKey) return;
    if (e.key === 'l' || e.key === 'L') toggle();
  });
  if (location.hash === '#layout') toggle();

  const stageXY = (inner: HTMLElement, e: PointerEvent): [number, number] => {
    const r = inner.getBoundingClientRect();
    const s = r.width / (inner.offsetWidth || 1);
    return [Math.round((e.clientX - r.left) / s), Math.round((e.clientY - r.top) / s)];
  };

  let drag: { el: HTMLElement; inner: HTMLElement; dx: number; dy: number } | null = null;

  document.addEventListener('pointermove', (e) => {
    if (!on) return;
    const target = e.target as HTMLElement | null;
    const inner = drag?.inner ?? (target?.closest?.('.cs-stage-inner') as HTMLElement | null);
    if (!inner) {
      tip.textContent = 'Layout mode (L): point at a stage';
      return;
    }
    const [x, y] = stageXY(inner, e);
    tip.textContent = drag ? `x="${x - drag.dx}" y="${y - drag.dy}"` : `x=${x}  y=${y}`;
    if (drag) {
      drag.el.setAttribute('x', String(x - drag.dx));
      drag.el.setAttribute('y', String(y - drag.dy));
      placeChild(drag.el);
    }
  });

  document.addEventListener('pointerdown', (e) => {
    if (!on) return;
    const target = e.target as HTMLElement | null;
    const el = target?.closest?.('.cs-placed') as HTMLElement | null;
    if (!el) return;
    const inner = el.closest('.cs-stage-inner') as HTMLElement | null;
    if (!inner) return;
    e.preventDefault();
    const [x, y] = stageXY(inner, e);
    drag = {
      el,
      inner,
      dx: x - +(el.getAttribute('x') ?? 0),
      dy: y - +(el.getAttribute('y') ?? 0),
    };
  });

  document.addEventListener('pointerup', () => {
    if (!drag) return;
    const el = drag.el;
    drag = null;
    const copy = el.cloneNode(false) as HTMLElement;
    copy.classList.remove('cs-placed', 'cs-warn', 'cs-action', 'cs-disabled');
    if (!copy.classList.length) copy.removeAttribute('class');
    for (const a of ['style', 'title', 'aria-disabled']) copy.removeAttribute(a);
    if (copy.matches('[data-cs-action], [data-cs-set]')) {
      for (const a of ['role', 'tabindex', 'disabled']) copy.removeAttribute(a);
    }
    const tag = copy.outerHTML.replace(/>[\s\S]*$/, '>');
    tip.textContent = `${tag} — ${copyText(tag) ? 'copied' : 'select and copy'}`;
    console.log('[CoolSolve layout]', tag);
  });
}

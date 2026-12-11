/**
 * `<cs-stage>`: design-coordinate canvas scaled as one piece so schematic
 * drawings and overlaid labels stay aligned at every viewport width.
 */

const ANCHORS: Record<string, [number, number]> = {
  'top-left': [0, 0],
  top: [-50, 0],
  'top-right': [-100, 0],
  left: [0, -50],
  center: [-50, -50],
  right: [-100, -50],
  'bottom-left': [0, -100],
  bottom: [-50, -100],
  'bottom-right': [-100, -100],
};

/** Position a placed child element inside `.cs-stage-inner` from its `x`, `y`, and `anchor`. */
export function placeChild(el: HTMLElement): void {
  const a = ANCHORS[el.getAttribute('anchor') ?? 'top-left'] ?? ANCHORS['top-left'];
  el.style.left = `${el.getAttribute('x') ?? '0'}px`;
  el.style.top = `${el.getAttribute('y') ?? '0'}px`;
  el.style.transform = `translate(${a[0]}%, ${a[1]}%)`;
}

/** Initialize a `<cs-stage>` element and attach its `ResizeObserver`. */
export function setupStage(stage: HTMLElement): void {
  const W = +(stage.getAttribute('width') ?? 1000) || 1000;
  const H = +(stage.getAttribute('height') ?? 600) || 600;
  const inner = document.createElement('div');
  inner.className = 'cs-stage-inner';
  inner.style.width = `${W}px`;
  inner.style.height = `${H}px`;
  while (stage.firstChild) inner.appendChild(stage.firstChild);
  stage.appendChild(inner);

  for (const child of Array.from(inner.children)) {
    if (!child.hasAttribute('x')) continue;
    child.classList.add('cs-placed');
    if (child instanceof HTMLElement) placeChild(child);
  }

  const fit = () => {
    const avail = stage.clientWidth;
    if (avail <= 0) return;
    let s = avail / W;
    if (stage.getAttribute('fit') === 'contain') {
      const maxH = stage.parentElement?.clientHeight || window.innerHeight;
      if (maxH > 0) s = Math.min(s, maxH / H);
    }
    inner.style.transform = `scale(${s})`;
    stage.style.height = `${H * s}px`;
    stage.dataset.scale = String(s);
  };

  if (typeof ResizeObserver !== 'undefined') {
    new ResizeObserver(fit).observe(stage);
  }
  window.addEventListener('resize', fit);
  fit();
}

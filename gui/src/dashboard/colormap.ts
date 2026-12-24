/** Linear RGB colormap interpolation for `data-cs-fill` and `data-cs-stroke`. */

export type ColormapStop = [number, [number, number, number]];

const rgb = (c: [number, number, number]): string =>
  `rgb(${Math.round(c[0])},${Math.round(c[1])},${Math.round(c[2])})`;

/** Parse `"0:#2563eb,60:#f97316,90:#dc2626"` into sorted stops. */
export function parseColormap(spec: string): ColormapStop[] {
  const stops: ColormapStop[] = [];
  for (const part of spec.split(',')) {
    const colon = part.indexOf(':');
    if (colon < 0) continue;
    const v = parseFloat(part.slice(0, colon));
    const h = part.slice(colon + 1).trim().replace(/^#/, '');
    if (!Number.isFinite(v) || (h.length !== 6 && h.length !== 3)) continue;
    const full = h.length === 3 ? `${h[0]}${h[0]}${h[1]}${h[1]}${h[2]}${h[2]}` : h;
    const r = parseInt(full.slice(0, 2), 16);
    const g = parseInt(full.slice(2, 4), 16);
    const b = parseInt(full.slice(4, 6), 16);
    if ([r, g, b].every(Number.isFinite)) stops.push([v, [r, g, b]]);
  }
  stops.sort((a, b) => a[0] - b[0]);
  return stops.length > 0 ? stops : [[0, [59, 130, 246]], [100, [239, 68, 68]]];
}

/** Sample a sorted colormap at value `v`. */
export function sampleColormap(stops: ColormapStop[], v: number): string {
  if (!Number.isFinite(v) || stops.length === 0) return 'transparent';
  if (v <= stops[0][0]) return rgb(stops[0][1]);
  for (let j = 1; j < stops.length; j++) {
    if (v <= stops[j][0]) {
      const span = stops[j][0] - stops[j - 1][0];
      const w = span > 0 ? (v - stops[j - 1][0]) / span : 0;
      const a = stops[j - 1][1];
      const b = stops[j][1];
      return rgb([a[0] + w * (b[0] - a[0]), a[1] + w * (b[1] - a[1]), a[2] + w * (b[2] - a[2])]);
    }
  }
  return rgb(stops[stops.length - 1][1]);
}

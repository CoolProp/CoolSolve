/**
 * `<cs-schematic>`: a flow diagram from its units (`<cs-unit>`) and pipes (`<cs-pipe>`).
 *
 * The page says what is connected to what and where each unit sits on a coarse grid; the runtime draws the
 * symbols, routes the pipes at right angles around the units and finds a free place for every label. An author
 * (or a language model, which knows the topology of a cycle but cannot see a drawing) writes no coordinates.
 */

import { parseColormap, sampleColormap } from './colormap';
import { compileExpression } from './expr';
import { itemText, parseItems, type ValueItem } from './items';
import type { RuntimeEnv } from './types';

const SVG_NS = 'http://www.w3.org/2000/svg';
/** Pitch of the routing lattice, in drawing units; the outlines of the units lie on it. */
const G = 10;
const LINE = 16;
const CHAR = 7;

type Dir = 0 | 1 | 2 | 3; // right, down, left, up
const DX = [1, 0, -1, 0];
const DY = [0, 1, 0, -1];

interface Box {
  x: number;
  y: number;
  w: number;
  h: number;
}

type Shape =
  | 'pump' | 'compressor' | 'turbine' | 'fan' | 'valve' | 'exchanger' | 'coil' | 'tank' | 'junction' | 'electric'
  | 'collector' | 'building' | 'terminal' | 'box';

/** What each `type` is drawn as; the names a page may use, synonyms included. */
const SHAPES: Record<string, Shape> = {
  pump: 'pump',
  compressor: 'compressor',
  turbine: 'turbine', expander: 'turbine',
  fan: 'fan', blower: 'fan',
  valve: 'valve', 'expansion-valve': 'valve',
  exchanger: 'exchanger', 'heat-exchanger': 'exchanger', hx: 'exchanger', evaporator: 'exchanger', condenser: 'exchanger',
  boiler: 'exchanger', recuperator: 'exchanger', regenerator: 'exchanger', economizer: 'exchanger', heater: 'exchanger',
  cooler: 'exchanger', radiator: 'exchanger', 'gas-cooler': 'exchanger',
  coil: 'coil', 'cooling-coil': 'coil', 'heating-coil': 'coil',
  tank: 'tank', receiver: 'tank', separator: 'tank', storage: 'tank', absorber: 'tank', desorber: 'tank',
  mixer: 'junction', splitter: 'junction', junction: 'junction',
  generator: 'electric', alternator: 'electric', motor: 'electric',
  collector: 'collector', 'solar-collector': 'collector', pv: 'collector',
  building: 'building', house: 'building', room: 'building',
  source: 'terminal', sink: 'terminal', inlet: 'terminal', outlet: 'terminal',
  box: 'box', burner: 'box', engine: 'box', combustor: 'box',
};

const SIZE: Record<Shape, [number, number]> = {
  pump: [60, 60], compressor: [60, 60], turbine: [60, 80], fan: [60, 60], valve: [40, 40], exchanger: [120, 60],
  coil: [60, 100], tank: [80, 100], junction: [20, 20], electric: [60, 60], collector: [120, 60], building: [120, 80],
  terminal: [0, 40], box: [0, 60],
};

interface Unit {
  id: string;
  type: string;
  shape: Shape;
  col: number;
  row: number;
  cx: number;
  cy: number;
  w: number;
  h: number;
  label: string;
  items: ValueItem[];
  el: Element;
  used: Map<string, number>;
}

interface Pipe {
  from: Unit;
  to: Unit;
  state: string;
  items: ValueItem[];
  color: string;
  el: Element;
  path: [number, number][];
}

const FONT = '13px system-ui, sans-serif'; // of cs-schematic svg in style.ts
let ruler: CanvasRenderingContext2D | null | undefined;
const textWidth = (s: string) => {
  if (ruler === undefined) {
    ruler = document.createElement('canvas').getContext('2d');
    if (ruler) ruler.font = FONT;
  }
  return Math.ceil(ruler ? ruler.measureText(s).width : s.length * CHAR);
};
const roundUp = (v: number, step: number) => Math.ceil(v / step) * step;
const overlap = (a: Box, b: Box): number =>
  Math.max(0, Math.min(a.x + a.w, b.x + b.w) - Math.max(a.x, b.x)) *
  Math.max(0, Math.min(a.y + a.h, b.y + b.h) - Math.max(a.y, b.y));
const inflate = (b: Box, d: number): Box => ({ x: b.x - d, y: b.y - d, w: b.w + 2 * d, h: b.h + 2 * d });
const bodyOf = (u: Unit): Box => ({ x: u.cx - u.w / 2, y: u.cy - u.h / 2, w: u.w, h: u.h });

/** Width a value line may take: label, up to seven characters of number, and the unit. */
const itemWidth = (it: ValueItem) => {
  const { number, unit } = it.read();
  return textWidth(it.label) + 10 + textWidth(` ${unit}`) + Math.max(textWidth('000000'), textWidth(number));
};

// ------------------------------------------------------------------ routing

interface Port {
  x: number;
  y: number;
  dir: Dir;
  key: string;
  /** Distance from the middle of the side: the middle is preferred. */
  off: number;
}

/** The places where a pipe can meet a unit: the middle of each side, and more along the sides of a large one. */
function portsOf(u: Unit): Port[] {
  const ports: Port[] = [];
  const spread = (length: number) => (u.shape === 'exchanger' || u.shape === 'tank' || u.shape === 'box' || u.shape === 'building'
    ? [0, -1, 1].map((k) => k * roundUp(length / 4, G)).filter((o) => Math.abs(o) < length / 2)
    : [0]);
  for (const o of spread(u.w)) {
    ports.push({ x: u.cx + o, y: u.cy + u.h / 2, dir: 1, key: `b${o}`, off: Math.abs(o) });
    ports.push({ x: u.cx + o, y: u.cy - u.h / 2, dir: 3, key: `t${o}`, off: Math.abs(o) });
  }
  for (const o of spread(u.h)) {
    ports.push({ x: u.cx + u.w / 2, y: u.cy + o, dir: 0, key: `r${o}`, off: Math.abs(o) });
    ports.push({ x: u.cx - u.w / 2, y: u.cy + o, dir: 2, key: `l${o}`, off: Math.abs(o) });
  }
  return ports;
}

/** Lattice of the drawing: what is under each node, and the pipes already routed through it. */
class Lattice {
  readonly nx: number;
  readonly ny: number;
  readonly blocked: Uint8Array;
  /** Pipes through each node, horizontally and vertically. */
  readonly hor: Uint8Array;
  readonly ver: Uint8Array;

  constructor(readonly x0: number, readonly y0: number, width: number, height: number) {
    this.nx = Math.round(width / G) + 1;
    this.ny = Math.round(height / G) + 1;
    const n = this.nx * this.ny;
    this.blocked = new Uint8Array(n);
    this.hor = new Uint8Array(n);
    this.ver = new Uint8Array(n);
  }

  node(x: number, y: number): number {
    const i = Math.round((x - this.x0) / G);
    const j = Math.round((y - this.y0) / G);
    return i < 0 || j < 0 || i >= this.nx || j >= this.ny ? -1 : j * this.nx + i;
  }

  block(b: Box): void {
    for (let y = b.y; y <= b.y + b.h + 1e-6; y += G) {
      for (let x = b.x; x <= b.x + b.w + 1e-6; x += G) {
        const n = this.node(x, y);
        if (n >= 0) this.blocked[n] = 1;
      }
    }
  }

  /** Record a routed path, so that the next ones cross it rather than run along it. */
  occupy(path: [number, number][]): void {
    for (let k = 1; k < path.length; k++) {
      const [ax, ay] = path[k - 1];
      const [bx, by] = path[k];
      const steps = Math.round((Math.abs(bx - ax) + Math.abs(by - ay)) / G);
      const map = ay === by ? this.hor : this.ver;
      for (let s = 0; s <= steps; s++) {
        const n = this.node(ax + ((bx - ax) * s) / steps, ay + ((by - ay) * s) / steps);
        if (n >= 0) map[n] = 1;
      }
    }
  }
}

const STUB = 2; // nodes a pipe runs straight out of a unit
const BEND = 8;
const CROSS = 14;
const ALONG = 60;
const NEAR = 4;
const USED_PORT = 80;

/** The cheapest right-angled path between two units (Dijkstra over node and direction). */
function route(lat: Lattice, a: Unit, b: Unit): { path: [number, number][]; from: Port; to: Port } | null {
  const { nx, ny } = lat;
  const size = nx * ny * 4;
  const cost = new Float64Array(size).fill(Infinity);
  const prev = new Int32Array(size).fill(-1);
  const starts = new Map<number, Port>();
  const ends = new Map<number, Port[]>();
  // Buckets of the integer costs: a small priority queue without a heap
  const buckets: number[][] = [];
  const push = (s: number, c: number) => {
    const k = Math.round(c);
    (buckets[k] ??= []).push(s);
  };
  const portCost = (u: Unit, p: Port) => p.off / G + (u.used.get(p.key) ?? 0) * USED_PORT;

  for (const p of portsOf(a)) {
    const n = lat.node(p.x + DX[p.dir] * STUB * G, p.y + DY[p.dir] * STUB * G);
    if (n < 0 || lat.blocked[n]) continue;
    const s = n * 4 + p.dir;
    const c = portCost(a, p);
    if (c < cost[s]) {
      cost[s] = c;
      starts.set(s, p);
      push(s, c);
    }
  }
  for (const p of portsOf(b)) {
    const n = lat.node(p.x + DX[p.dir] * STUB * G, p.y + DY[p.dir] * STUB * G);
    if (n >= 0 && !lat.blocked[n]) ends.set(n, [...(ends.get(n) ?? []), p]);
  }

  let best = Infinity;
  let bestState = -1;
  let bestPort: Port | null = null;
  for (let k = 0; k < buckets.length && k < best; k++) {
    const bucket = buckets[k];
    if (!bucket) continue;
    for (let q = 0; q < bucket.length; q++) {
      const s = bucket[q];
      if (Math.round(cost[s]) !== k) continue;
      const n = s >> 2;
      const d = (s & 3) as Dir;
      for (const p of ends.get(n) ?? []) {
        const inward = (p.dir + 2) % 4;
        if (inward === (d + 2) % 4) continue; // it would turn back on itself
        const c = cost[s] + (inward === d ? 0 : BEND) + portCost(b, p);
        if (c < best) {
          best = c;
          bestState = s;
          bestPort = p;
        }
      }
      const i = n % nx;
      const j = (n - i) / nx;
      for (let e = 0; e < 4; e++) {
        if (e === (d + 2) % 4) continue;
        const ii = i + DX[e];
        const jj = j + DY[e];
        if (ii < 0 || jj < 0 || ii >= nx || jj >= ny) continue;
        const m = jj * nx + ii;
        if (lat.blocked[m]) continue;
        const along = e % 2 === 0 ? lat.hor : lat.ver;
        const across = e % 2 === 0 ? lat.ver : lat.hor;
        const side = e % 2 === 0 ? nx : 1;
        const c =
          cost[s] + 1 + (e === d ? 0 : BEND) + (along[m] ? ALONG : 0) + (across[m] ? CROSS : 0) +
          (along[m - side] || along[m + side] ? NEAR : 0);
        const t = m * 4 + e;
        if (c < cost[t] - 1e-9) {
          cost[t] = c;
          prev[t] = s;
          push(t, c);
        }
      }
    }
  }
  if (!bestPort) return null;

  const nodes: [number, number][] = [[bestPort.x, bestPort.y]];
  let s = bestState;
  let first = s;
  while (s >= 0) {
    const n = s >> 2;
    nodes.push([lat.x0 + (n % nx) * G, lat.y0 + Math.floor(n / nx) * G]);
    first = s;
    s = prev[s];
  }
  const from = starts.get(first);
  if (!from) return null;
  nodes.push([from.x, from.y]);
  nodes.reverse();
  // Keep the corners only
  const path = nodes.filter((p, k) => {
    if (k === 0 || k === nodes.length - 1) return true;
    const [ax, ay] = nodes[k - 1];
    const [bx, by] = nodes[k + 1];
    return !((ax === p[0] && bx === p[0]) || (ay === p[1] && by === p[1]));
  });
  return { path, from, to: bestPort };
}

// ------------------------------------------------------------------ labels

interface Label {
  w: number;
  h: number;
  candidates: { box: Box; cost: number }[];
  box: Box;
}

const segmentsOf = (path: [number, number][]) =>
  path.slice(1).map((p, k) => ({ a: path[k], b: p, len: Math.abs(p[0] - path[k][0]) + Math.abs(p[1] - path[k][1]) }));

/** Places beside a pipe: along its segments, on either side, the middle of the longest one first. */
function besidePipe(path: [number, number][], w: number, h: number): Label['candidates'] {
  const gap = 8;
  const out: Label['candidates'] = [];
  const segments = segmentsOf(path);
  const longest = Math.max(...segments.map((s) => s.len));
  for (const { a, b, len } of segments) {
    for (const f of [0.5, 0.35, 0.65, 0.2, 0.8]) {
      const x = a[0] + (b[0] - a[0]) * f;
      const y = a[1] + (b[1] - a[1]) * f;
      const base = Math.abs(f - 0.5) * 20 + (longest - len) / 20;
      if (a[1] === b[1]) {
        out.push({ box: { x: x - w / 2, y: y - gap - h, w, h }, cost: base });
        out.push({ box: { x: x - w / 2, y: y + gap, w, h }, cost: base + 1 });
      } else {
        out.push({ box: { x: x + gap, y: y - h / 2, w, h }, cost: base });
        out.push({ box: { x: x - gap - w, y: y - h / 2, w, h }, cost: base + 1 });
      }
    }
  }
  return out;
}

/** Places around a unit: below, above, then beside it and at its corners. */
function aroundUnit(u: Unit, w: number, h: number): Label['candidates'] {
  const b = bodyOf(u);
  const gap = 5;
  const mid = u.cx - w / 2;
  const below = b.y + b.h + gap;
  const above = b.y - gap - h;
  const right = b.x + b.w + gap + 3;
  const left = b.x - gap - 3 - w;
  const places: [number, number, number][] = [
    [mid, below, 0], [mid, above, 1], [right, u.cy - h / 2, 2], [left, u.cy - h / 2, 2],
    [u.cx + 8, below, 3], [u.cx - 8 - w, below, 3], [u.cx + 8, above, 4], [u.cx - 8 - w, above, 4],
    [right, below - 10, 6], [left, below - 10, 6], [right, above + 10, 6], [left, above + 10, 6],
  ];
  return places.map(([x, y, cost]) => ({ box: { x, y, w, h }, cost }));
}

/** Give every label its cheapest place: off the units, the pipes and the other labels. */
function placeLabels(labels: Label[], bodies: Box[], pipes: [number, number][][]): void {
  const wires = pipes.flatMap((path) =>
    segmentsOf(path).map(({ a, b }) => inflate(
      { x: Math.min(a[0], b[0]), y: Math.min(a[1], b[1]), w: Math.abs(a[0] - b[0]), h: Math.abs(a[1] - b[1]) }, 4)));
  const fixed = new Map<Label, { box: Box; cost: number }[]>();
  for (const l of labels) {
    fixed.set(l, l.candidates.map(({ box, cost }) => {
      let c = cost;
      for (const b of bodies) c += overlap(box, inflate(b, 2)) * 0.5;
      for (const w of wires) c += overlap(box, w) * 0.4;
      return { box, cost: c };
    }));
  }
  const placed = new Set<Label>();
  for (let pass = 0; pass < 3; pass++) {
    for (const l of labels) {
      let best = Infinity;
      for (const { box, cost } of fixed.get(l)!) {
        let c = cost;
        for (const o of labels) if (o !== l && placed.has(o)) c += overlap(inflate(box, 2), o.box) * 0.6;
        if (c < best) {
          best = c;
          l.box = box;
        }
      }
      placed.add(l);
    }
  }
}

// ----------------------------------------------------------------- drawing

function svgEl(tag: string, attrs: Record<string, string | number> = {}, parent?: Element): SVGElement {
  const el = document.createElementNS(SVG_NS, tag);
  for (const [k, v] of Object.entries(attrs)) el.setAttribute(k, String(v));
  parent?.appendChild(el);
  return el;
}

/** The symbol of a unit around the origin; `flow` is the main direction of its fluid (turbines, pumps, valves). */
function drawSymbol(g: Element, u: Unit, flow: Dir): void {
  const { w, h } = u;
  const body = { class: 'cs-body' };
  const ink = { class: 'cs-ink' };
  const turned = () => svgEl('g', { transform: `rotate(${flow * 90})` }, g);
  switch (u.shape) {
    case 'pump': {
      svgEl('circle', { ...body, r: w / 2 }, g);
      svgEl('path', { ...ink, d: `M${-w / 6} ${-w / 2.2} L${w / 2} 0 L${-w / 6} ${w / 2.2}` }, turned());
      break;
    }
    case 'compressor': {
      svgEl('circle', { ...body, r: w / 2 }, g);
      const r = w / 2;
      svgEl('path', { ...ink, d: `M${-r * 0.8} ${-r * 0.6} L${r * 0.94} ${-r * 0.34} M${-r * 0.8} ${r * 0.6} L${r * 0.94} ${r * 0.34}` }, turned());
      break;
    }
    case 'fan': {
      svgEl('circle', { ...body, r: w / 2 }, g);
      const blade = `M0 0 C${w * 0.1} ${-w * 0.2} ${w * 0.28} ${-w * 0.3} ${w * 0.3} ${-w * 0.12} C${w * 0.3} 0 ${w * 0.1} ${w * 0.02} 0 0`;
      for (const a of [0, 120, 240]) svgEl('path', { class: 'cs-ink cs-solid', d: blade, transform: `rotate(${a})` }, g);
      break;
    }
    case 'turbine': {
      // A trapezium that widens with the flow; its box is the same in the four directions
      const t = turned();
      const along = (flow % 2 === 0 ? w : h) / 2;
      const wide = (flow % 2 === 0 ? h : w) / 2;
      svgEl('path', { ...body, d: `M${-along} ${-wide * 0.45} L${along} ${-wide} L${along} ${wide} L${-along} ${wide * 0.45} Z` }, t);
      break;
    }
    case 'valve': {
      svgEl('path', { ...body, d: `M${-w / 2} ${-h / 3} L${w / 2} ${h / 3} L${w / 2} ${-h / 3} L${-w / 2} ${h / 3} Z` }, turned());
      break;
    }
    case 'exchanger': {
      svgEl('rect', { ...body, x: -w / 2, y: -h / 2, width: w, height: h, rx: 6 }, g);
      const z = [-0.5, -0.3, -0.2, 0, 0.2, 0.3, 0.5];
      const y = [0, 0, -0.28, 0.28, -0.28, 0, 0];
      svgEl('path', { ...ink, d: z.map((k, i) => `${i ? 'L' : 'M'}${k * w} ${y[i] * h}`).join(' ') }, g);
      break;
    }
    case 'coil': {
      svgEl('rect', { ...body, x: -w / 2, y: -h / 2, width: w, height: h, rx: 3 }, g);
      svgEl('path', { ...ink, d: `M${-w / 2} ${h / 2} L${w / 2} ${-h / 2}` }, g);
      break;
    }
    case 'tank': {
      svgEl('rect', { ...body, x: -w / 2, y: -h / 2, width: w, height: h, rx: 18 }, g);
      break;
    }
    case 'junction': {
      svgEl('circle', { class: 'cs-body cs-joint', r: 7 }, g);
      break;
    }
    case 'electric': {
      svgEl('circle', { ...body, r: w / 2 }, g);
      svgEl('text', { class: 'cs-sym', 'text-anchor': 'middle', y: 7 }, g).textContent = u.type === 'motor' ? 'M' : 'G';
      break;
    }
    case 'collector': {
      svgEl('path', { ...body, d: `M${-w / 2 + 16} ${-h / 2} L${w / 2} ${-h / 2} L${w / 2 - 16} ${h / 2} L${-w / 2} ${h / 2} Z` }, g);
      for (const k of [-0.22, 0, 0.22]) svgEl('path', { ...ink, d: `M${k * w + 8} ${-h / 2} L${k * w - 8} ${h / 2}` }, g);
      break;
    }
    case 'building': {
      svgEl('path', { ...body, d: `M${-w / 2} ${h / 2} L${-w / 2} ${-h / 6} L0 ${-h / 2} L${w / 2} ${-h / 6} L${w / 2} ${h / 2} Z` }, g);
      break;
    }
    default: {
      svgEl('rect', { ...body, class: `cs-body cs-${u.shape}`, x: -w / 2, y: -h / 2, width: w, height: h, rx: u.shape === 'terminal' ? h / 2 : 6 }, g);
      svgEl('text', { class: 'cs-name', 'text-anchor': 'middle', y: 5 }, g).textContent = u.label;
    }
  }
}

/** Copy the `data-cs-*` bindings and the classes of an element of the page to what is drawn for it. */
function carryBindings(from: Element, to: Element, outline: Element = to): void {
  for (const { name, value } of Array.from(from.attributes)) {
    if (/^data-cs-(fill|stroke|colormap)$/.test(name)) outline.setAttribute(name, value);
    else if (name.startsWith('data-cs-')) to.setAttribute(name, value);
  }
  for (const c of Array.from(from.classList)) to.classList.add(c);
}

function writeItems(g: Element, items: ValueItem[], x: number, y: number, w: number, env: RuntimeEnv): void {
  items.forEach((it, k) => {
    const line = svgEl('text', { x, y: y + k * LINE }, g);
    svgEl('tspan', { class: 'cs-key' }, line).textContent = it.label;
    const val = svgEl('text', { x: x + w, y: y + k * LINE, 'text-anchor': 'end', class: 'cs-num' }, g);
    svgEl('title', {}, line).textContent = it.source;
    env.addUpdater(() => {
      val.textContent = itemText(it);
    });
  });
}

const NAMED_COLORS: Record<string, string> = {
  hot: 'var(--cs-s1)', cold: 'var(--cs-s0)', cycle: 'var(--cs-cycle)', warm: 'var(--cs-cycle)', water: 'var(--cs-s0)',
  air: 'var(--cs-muted)', gas: 'var(--cs-muted)', fuel: 'var(--cs-s2)', heat: 'var(--cs-cycle)', work: 'var(--cs-muted)',
};

// ---------------------------------------------------------------- the element

const cellOf = (el: Element): [number, number] | null => {
  const m = (el.getAttribute('at') ?? '').match(/^\s*(-?\d+)\s*[,; ]\s*(-?\d+)\s*$/);
  return m ? [+m[1], +m[2]] : null;
};

/** The units connected to one of them. */
const neighbours = (host: Element, id: string): string[] =>
  Array.from(host.querySelectorAll('cs-pipe')).flatMap((pipe) => {
    const ends = ['from', 'to'].map((a) => (pipe.getAttribute(a) ?? '').trim().toLowerCase());
    return ends.includes(id.toLowerCase()) ? ends.filter((end) => end !== id.toLowerCase()) : [];
  });

function readUnits(host: Element, env: RuntimeEnv): Map<string, Unit> {
  const units = new Map<string, Unit>();
  const taken = new Set<string>();
  const waiting: { unit: Unit; cell: [number, number] | null }[] = [];
  // The generator of an absorption machine is a vessel, not an electric machine
  const sorption = !!host.querySelector('cs-unit[type="absorber" i]');
  for (const el of Array.from(host.querySelectorAll('cs-unit'))) {
    const id = (el.getAttribute('id') ?? '').trim();
    const where = `<cs-unit id="${id}">`;
    if (!id || units.has(id.toLowerCase())) {
      env.addProblem(id ? `${where}: two units have this id` : '<cs-unit>: an id="…" is needed');
      continue;
    }
    const type = (el.getAttribute('type') ?? 'box').trim().toLowerCase().replace(/[_\s]+/g, '-');
    if (!SHAPES[type]) env.addProblem(`${where}: unknown type "${type}", drawn as a box`);
    const shape = sorption && type === 'generator' ? 'tank' : (SHAPES[type] ?? 'box');
    const label = el.getAttribute('label') ?? id;
    const [width, h] = SIZE[shape];
    const w = width || Math.max(60, roundUp(textWidth(label) + 24, 2 * G));
    const cell = cellOf(el);
    const unit: Unit = {
      id, type, shape, col: 0, row: 0, cx: 0, cy: 0, w, h, label, el, used: new Map(),
      items: parseItems(el.getAttribute('values'), `${where} values`, env),
    };
    units.set(id.toLowerCase(), unit);
    if (cell && !taken.has(cell.join())) {
      [unit.col, unit.row] = cell;
      taken.add(cell.join());
    } else {
      env.addProblem(cell ? `${where}: another unit is at="${cell.join(',')}"` : `${where}: at="column,row" is needed`);
      waiting.push({ unit, cell });
    }
  }
  // A unit without a free place of its own gets the free cell nearest to the one it asks for, else to its neighbours
  for (const { unit, cell } of waiting) {
    const wanted = cell ? [cell] : neighbours(host, unit.id).flatMap((id) => {
      const other = units.get(id);
      return other && !waiting.some((w) => w.unit === other) ? [[other.col, other.row]] : [];
    });
    if (wanted.length === 0) wanted.push([1, 1]);
    const [col, row] = [0, 1].map((k) => Math.round(wanted.reduce((sum, at) => sum + at[k], 0) / wanted.length));
    const free: [number, number][] = [];
    for (let radius = 1; free.length === 0; radius++) {
      for (let c = col - radius; c <= col + radius; c++) {
        for (let r = row - radius; r <= row + radius; r++) if (!taken.has(`${c},${r}`)) free.push([c, r]);
      }
    }
    const distance = ([c, r]: [number, number]) => Math.hypot(c - col, r - row);
    free.sort((a, b) => distance(a) - distance(b));
    [unit.col, unit.row] = free[0];
    taken.add(free[0].join());
  }
  return units;
}

function readPipes(host: Element, units: Map<string, Unit>, env: RuntimeEnv): Pipe[] {
  const pipes: Pipe[] = [];
  for (const el of Array.from(host.querySelectorAll('cs-pipe'))) {
    const ends = ['from', 'to'].map((a) => (el.getAttribute(a) ?? '').trim());
    const where = `<cs-pipe from="${ends[0]}" to="${ends[1]}">`;
    const [from, to] = ends.map((id) => units.get(id.toLowerCase()));
    if (!from || !to || from === to) {
      env.addProblem(`${where}: ${from && from === to ? 'both ends are the same unit' : `no unit "${from ? ends[1] : ends[0]}"`}`);
      continue;
    }
    pipes.push({
      from, to, el, path: [], state: (el.getAttribute('state') ?? '').trim(), color: (el.getAttribute('color') ?? '').trim(),
      items: parseItems(el.getAttribute('values'), `${where} values`, env),
    });
  }
  return pipes;
}

/** The direction of the flow through a unit, from the sides its pipes use. */
function flowThrough(u: Unit, pipes: Pipe[]): Dir {
  const side = (path: [number, number][], atEnd: boolean): Dir => {
    const [p, q] = atEnd ? [path[path.length - 2], path[path.length - 1]] : [path[0], path[1]];
    return (q[0] > p[0] ? 0 : q[0] < p[0] ? 2 : q[1] > p[1] ? 1 : 3) as Dir;
  };
  const out = pipes.filter((p) => p.from === u && p.path.length > 1).map((p) => side(p.path, false));
  const into = pipes.filter((p) => p.to === u && p.path.length > 1).map((p) => side(p.path, true));
  return into.find((d) => out.includes(d)) ?? into[0] ?? out[0] ?? 0;
}

/** Where each state point is, from the pipes of the schematics: "2" → "Compressor → Condenser". Names the rows of <cs-table>. */
export const statePlaces = new Map<string, string>();

export function setupSchematic(host: HTMLElement, env: RuntimeEnv): void {
  const units = readUnits(host, env);
  const pipes = readPipes(host, units, env);
  for (const p of pipes) {
    if (p.state && p.from.label && p.to.label && !statePlaces.has(p.state)) statePlaces.set(p.state, `${p.from.label} → ${p.to.label}`);
  }
  host.textContent = '';
  if (units.size === 0) {
    env.addProblem('<cs-schematic>: it has no <cs-unit>');
    return;
  }
  const all = [...units.values()];

  // Sizes of the labels, then the pitch of the grid that leaves room for them
  const chipSize = (p: Pipe): [number, number] => {
    const badge = p.state ? Math.max(20, textWidth(p.state) + 8) : 0;
    const w = Math.max(0, ...p.items.map(itemWidth));
    return [badge + (badge && w ? 6 : 0) + (w ? w + 12 : 0), Math.max(p.state ? 20 : 0, p.items.length * LINE + (w ? 6 : 0))];
  };
  const named = (u: Unit) => (u.shape === 'box' || u.shape === 'terminal' ? '' : u.label);
  const noteSize = (u: Unit): [number, number] => [
    Math.max(textWidth(named(u)) * 1.05, ...u.items.map(itemWidth), 0),
    (named(u) ? LINE : 0) + u.items.length * LINE,
  ];
  const chips = pipes.map(chipSize);
  const notes = all.map(noteSize);
  const gapX = Math.max(70, ...chips.map((c) => c[0] + 24));
  const gapY = Math.max(50, ...chips.map((c) => c[1])) + Math.max(0, ...notes.map((n) => n[1]));
  // The place of each row and column; those nobody uses take no room
  const places = (key: 'col' | 'row', size: 'w' | 'h', gap: number): Map<number, number> => {
    const out = new Map<number, number>();
    let at = 0;
    let before = 0;
    for (const k of [...new Set(all.map((u) => u[key]))].sort((a, b) => a - b)) {
      const here = Math.max(...all.filter((u) => u[key] === k).map((u) => u[size])) / 2;
      if (out.size > 0) at += roundUp(before + gap + here, 2 * G);
      out.set(k, at);
      before = here;
    }
    return out;
  };
  const columns = places('col', 'w', gapX);
  const rows = places('row', 'h', gapY);
  for (const u of all) {
    u.cx = columns.get(u.col)!;
    u.cy = rows.get(u.row)!;
  }

  // The pipes, the shortest connections first: they have the fewest ways to go
  const margin = 8 * G;
  const half = roundUp(Math.max(...all.map((u) => Math.max(u.w, u.h))) / 2, G) + margin;
  const lattice = new Lattice(-half, -half, Math.max(...columns.values()) + 2 * half, Math.max(...rows.values()) + 2 * half);
  for (const u of all) lattice.block(inflate(bodyOf(u), G));
  const span = (p: Pipe) => Math.abs(p.from.cx - p.to.cx) + Math.abs(p.from.cy - p.to.cy);
  for (const p of [...pipes].sort((a, b) => span(a) - span(b))) {
    const found = route(lattice, p.from, p.to);
    if (!found) {
      p.path = [[p.from.cx, p.from.cy], [p.to.cx, p.to.cy]];
      continue;
    }
    p.path = found.path;
    lattice.occupy(p.path);
    for (const [u, port] of [[p.from, found.from], [p.to, found.to]] as const) {
      u.used.set(port.key, (u.used.get(port.key) ?? 0) + 1);
    }
  }

  // The labels
  const noteLabels = all.map((u, k): Label => ({
    w: notes[k][0], h: notes[k][1], candidates: aroundUnit(u, notes[k][0], notes[k][1]), box: bodyOf(u),
  }));
  const chipLabels = pipes.map((p, k): Label => ({
    w: chips[k][0], h: chips[k][1], candidates: besidePipe(p.path, chips[k][0], chips[k][1]), box: { x: 0, y: 0, w: 0, h: 0 },
  }));
  const shown = [...noteLabels, ...chipLabels].filter((l) => l.h > 0);
  placeLabels(shown, all.map(bodyOf), pipes.map((p) => p.path));

  // The drawing: pipes under the units, labels on top
  const boxes = [...all.map(bodyOf), ...shown.map((l) => l.box), ...pipes.flatMap((p) => p.path.map(([x, y]) => ({ x, y, w: 0, h: 0 })))];
  const pad = 12;
  const x0 = Math.min(...boxes.map((b) => b.x)) - pad;
  const y0 = Math.min(...boxes.map((b) => b.y)) - pad;
  const width = Math.max(...boxes.map((b) => b.x + b.w)) + pad - x0;
  const height = Math.max(...boxes.map((b) => b.y + b.h)) + pad - y0;
  const svg = svgEl('svg', { viewBox: `${x0} ${y0} ${width} ${height}`, role: 'img', 'aria-label': host.getAttribute('label') ?? 'Schematic' }, host) as SVGSVGElement;
  // Readable on a phone (it scrolls sideways), not oversized on a wide screen
  svg.style.minWidth = `${Math.round(width * 0.7)}px`;
  svg.style.maxWidth = `${Math.round(width * 1.15)}px`;

  // A pipe takes the colour of its temperature, on a scale common to the schematic, unless it has its own
  const temperatures = pipes.map((p) => (p.color ? undefined : p.items.find((it) => it.unit === 'C')));
  const scaleOfT = () => {
    const known = temperatures.map((t) => t?.value() ?? NaN).filter(Number.isFinite);
    const lo = Math.min(...known);
    const hi = Math.max(...known);
    return known.length > 0 ? parseColormap(`${lo}:#2563eb,${hi > lo ? hi : lo + 1}:#dc2626`) : null;
  };
  pipes.forEach((p, k) => {
    const g = svgEl('g', { class: 'cs-pipe' }, svg);
    carryBindings(p.el, g);
    const inside = (u: Unit, [x, y]: [number, number]): [number, number] =>
      [x + Math.sign(u.cx - x) * (Math.abs(u.cx - x) >= u.w / 2 ? u.w / 3 : 0), y + Math.sign(u.cy - y) * (Math.abs(u.cy - y) >= u.h / 2 ? u.h / 3 : 0)];
    const n = p.path.length;
    const pts = [inside(p.from, p.path[0]), ...p.path, inside(p.to, p.path[n - 1])];
    const line = svgEl('path', { class: /^(heat|work)$/i.test(p.color) ? 'cs-line cs-energy' : 'cs-line', d: pts.map(([x, y], i) => `${i ? 'L' : 'M'}${x} ${y}`).join(' ') }, g);
    // The arrow, in the middle of the longest segment
    const s = segmentsOf(p.path).reduce((a, b) => (b.len > a.len ? b : a));
    const angle = (Math.atan2(s.b[1] - s.a[1], s.b[0] - s.a[0]) * 180) / Math.PI;
    const arrow = svgEl('path', {
      class: 'cs-arrow', d: 'M-7 -8 L8 0 L-7 8 Z',
      transform: `translate(${(s.a[0] + s.b[0]) / 2} ${(s.a[1] + s.b[1]) / 2}) rotate(${angle})`,
    }, g);
    const paint = (c: string) => {
      line.style.stroke = c;
      arrow.style.fill = c;
    };
    if (temperatures[k]) {
      env.addUpdater(() => {
        const stops = scaleOfT();
        paint(stops ? sampleColormap(stops, temperatures[k]!.value()) : 'var(--cs-muted)');
      });
    } else {
      paint(NAMED_COLORS[p.color.toLowerCase()] ?? (p.color || 'var(--cs-muted)'));
    }
  });

  all.forEach((u, k) => {
    const g = svgEl('g', { class: 'cs-unit' }, svg);
    const place = svgEl('g', { transform: `translate(${u.cx} ${u.cy})` }, g);
    drawSymbol(place, u, flowThrough(u, pipes));
    carryBindings(u.el, g, place.querySelector('.cs-body') ?? g);
    const level = u.el.getAttribute('level');
    if (level) drawLevel(place, u, level, env);
    const { box, h } = noteLabels[k];
    if (h <= 0) return;
    const name = named(u);
    const text = svgEl('g', { class: 'cs-note' }, g);
    let y = box.y + 12;
    if (name) {
      svgEl('text', { class: 'cs-name', x: box.x + box.w / 2, y, 'text-anchor': 'middle' }, text).textContent = name;
      y += LINE;
    }
    const w = Math.max(0, ...u.items.map(itemWidth));
    writeItems(text, u.items, box.x + (box.w - w) / 2, y, w, env);
  });

  pipes.forEach((p, k) => {
    const { box, h } = chipLabels[k];
    if (h <= 0) return;
    const g = svgEl('g', { class: 'cs-chip' }, svg);
    carryBindings(p.el, g);
    let x = box.x;
    if (p.items.length > 0) svgEl('rect', { x: box.x, y: box.y, width: box.w, height: box.h, rx: 6 }, g);
    if (p.state) {
      const bw = Math.max(20, textWidth(p.state) + 8);
      const ox = p.items.length > 0 ? 4 : 0;
      svgEl('rect', { class: 'cs-badge', x: x + ox, y: box.y + box.h / 2 - 10, width: bw, height: 20, rx: 10 }, g);
      svgEl('text', { class: 'cs-badge-text', x: x + ox + bw / 2, y: box.y + box.h / 2 + 5, 'text-anchor': 'middle' }, g).textContent = p.state;
      x += bw + 6;
    }
    writeItems(g, p.items, x + 6, box.y + 15, box.x + box.w - x - 12, env);
  });
}

/** The liquid of a tank: `level` is an expression between 0 and 1. */
function drawLevel(g: Element, u: Unit, source: string, env: RuntimeEnv): void {
  try {
    const { fn, names } = compileExpression(source);
    for (const n of names) if (!env.known(n)) env.addProblem(`<cs-unit id="${u.id}" level>: unknown variable "${n}"`);
    const inner = { w: u.w - 8, h: u.h - 8 };
    const liquid = svgEl('rect', { class: 'cs-liquid', x: -inner.w / 2, width: inner.w, rx: 14 }, g);
    env.addUpdater(() => {
      const f = Math.min(1, Math.max(0, fn(env.value) || 0));
      liquid.setAttribute('y', String(inner.h / 2 - f * inner.h));
      liquid.setAttribute('height', String(f * inner.h));
    });
  } catch (e) {
    env.addProblem(`<cs-unit id="${u.id}" level>: ${(e as Error).message}`);
  }
}

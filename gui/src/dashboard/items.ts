/**
 * The value lists of `<cs-unit>`, `<cs-pipe>` and `<cs-table>`: `T[2], P[2] in bar, Power: W_dot in kW`.
 * Each item is `[label:] expression [in unit]`. Without a unit the value is shown in the usual engineering
 * unit (Pa → bar, J/kg → kJ/kg, W → kW from 1 kW), so that a page does not have to say it.
 */

import { compileExpression, splitList } from './expr';
import type { RuntimeEnv } from './types';
import { canonicalUnit, prettyUnit, unitScale } from './units';

export interface ValueItem {
  /** Short label: the given one, or the symbol of the variable (`P[2]` → `P`, `Q_dot_ev` → `Q̇`). */
  label: string;
  /** The expression as written. */
  source: string;
  /** The formatted value, and its unit as shown (it can change with the size of the value). */
  read: () => { number: string; unit: string };
  /** The value in the model's unit. */
  value: () => number;
  /** The model's unit of a plain variable, in canonical form. */
  unit: string;
}

const AUTO_UNIT: Record<string, string> = { Pa: 'bar', 'J/kg': 'kJ/kg', 'J/kg-K': 'kJ/kg-K' };
const DOTTED: Record<string, string> = { m: 'ṁ', M: 'Ṁ', Q: 'Q̇', W: 'Ẇ', V: 'V̇', C: 'Ċ' };
const GREEK: Record<string, string> = {
  alpha: 'α', beta: 'β', gamma: 'γ', delta: 'δ', epsilon: 'ε', eta: 'η', theta: 'θ', lambda: 'λ', mu: 'μ', rho: 'ρ',
  sigma: 'σ', tau: 'τ', phi: 'φ', psi: 'ψ', omega: 'ω',
};

/** The symbol of a variable name: its part before the index or the first subscript. */
export function symbolOf(name: string): string {
  const dotted = name.match(/^([A-Za-z])_dot/i);
  if (dotted) return DOTTED[dotted[1]] ?? dotted[1];
  const base = name.replace(/\[.*$/, '').split('_')[0].replace(/^DELTA/i, 'Δ');
  return GREEK[base.toLowerCase()] ?? (base || name);
}

const isName = (src: string) => /^[A-Za-z_][\w$#]*(\[[^\]]*\])?$/.test(src);

export function parseItems(spec: string | null, where: string, env: RuntimeEnv): ValueItem[] {
  const items: ValueItem[] = [];
  for (const part of splitList((spec ?? '').replace(/;/g, ','))) {
    if (!part) continue;
    const labelled = part.match(/^([^:]+):\s*(.+)$/);
    let source = (labelled ? labelled[2] : part).trim();
    const withUnit = source.match(/^(.+?)\s+in\s+(\S+)$/i);
    if (withUnit) source = withUnit[1].trim();
    source = source.replace(/\s*\[\s*/g, '[').replace(/\s+\]/g, ']');
    const plain = isName(source);
    const label = labelled ? labelled[1].trim() : plain ? symbolOf(source) : source;

    if (plain && env.getVar(source)?.type === 'string') {
      items.push({ label, source, unit: '', value: () => NaN, read: () => ({ number: env.stringValue(source) || '—', unit: '' }) });
      continue;
    }
    let value: () => number;
    try {
      const { fn, names } = compileExpression(source);
      for (const n of names) if (!env.known(n)) env.addProblem(`${where}: unknown variable "${n}"`);
      value = () => fn(env.value);
    } catch (e) {
      env.addProblem(`${where}: ${(e as Error).message}`);
      continue;
    }
    const from = plain ? env.unitsOf(source) : '';
    const canonical = plain ? canonicalUnit(from) : '';
    const asked = withUnit ? withUnit[2] : AUTO_UNIT[canonical];
    const fixed = plain ? unitScale(from, asked, source, env.addProblem) : { scale: 1, unit: asked ?? '' };
    items.push({
      label,
      source,
      unit: canonical,
      value,
      read: () => {
        const v = value();
        const power = !asked && canonical === 'W' ? Math.abs(v) : 0;
        const { scale, unit } = power >= 1e7 ? { scale: 1e-6, unit: 'MW' } : power >= 1000 ? { scale: 1e-3, unit: 'kW' } : fixed;
        return { number: env.format(v * scale), unit: prettyUnit(unit) };
      },
    });
  }
  // Two values with the same symbol are told apart by their names
  for (const it of items) {
    if (it.label === symbolOf(it.source) && items.some((o) => o !== it && o.label === it.label)) {
      for (const o of items) if (o !== it && o.label === it.label) o.label = o.source;
      it.label = it.source;
    }
  }
  return items;
}

/** The value of an item with its unit. */
export function itemText(item: ValueItem): string {
  const { number, unit } = item.read();
  return unit ? `${number} ${unit}` : number;
}

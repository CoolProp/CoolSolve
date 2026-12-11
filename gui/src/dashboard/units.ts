/**
 * Unit display formatting and scale-factor conversions for dashboards.
 * CoolSolve model values are in fixed SI units (Pa, J, W, kg, m, °C).
 */

const UNIT_SCALE: Record<string, number> = {
  'Pa>kPa': 1e-3,
  'Pa>bar': 1e-5,
  'Pa>MPa': 1e-6,
  'J/kg>kJ/kg': 1e-3,
  'J/kg-K>kJ/kg-K': 1e-3,
  'J>kJ': 1e-3,
  'J>MJ': 1e-6,
  'W>kW': 1e-3,
  'W>MW': 1e-6,
  'kg/s>g/s': 1e3,
  'kg>g': 1e3,
  'kg>mg': 1e6,
  'm^3>cm3': 1e6,
  'm^3>L': 1e3,
  'm>mm': 1e3,
  'm>cm': 1e2,
  '->%': 100,
};

/** Normalize common spelling variants of CoolSolve units to canonical lookup keys. */
export function canonicalUnit(u: string | null | undefined): string {
  if (!u) return '-';
  let s = u.trim();
  if (s.startsWith('[') && s.endsWith(']')) s = s.slice(1, -1).trim();
  if (!s) return '-';
  s = s.replace(/³/g, '^3').replace(/²/g, '^2');
  s = s.replace(/^cm\^3$/i, 'cm3');
  s = s.replace(/J\/\(kg[·*\-\s]K\)/g, 'J/kg-K').replace(/J\/kg\/K/g, 'J/kg-K');
  s = s.replace(/kJ\/\(kg[·*\-\s]K\)/g, 'kJ/kg-K').replace(/kJ\/kg\/K/g, 'kJ/kg-K');
  return s;
}

/** Format a unit string for human display (`m^3` → `m³`, `cm3` → `cm³`, `-` → empty). */
export function prettyUnit(u: string | null | undefined): string {
  if (!u || u === '-') return '';
  let s = u.trim();
  if (s.startsWith('[') && s.endsWith(']')) s = s.slice(1, -1).trim();
  if (!s || s === '-') return '';
  return s.replace(/\^2/g, '²').replace(/\^3/g, '³').replace(/cm3/g, 'cm³');
}

/**
 * Compute the multiplicative factor from model unit `from` to display unit `to`.
 * Records a binding problem if no built-in conversion exists.
 */
export function unitScale(
  from: string | null | undefined,
  to: string | null | undefined,
  name: string,
  addProblem: (msg: string) => void,
): number {
  if (!to) return 1;
  const cFrom = canonicalUnit(from);
  const cTo = canonicalUnit(to);
  if (cTo === cFrom) return 1;
  const s = UNIT_SCALE[`${cFrom}>${cTo}`];
  if (s === undefined) {
    addProblem(`unit "${to}" of ${name}: no conversion from "${from || 'no unit'}" (use scale="…")`);
    return 1;
  }
  return s;
}

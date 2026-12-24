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
  s = s.replace(/^cm\^3$/i, 'cm3').replace(/^(°C|degC)$/, 'C').replace(/^l$/, 'L');
  // J/kg·K, J/(kg*K), J/kg/K and their kJ forms
  return s.replace(/J\/(?:\(kg[·*\-\s]K\)|kg[·*/]K)/g, 'J/kg-K');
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
 * Factor from the model unit `from` to the display unit `to`, and the unit of the scaled number:
 * `from` when there is no conversion (also recorded as a binding problem).
 */
export function unitScale(
  from: string | null | undefined,
  to: string | null | undefined,
  name: string,
  addProblem: (msg: string) => void,
): { scale: number; unit: string } {
  const own = from ?? '';
  if (!to) return { scale: 1, unit: own };
  const cFrom = canonicalUnit(from);
  const cTo = canonicalUnit(to);
  if (cTo === cFrom) return { scale: 1, unit: to };
  const scale = UNIT_SCALE[`${cFrom}>${cTo}`];
  if (scale !== undefined) return { scale, unit: to };
  addProblem(`unit "${to}" of ${name}: no conversion from "${from || 'no unit'}" (use scale="…")`);
  return { scale: 1, unit: own };
}

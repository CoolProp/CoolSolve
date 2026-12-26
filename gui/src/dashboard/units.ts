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
  'J>kWh': 1 / 3.6e6,
  'J>MWh': 1 / 3.6e9,
  's>min': 1 / 60,
  's>h': 1 / 3600,
  's>d': 1 / 86400,
  'kg/s>kg/h': 3600,
  'm^3/s>L/s': 1e3,
  'm^3/s>m^3/h': 3600,
  '->%': 100,
  'kg/kg>g/kg': 1e3,
};

/** Units of the numbers of a model, for a variable whose unit the model does not say. */
const SI_UNITS = new Set([
  ...Object.keys(UNIT_SCALE).map((key) => key.split('>')[0]),
  'C', 'K', 'm^2', 'm/s', 'N', 'kg/m^3', 'm^3/kg', 'W/K', 'K/W', 'J/K', 'W/m^2', 'W/m^2-K', 'W/m-K', 'Pa-s',
  'A', 'V', 'ohm', 'Ω', 'Hz', 'rad', 'deg', 'rad/s', 'rpm', 'N-m', 'mol',
]);

/** Normalize common spelling variants of CoolSolve units to canonical lookup keys. */
export function canonicalUnit(u: string | null | undefined): string {
  if (!u) return '-';
  let s = u.trim();
  if (s.startsWith('[') && s.endsWith(']')) s = s.slice(1, -1).trim();
  if (!s) return '-';
  s = s.replace(/³/g, '^3').replace(/²/g, '^2');
  // kg water/kg dry air, kg/s dry air
  s = s.replace(/\s+(?:dry|moist|humid|water|air|vapou?r|steam|gas|fuel)\b/gi, '');
  // mass %, vol. %: the same number in %
  s = s.replace(/^(?:mass|weight|wt|vol(?:ume)?|mol(?:e|ar)?)\.?[\s-]*%$/i, '%');
  s = s.replace(/^cm\^3$/i, 'cm3').replace(/^(°C|degC)$/, 'C').replace(/^l$/, 'L');
  // J/kg·K, J/(kg*K), J/kg/K and their kJ forms
  s = s.replace(/J\/(?:\(kg[·*\-\s](?:K|°?C)\)|kg[·*/-](?:K|°?C)(?![a-z]))/g, 'J/kg-K');
  // Per degree: a difference of temperature is the same in °C and K
  return s.replace(/([/·*-])(?:°C|degC|C)(?![A-Za-z])/g, '$1K').replace(/^(?:°C|degC|C)\//, 'K/');
}

/** Format a unit string for human display (`m^3` → `m³`, `cm3` → `cm³`, `-` → empty). */
export function prettyUnit(u: string | null | undefined): string {
  if (!u || u === '-') return '';
  let s = u.trim();
  if (s.startsWith('[') && s.endsWith(']')) s = s.slice(1, -1).trim();
  if (!s || s === '-') return '';
  if (s === 'C' || s === 'degC') return '°C';
  return s.replace(/\^2/g, '²').replace(/\^3/g, '³').replace(/cm3/g, 'cm³');
}

/**
 * Factor from the model unit `from` to the display unit `to`, and the unit of the scaled number:
 * `from` when there is no conversion (also recorded as a binding problem). A variable without a unit is in SI.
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
  if (!own.trim()) {
    const si = [...SI_UNITS].find((unit) => unit === cTo || UNIT_SCALE[`${unit}>${cTo}`] !== undefined);
    if (si) return { scale: si === cTo ? 1 : UNIT_SCALE[`${si}>${cTo}`], unit: to };
  }
  addProblem(`unit "${to}" of ${name}: no conversion from "${from || 'no unit'}" (use scale="…")`);
  return { scale: 1, unit: own };
}

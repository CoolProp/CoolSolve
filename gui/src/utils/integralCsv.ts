/**
 * integralCsv.ts — the integral trajectory restored from a ZIP bundle, whose columnar JSON is not
 * kept: the CSV text (header row, then numeric rows) read back into a table.
 */

import type { IntegralTableData } from '../api/types';

/** Split at the commas outside `"..."` and `[...]`: the column `T[1,2]` is one cell. */
function splitCsvLine(line: string): string[] {
  const out: string[] = [];
  let cur = '';
  let inQuote = false;
  let depth = 0;
  for (const ch of line) {
    if (ch === '"') {
      inQuote = !inQuote;
      continue;
    }
    if (!inQuote) {
      if (ch === '[') depth++;
      else if (ch === ']' && depth > 0) depth--;
      else if (ch === ',' && depth === 0) {
        out.push(cur.trim());
        cur = '';
        continue;
      }
    }
    cur += ch;
  }
  out.push(cur.trim());
  return out;
}

/** Parse a trajectory CSV; null when it has no data row. */
export function parseIntegralCsv(csv: string, csvName: string): IntegralTableData | null {
  const lines = csv.split(/\r?\n/).filter((l) => l.trim().length > 0);
  if (lines.length < 2) return null;
  const columns = splitCsvLine(lines[0]);
  const data: Record<string, number[]> = {};
  for (const col of columns) data[col] = [];
  for (const line of lines.slice(1)) {
    const cells = splitCsvLine(line);
    columns.forEach((col, c) => {
      const v = cells[c] ? Number(cells[c]) : NaN;
      data[col].push(Number.isFinite(v) ? v : NaN);
    });
  }
  return { integrationVar: columns[0], columns, data, numRows: lines.length - 1, csvName };
}

/**
 * templates.ts — Four model-aware starter HTML dashboard templates (§4.3 Route 2)
 * and a helper that unwraps fenced ```html blocks pasted from an LLM assistant.
 */

import type { DiagramDefinition, IntegralTableData, VariableInfo } from '../api/types';

export type TemplateKind = 'blank' | 'schematic' | 'animation' | 'diagram';

export interface TemplateModelContext {
  modelName: string;
  variables: VariableInfo[];
  diagrams: DiagramDefinition[];
  integralTable: IntegralTableData | null;
}

export interface DashboardTemplateOption {
  id: TemplateKind;
  title: string;
  description: string;
}

export const DASHBOARD_TEMPLATES: DashboardTemplateOption[] = [
  {
    id: 'blank',
    title: 'Blank page',
    description: 'Header, solve status, model inputs, action buttons, and key output values.',
  },
  {
    id: 'schematic',
    title: 'Values on a schematic',
    description: 'Responsive <cs-stage> canvas with starter SVG layout and placed value badges (press L to drag).',
  },
  {
    id: 'animation',
    title: 'Animation of an integral model',
    description: 'Playback controls (<cs-player>), live trajectory chart with cursor, and animated indicator.',
  },
  {
    id: 'diagram',
    title: 'Cycle with a saved diagram',
    description: 'Inputs, KPI cards, and a CoolPlot thermodynamic diagram (<cs-plot ref="...">).',
  },
];

function escapeHtml(s: string): string {
  return s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
}

/**
 * Extract the page from a full LLM reply pasted into the Add Dashboard dialog: a block fenced as
 * html (the closing fence may be missing), else a block or the tail of the text holding a page.
 */
export function extractHtmlFromLlmAnswer(raw: string): string {
  const text = raw.trim();
  const page = /<!doctype html|<html[\s>]/i;
  const start = text.search(page);
  if (start === 0) return text;
  const html = text.match(/```html?[ \t]*\r?\n([\s\S]*?)(?:```|$)/i)?.[1];
  if (html) return html.trim();
  const blocks = [...text.matchAll(/```[\w-]*[ \t]*\r?\n([\s\S]*?)(?:```|$)/g)].map((m) => m[1]);
  const block = blocks.find((b) => page.test(b)) ?? (start < 0 ? blocks[0] : undefined);
  return (block ?? (start > 0 ? text.slice(start) : text)).trim();
}

function buildInputMarkup(vars: VariableInfo[], maxCount = 6): string {
  const numericInputs = vars.filter((v) => v.isImposed).slice(0, maxCount);
  if (numericInputs.length === 0) {
    return '      <!-- Add <cs-input name="..."></cs-input> for directly defined constant inputs -->';
  }
  return numericInputs
    .map((v) => `      <cs-input name="${escapeHtml(v.name)}" label="${escapeHtml(v.name)}"></cs-input>`)
    .join('\n');
}

function buildOutputMarkup(vars: VariableInfo[], maxCount = 8): string {
  const outputs = vars.filter((v) => !v.isImposed).slice(0, maxCount);
  const chosen = outputs.length > 0 ? outputs : vars.slice(0, maxCount);
  if (chosen.length === 0) {
    return '      <!-- Add <cs-value name="..."></cs-value> for model variables -->';
  }
  return chosen
    .map((v) => `      <cs-value name="${escapeHtml(v.name)}" label="${escapeHtml(v.name)}" decimals="3"></cs-value>`)
    .join('\n');
}

/** Generate a ready-to-edit HTML dashboard pre-populated with the model's real variable names. */
export function generateDashboardTemplate(kind: TemplateKind, ctx: TemplateModelContext): string {
  const title = ctx.modelName || 'CoolSolve dashboard';
  const inputsMarkup = buildInputMarkup(ctx.variables);
  const outputsMarkup = buildOutputMarkup(ctx.variables);

  const head = `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="coolsolve-dashboard" content="1">
<title>${escapeHtml(title)}</title>
<style>
  body { margin: 0; font: 14px/1.45 system-ui, sans-serif; background: var(--cs-bg); color: var(--cs-fg); }
  header { display: flex; flex-wrap: wrap; align-items: baseline; gap: .5em 1em; padding: 14px 18px 6px; }
  h1 { font-size: 1.25em; margin: 0; }
  h2 { font-size: 1em; margin: 0 0 10px; }
  main { display: grid; grid-template-columns: repeat(auto-fit, minmax(290px, 1fr)); gap: 14px; padding: 10px 18px 18px; }
  .card { background: var(--cs-card); border: 1px solid var(--cs-line); border-radius: 10px; padding: 14px; }
  .inputs, .kpi { display: grid; gap: 8px; }
  .kpi { grid-template-columns: repeat(auto-fit, minmax(140px, 1fr)); }
  .kpi cs-value { display: flex; flex-direction: column; gap: 2px; }
  .kpi .cs-num { font-size: 1.25em; font-weight: 600; }
  .buttons { display: flex; flex-wrap: wrap; gap: 8px; margin-top: 12px; }
  .badge { background: color-mix(in srgb, var(--cs-card) 90%, transparent); border: 1px solid var(--cs-line); border-radius: 6px; padding: 4px 8px; }
</style>
</head>
<body>
<cs-dashboard autosolve="false" theme="auto"></cs-dashboard>

<header>
  <h1>${escapeHtml(title)}</h1>
  <cs-status></cs-status>
</header>`;

  if (kind === 'blank') {
    return `${head}

<main>
  <section class="card">
    <h2>Inputs</h2>
    <div class="inputs">
${inputsMarkup}
    </div>
    <div class="buttons">
      <cs-button action="solve"></cs-button>
      <cs-button action="update-guesses"></cs-button>
      <cs-button action="reset-inputs"></cs-button>
    </div>
  </section>

  <section class="card">
    <h2>Results</h2>
    <div class="kpi">
${outputsMarkup}
    </div>
  </section>
</main>

<script src="coolsolve-dashboard.js"></script>
</body>
</html>
`;
  }

  if (kind === 'schematic') {
    const placed = (ctx.variables.filter((v) => !v.isImposed).slice(0, 4).length > 0
      ? ctx.variables.filter((v) => !v.isImposed).slice(0, 4)
      : ctx.variables.slice(0, 4));
    const coords = [
      [180, 120],
      [720, 120],
      [720, 340],
      [180, 340],
    ];
    const placedMarkup = placed
      .map(
        (v, idx) =>
          `      <cs-value class="badge" x="${coords[idx][0]}" y="${coords[idx][1]}" anchor="center" name="${escapeHtml(v.name)}" label="${escapeHtml(v.name)}" decimals="2"></cs-value>`,
      )
      .join('\n');

    return `${head}

<main>
  <section class="card" style="grid-column: 1 / -1;">
    <!-- Press L on the dashboard to toggle the layout helper and drag labels into place -->
    <cs-stage width="900" height="460">
      <svg width="900" height="460" viewBox="0 0 900 460" aria-label="System schematic">
        <rect x="60" y="60" width="780" height="340" rx="16" fill="none" stroke="var(--cs-line)" stroke-width="3"/>
        <rect x="360" y="180" width="180" height="100" rx="10" fill="var(--cs-card)" stroke="var(--cs-muted)" stroke-width="2"/>
        <text x="450" y="235" text-anchor="middle" fill="var(--cs-muted)" font-size="16" font-weight="600">Component</text>
      </svg>
${placedMarkup}
    </cs-stage>
  </section>

  <section class="card">
    <h2>Inputs</h2>
    <div class="inputs">
${inputsMarkup}
    </div>
    <div class="buttons">
      <cs-button action="solve"></cs-button>
      <cs-button action="update-guesses"></cs-button>
    </div>
  </section>
</main>

<script src="coolsolve-dashboard.js"></script>
</body>
</html>
`;
  }

  if (kind === 'animation') {
    const xVar = ctx.integralTable?.integrationVar ?? 't';
    const yCols = (ctx.integralTable?.columns ?? []).filter((c) => c !== xVar).slice(0, 2);
    const yVar = yCols[0] || ctx.variables[0]?.name || 'y';
    return `${head}

<main>
  <section class="card">
    <h2>Trajectory</h2>
    <cs-plot title="${escapeHtml(yVar)} vs ${escapeHtml(xVar)}" x="${escapeHtml(xVar)}" y="${escapeHtml(yVar)}" cursor></cs-plot>
  </section>

  <section class="card">
    <h2>Live values</h2>
    <div class="kpi">
      <cs-value name="${escapeHtml(xVar)}" label="${escapeHtml(xVar)}" decimals="2"></cs-value>
      <cs-value name="${escapeHtml(yVar)}" label="${escapeHtml(yVar)}" decimals="3"></cs-value>
    </div>
    <div class="buttons">
      <cs-button action="solve"></cs-button>
    </div>
  </section>

  <section class="card" style="grid-column: 1 / -1;">
    <cs-player duration="10"></cs-player>
  </section>
</main>

<script src="coolsolve-dashboard.js"></script>
</body>
</html>
`;
  }

  // kind === 'diagram'
  const firstDiag = ctx.diagrams[0]?.name;
  const plotTag = firstDiag
    ? `<cs-plot ref="${escapeHtml(firstDiag)}" width="640" height="440"></cs-plot>`
    : '<!-- Save a diagram from the Diagrams tab first, then reference it here: <cs-plot ref="ph"></cs-plot> -->';

  return `${head}

<main>
  <section class="card">
    <h2>Thermodynamic diagram</h2>
    ${plotTag}
  </section>

  <section class="card">
    <h2>Inputs &amp; KPIs</h2>
    <div class="inputs">
${inputsMarkup}
    </div>
    <div class="buttons">
      <cs-button action="solve"></cs-button>
      <cs-button action="update-guesses"></cs-button>
    </div>
    <div class="kpi" style="margin-top: 14px;">
${outputsMarkup}
    </div>
  </section>
</main>

<script src="coolsolve-dashboard.js"></script>
</body>
</html>
`;
}

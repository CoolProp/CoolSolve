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
    description: 'Flow diagram drawn from its units and pipes (<cs-schematic>), inputs, and key output values.',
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

/** The first results of the model, or its first variables when all are inputs. */
function mainOutputs(vars: VariableInfo[], maxCount: number): VariableInfo[] {
  const outputs = vars.filter((v) => !v.isImposed);
  return (outputs.length > 0 ? outputs : vars).slice(0, maxCount);
}

const DISPLAY_UNITS: Record<string, string> = { Pa: 'bar', W: 'kW', J: 'kJ', 'J/kg': 'kJ/kg', 'J/kg-K': 'kJ/kg-K' };

function buildOutputMarkup(vars: VariableInfo[], maxCount = 8): string {
  const chosen = mainOutputs(vars, maxCount);
  if (chosen.length === 0) {
    return '      <!-- Add <cs-value name="..."></cs-value> for model variables -->';
  }
  return chosen
    .map((v) => {
      const unit = DISPLAY_UNITS[v.units] ? ` unit="${DISPLAY_UNITS[v.units]}"` : '';
      return `      <cs-value name="${escapeHtml(v.name)}" label="${escapeHtml(v.name)}"${unit}></cs-value>`;
    })
    .join('\n');
}

/** Generate a ready-to-edit HTML dashboard pre-populated with the model's real variable names. */
export function generateDashboardTemplate(kind: TemplateKind, ctx: TemplateModelContext): string {
  const title = escapeHtml(ctx.modelName || 'CoolSolve dashboard');
  const card = (size: string, heading: string, body: string) => `  <section class="cs-card${size && ` ${size}`}">
    <h2>${heading}</h2>
${body}
  </section>`;
  const inputs = card('cs-third', 'Inputs', `    <div class="cs-inputs">
${buildInputMarkup(ctx.variables)}
    </div>
    <div class="cs-buttons">
      <cs-button action="solve"></cs-button>
      <cs-button action="update-guesses"></cs-button>
      <cs-button action="reset-inputs"></cs-button>
    </div>`);
  const results = card('cs-two-thirds', 'Results', `    <div class="cs-list">
${buildOutputMarkup(ctx.variables)}
    </div>`);
  const page = (...cards: string[]) => `<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="coolsolve-dashboard" content="1">
<title>${title}</title>
</head>
<body>
<cs-dashboard autosolve="false" theme="auto"></cs-dashboard>

<header class="cs-header">
  <h1>${title}</h1>
  <cs-status></cs-status>
</header>

<main class="cs-page">
${cards.join('\n\n')}
</main>

<script src="coolsolve-dashboard.js"></script>
</body>
</html>
`;

  if (kind === 'schematic') {
    const [a, b, c, d] = mainOutputs(ctx.variables, 4).map((v) => ` values="${escapeHtml(v.name)}"`);
    const schematic = card('', 'Schematic', `    <!-- at="column,row"; type: pump, compressor, expander, valve, condenser, evaporator, tank, box, ... -->
    <cs-schematic>
      <cs-unit id="in" type="source" at="1,1" label="Inlet"></cs-unit>
      <cs-unit id="pump" type="pump" at="2,1" label="Pump"${c ?? ''}></cs-unit>
      <cs-unit id="hx" type="exchanger" at="3,1" label="Heat exchanger"${d ?? ''}></cs-unit>
      <cs-unit id="out" type="sink" at="4,1" label="Outlet"></cs-unit>
      <cs-pipe from="in" to="pump" state="1"${a ?? ''}></cs-pipe>
      <cs-pipe from="pump" to="hx" state="2"${b ?? ''}></cs-pipe>
      <cs-pipe from="hx" to="out" state="3"></cs-pipe>
    </cs-schematic>`);
    return page(schematic, results, inputs);
  }

  if (kind === 'animation') {
    const xVar = escapeHtml(ctx.integralTable?.integrationVar ?? 't');
    const column = (ctx.integralTable?.columns ?? []).find((c) => c !== (ctx.integralTable?.integrationVar ?? 't'));
    const yVar = escapeHtml(column ?? ctx.variables[0]?.name ?? 'y');
    return page(
      '  <section class="cs-card">\n    <cs-player duration="10"></cs-player>\n  </section>',
      card('cs-two-thirds', `${yVar} over ${xVar}`, `    <cs-plot x="${xVar}" y="${yVar}" cursor></cs-plot>`),
      card('cs-third', 'Live values', `    <div class="cs-kpis">
      <cs-value name="${xVar}" label="${xVar}"></cs-value>
      <cs-value name="${yVar}" label="${yVar}"></cs-value>
    </div>
    <div class="cs-buttons">
      <cs-button action="solve"></cs-button>
    </div>`),
    );
  }

  if (kind === 'diagram') {
    const firstDiag = ctx.diagrams[0]?.name;
    return page(
      card('cs-two-thirds', 'Thermodynamic diagram', firstDiag
        ? `    <cs-plot ref="${escapeHtml(firstDiag)}"></cs-plot>`
        : '    <!-- Save a diagram on the Diagrams tab first, then show it here: <cs-plot ref="ph"></cs-plot> -->'),
      inputs,
      card('', 'Results', `    <div class="cs-list">
${buildOutputMarkup(ctx.variables)}
    </div>`),
    );
  }

  return page(results, inputs);
}

# Dashboards

[← Back to overview](../README.md)

A **dashboard** is a plain HTML page that displays the results of a CoolSolve
model in an engineering layout: values overlaid on a schematic, model inputs
as sliders or selectors, thermodynamic diagrams and plots, GUI action buttons
(*Solve*, *Update guesses*, presets), and — for `INTEGRAL` models — live
playback and animation of the trajectory.

Dashboards are ordinary HTML/CSS/SVG files stored in `dashboards/<name>.html`
next to the model (with optional images in `dashboards/assets/`). They can be
authored by an AI assistant or edited by hand in any code editor, checked
statically against the model, and exported as a single self-contained HTML file
that opens offline in any browser.

---

## Using dashboards in the GUI

- **Toolbar *Dashboards* menu**: opens any dashboard of the model, launches the three-route **Add dashboard…** dialog (*With an AI assistant*, *From a template*, or *Import HTML file*), and provides *Export standalone file*, *Download source*, *Check*, and *Delete* for the active dashboard.
- **Bottom tabs & pop-up windows**: dashboards open in bottom-panel tabs alongside saved CoolPlot diagrams (`diagrams.json`, pinned with **Save** on the *Diagrams* tab) and saved parametric/integral plots (`plots.json`, pinned with **Save plot**). Each dashboard tab offers **Pop out** (synchronised with the main window over `BroadcastChannel`, with automatic server-side fallback if the main window is closed), **Always in window** (`<cs-dashboard open="window">`), **Present** (fullscreen), **Reload**, and **Export**.
- **Security**: hosted dashboards always run in an `<iframe sandbox="allow-scripts">` with strict CSP (`connect-src 'none'`, path-scoped `/d/<session>/` runtime/assets) and communicate only via `postMessage`.
- **Undoable input edits**: changing a `<cs-input>` or clicking a `data-cs-set` preset rewrites the defining constant line(s) in the code editor as a single undoable edit (`Ctrl+Z` reverts all lines changed by a move or preset).
- **ZIP bundle & model folders**: ZIP bundles carry `diagrams.json`, `plots.json`, `dashboards/*.html`, `dashboards/assets/*`, plus generated `dashboards/coolsolve-dashboard.js` and `dashboards/results.js` so unzipped folders open directly via `file://`. Model-library dashboards are also served as cached standalone snapshots from their `.sol` baseline at `/library/<model-path>/dashboards/<name>.html`.

---

## Command line

```bash
# Open an example dashboard live in the GUI (auto-discovers diagrams.json and dashboards/)
coolsolve --gui examples/dashboards/simple_cycle.eescode
coolsolve --gui examples/dashboards/orc_r245fa/orc_r245fa.eescode
coolsolve --gui examples/dashboards/tank_charging/tank_charging.eescode
coolsolve --gui examples/dashboards/ice_engine/ice_engine.eescode

# Generate an LLM authoring prompt for a model (reads .sol if present; no solve)
coolsolve --dashboard-prompt model.eescode [--request "…"] [--no-code] > prompt.md

# Check a dashboard against a model (parse only; exit code 1 if errors)
coolsolve --dashboard-check dashboards/main.html model.eescode [--format json]

# Solve the model (or read its .sol with --from-sol) and export one standalone HTML file
coolsolve --dashboard-export dashboards/main.html model.eescode -o main_standalone.html
coolsolve --dashboard-export dashboards/main.html model.eescode --from-sol -o main_standalone.html
```

### Example dashboards (`examples/dashboards/`)

| Folder / Model | Dashboard file | Features demonstrated |
|---|---|---|
| `examples/dashboards/simple_cycle.eescode` | `examples/dashboards/dashboards/main.html` | R134a heat pump schematic, state cards, temperature-coloured pipes, inputs + Solve/presets, CoolPlot p-h diagram |
| `examples/dashboards/orc_r245fa/orc_r245fa.eescode` | `examples/dashboards/orc_r245fa/dashboards/orc_schematic.html` | R245fa Organic Rankine Cycle P&ID schematic (6 states, recuperator toggle, moving flows), 6 operating sliders + Calculate + presets, live CoolPlot T-s and p-h diagrams |
| `examples/dashboards/tank_charging/tank_charging.eescode` | `examples/dashboards/tank_charging/dashboards/animated_diagrams.html` | Animated CoolPlot p-h and T-s diagrams with live cursor crossing the R134a saturation dome, animated boiling tank & pressure dial, T(t) chart, adjustable heater/charge inputs + Calculate |
| `examples/dashboards/ice_engine/ice_engine.eescode` | `examples/dashboards/ice_engine/dashboards/engine_piston.html` | 4-stroke ICE with animated piston, connecting rod, crankshaft, valves, spark & Wiebe flame front, live p–V / p(θ) / T(θ) cursors, adjustable compression ratio / RPM / boost / timing + Calculate |

Options for `--dashboard-export`:

- `-o, --output <file>`: destination standalone HTML file (default: `<dashboard_stem>_standalone.html`).
- `--from-sol`: read variable values, units and `# IntegralTable` from `<model>.sol` without solving.
- `--diagram <file>`: diagram definitions JSON file (default: `diagrams.json` next to the model, if present).
- `--dashboard-max-rows <N>`: maximum integral-table rows in the exported snapshot (default: `5000`; larger tables are decimated evenly while keeping the first and last row).

> Note: standalone export embeds the dashboard runtime (and Plotly when the
> page uses non-diagram plots) from the GUI assets, so it requires a GUI build.

---

## Authoring contract (v1)

<!-- prompt:begin -->
### File skeleton

Every dashboard is a standard HTML5 document declaring contract version `1` and
loading `coolsolve-dashboard.js`:

```html
<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <meta name="coolsolve-dashboard" content="1">
  <title>Model dashboard</title>
  <style>
    body { margin: 0; font: 14px/1.4 system-ui, sans-serif;
           background: var(--cs-bg); color: var(--cs-fg); }
  </style>
</head>
<body>
  <cs-dashboard autosolve="false"></cs-dashboard>
  <!-- layout, schematic, inputs, plots -->
  <script src="coolsolve-dashboard.js"></script>
  <script>
    /* optional: CoolSolve.onFrame((ctx) => { ... }); */
  </script>
</body>
</html>
```

Optional `<cs-dashboard>` attributes:

- `autosolve="false"` (default `false`; set `true` only for fast models to auto-solve 400 ms after an input change).
- `results="results.js"` (snapshot script used when opening the folder copy outside CoolSolve).
- `theme="auto"` (`auto`, `light`, or `dark`; `auto` follows the GUI or system preference).
- `open="tab"` (`tab` default, or `window` to open in a pop-up window when clicked in the GUI).
- `window-size="1100x750"` (preferred pop-up size in pixels).

### Custom elements

| Element | Key attributes | Purpose |
|---|---|---|
| `<cs-stage>` | `width`, `height` (design units), `fit` (`width` default, `contain`) | Scales its schematic and positioned children (`x`, `y`, `anchor`) together as one piece so labels never drift on resize. |
| `<cs-value>` | `name` or `expr`, `unit` (display unit), `scale`, `decimals`, `label`, `hide-unit`, `warn-above`, `warn-below`, `units` (unit of an `expr`) | Displays a formatted value and unit; turns red (`cs-warn`) outside warning limits. |
| `<cs-input>` | `name`, `label`, `min`, `max`, `step`, `unit`, `widget` (`slider` default, `number`, `select`, `radio`), `options` (comma-separated choices for string inputs) | Edits a directly defined constant input (`name = value` line of the model). Disabled in standalone snapshots. |
| `<cs-button>` | `action` (`solve`, `update-guesses`, `stop`, `reset-inputs`); inner text = label | Triggers a GUI action. `solve` turns into *Try Harder* after a failed solve. Disabled in standalone snapshots. |
| `<cs-status>` | — | Shows solve status pill (`solved`, `failed`, `solving`, `stale`) and message (or snapshot timestamp). |
| `<cs-plot>` | `ref` (saved diagram or plot name) **or** `x`, `y` (comma-separated columns), `source` (`integral` default, `parametric`), `x-unit`, `y-unit`, `log-x`, `log-y`, `x-range`, `y-range`, `cursor` (boolean or `"xVar, yVar"` for diagrams), `band-x` (`"lo; hi"` expressions) + `band-label`, `title`, `width`, `height` (diagram figure points, default `640` × `440`) | Shows a CoolPlot thermodynamic diagram (`ref` from `diagrams.json`, rendered as SVG with state tooltips) or an interactive chart of integral/parametric data. |
| `<cs-player>` | `duration` (seconds at ×1, default `10`), `realtime`, `autoplay`, `no-loop`, `source` (`integral` default, `parametric`) | Playback controls (start, step, play/pause, scrubber, speed, loop) with linear interpolation across rows. Keys: `Space`, `←`/`→`, `Home`. |

### Placement on `<cs-stage>`

Draw schematics in `<cs-stage width="1000" height="560">` using an inline `<svg width="1000" height="560" viewBox="0 0 1000 560">` (or an image). Direct children with `x` and `y` attributes are placed in those exact design coordinates; optional `anchor` is one of `top-left` (default), `top`, `top-right`, `left`, `center`, `right`, `bottom-left`, `bottom`, `bottom-right`.

Press `L` (or open with `#layout`) to toggle the interactive layout helper: hover to read design coordinates and drag placed items to copy their updated start tag.

### Attribute bindings (HTML and SVG)

Custom elements cannot be placed inside `<svg>`, so SVG elements bind via `data-cs-*` attributes (each accepts a variable name or expression):

| Attribute | Effect |
|---|---|
| `data-cs-value="T_2"` (+ `data-cs-unit`, `data-cs-scale`, `data-cs-decimals`, `data-cs-hide-unit`) | Sets element text to the formatted value. |
| `data-cs-fill="T"`, `data-cs-stroke="T_1"` + `data-cs-colormap="0:#2563eb,60:#f97316,90:#dc2626"` | Interpolates RGB colour from the value. |
| `data-cs-show="x_b > 0 && x_b < 1"` | Shows element while truthy, sets `visibility: hidden` otherwise. |
| `data-cs-rotate="theta"` + `data-cs-origin="62 540"` | Sets SVG `transform="rotate(deg cx cy)"`. |
| `data-cs-translate="0, -L*2000"` | Sets SVG `transform="translate(dx dy)"` (or CSS translate on HTML). |
| `data-cs-scale-y="level/H"` + `data-cs-origin="0 100"` | Scales vertically around `data-cs-origin`. |
| `data-cs-flow="M_dot_r"` + `data-cs-flow-ref="0.16"` | Animates dashed flow along a path (1 s period when value equals ref). |
| `data-cs-model-title` | Sets element text to the model title. |
| `data-cs-action="solve"` | Makes any HTML or SVG element trigger a GUI action (`solve`, `update-guesses`, `stop`, `reset-inputs`). |
| `data-cs-set="T_ev = -5; T_cond = 45"` | Preset: sets constant inputs as one undoable edit. Combine with `data-cs-action="solve"` to set and solve. |

The runtime sets class `cs-hosted` (in the CoolSolve GUI) or `cs-standalone` (outside the GUI) on `<html>`. Hide GUI-only hints in snapshots with:

```css
:root:not(.cs-hosted) .gui-only { display: none; }
```

### Expressions

Safe expression grammar (evaluated without `eval`):

- Variable names are **case-insensitive** (EES semantics); array elements use brackets (`h[3]`, `T[1]`).
- Operators: `+`, `-`, `*`, `/`, `^` (power), `<`, `<=`, `>`, `>=`, `==`, `!=`, `&&`, `||`, `!`, parentheses.
- Constant: `pi`.
- Functions: `abs`, `sqrt`, `exp`, `ln`, `log10`, `min`, `max`, `floor`, `round`, `clamp`, `sin`, `cos`, `tan` (**degrees**, matching CoolSolve).

### Units

Model values are in CoolSolve's fixed SI units (`Pa`, `J`, `J/kg`, `J/kg-K`, `W`, `kg`, `kg/s`, `m`, `m^3`, `°C`). Automatic display unit conversions via `unit="..."`:

- Pressure: `Pa → kPa, bar, MPa`
- Energy / enthalpy / entropy: `J → kJ, MJ`; `J/kg → kJ/kg`; `J/kg-K → kJ/kg-K`
- Power: `W → kW, MW`
- Mass & flow: `kg → g, mg`; `kg/s → g/s`
- Geometry: `m → mm, cm`; `m^3 → cm3, L`
- Dimensionless: `- → %`

For any other conversion, supply an explicit numeric `scale="..."` attribute.

### JavaScript API (`window.CoolSolve`)

```js
CoolSolve.onFrame((ctx) => {
  const v = ctx.get('theta');   // interpolated integral column or solved value
  ctx.t;                        // current player coordinate (NaN for steady models)
  ctx.playing;                  // true while animating
  ctx.format(v, 2);             // runtime number formatting
  ctx.data;                     // full coolsolve-dashboard-data/1 document
});
CoolSolve.onData((data) => { /* called whenever new solve data arrive */ });
CoolSolve.onStatus((status) => { /* state, message, canTryHarder, hosted */ });
CoolSolve.value('COP');         // current value of a variable
CoolSolve.player.play();        // play(), pause(), seek(t), onChange(fn)
CoolSolve.setInput('T_ev', 5);  // hosted mode only (no-op standalone)
CoolSolve.setInputs({ T_ev: 5, T_cond: 45 });
CoolSolve.action('solve');      // hosted mode only
CoolSolve.hosted;               // boolean
```

### Default CSS variables

Restyle dashboards cleanly by overriding or referencing the default theme tokens:
`--cs-bg`, `--cs-card`, `--cs-fg`, `--cs-muted`, `--cs-line`, `--cs-accent`,
`--cs-warn`, `--cs-ok`, `--cs-s0`, `--cs-s1`, `--cs-s2`, `--cs-cycle`.
<!-- prompt:end -->

---

## Data contract (`coolsolve-dashboard-data/1`)

Dashboards receive one JSON document with schema `"coolsolve-dashboard-data/1"`:

- `model`: `{ name, title, libraryId }`
- `status`: `{ state, message, solvedAt, coolsolve, canTryHarder }`
- `variables`: map of variable name to `{ value, units, input, line?, description?, type?, options? }`
- `integral`: optional `{ var, units, columns }` for `INTEGRAL` models
- `parametric`: optional `{ sweep, runs }` for the latest parametric study
- `plots`: map of plot `ref` to either a rendered CoolPlot diagram (`kind: "diagram"`, `svg`, optional `svgDark`, `axes`, `states`) or a saved Plotly plot spec (`kind: "integral" | "parametric"`).

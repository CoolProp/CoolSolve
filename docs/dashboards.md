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

- **Toolbar *Dashboards* menu**: opens a dashboard of the model, *Add dashboard…* (an AI assistant, a template or an HTML file), *Import HTML…*, and, for the dashboard shown, *Export standalone file*, *Download source*, *Check* and *Delete*. Deleting, or replacing a dashboard of the same name, asks for confirmation.
- **Tabs**: each dashboard is a tab of the bottom panel, with *Always in window* (`<cs-dashboard open="window">`), *Pop out*, *Present* (full screen), *Reload* and *Export*. Saved diagrams (*Save* on the *Diagrams* tab) and saved parametric or integral plots (*Save plot*) are tabs too. Double-click the empty part of the tab bar to maximise the panel.
- **Pop-up windows** follow the editor window. If it is closed, they act on the server's copy of the model and offer *Open the editor*.
- **Inputs**: a `<cs-input>` or a `data-cs-set` preset rewrites the line that sets the value, as one edit of the editor (`Ctrl+Z` reverts it). *Reset inputs* restores only the inputs that this dashboard changed since the model was loaded.
- **Keys**: with the focus in a dashboard, `F2` and `Ctrl+Enter` solve and `Escape` stops a solve; the other shortcuts of the GUI need the focus outside it.
- **Reload** re-reads the dashboard and `dashboards/assets/` from the folder of a model opened from disk; other models only restart the page.
- **Security**: a dashboard runs in a sandboxed frame without network access and talks to the GUI only through messages.
- **Files**: the ZIP bundle carries `diagrams.json`, `plots.json`, `dashboards/*.html` and `dashboards/assets/*` (10 MB at most per asset), plus a generated `coolsolve-dashboard.js` and `results.js` so that the unzipped dashboards open from `file://`. A dashboard of the model library is also served at `/library/<model-path>/dashboards/<name>.html`, computed from the model's `.sol`.

A **snapshot** (export, `results.js`, library page) keeps inputs and results together: it shows the solved values, with a warning when the code has changed since the solve. A dashboard open in the GUI shows the input values of the code and the status `stale`.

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

# Check a dashboard against a model (parse only; exit code 1 if there are errors)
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

- `--from-sol` and `--dashboard-max-rows` need `--dashboard-export`; `--request` and `--no-code` need `--dashboard-prompt`.

The export reads the dashboard before solving and prints the checker's errors and warnings on stderr; they do not make it fail. The model title of the page is the model file name.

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

Images go in `dashboards/assets/` and are referenced as `assets/<file>` (`svg`, `png`, `jpg`, `webp`; no `..` or backslash), also in CSS `url()`. A dashboard has no network access.

In CoolSolve the page reloads itself when the set of variables, their units or input kind, the table columns or the plots change (for example at the first solve): scripts run again and the player returns to its start. While a solve runs, and after one that was stopped or failed, the page stays and its integral table has no rows.

### Custom elements

There are no other `cs-` elements than `<cs-dashboard>` and these:

| Element | Key attributes | Purpose |
|---|---|---|
| `<cs-stage>` | `width`, `height` (design units), `fit` (`width` default, `contain`) | Scales its schematic and placed children together. `contain` also fits the height of the parent if it has one of its own, else of the window below the stage. |
| `<cs-value>` | `name` (one variable) or `expr`, `unit` (display unit), `scale`, `decimals`, `label`, `hide-unit`, `warn-above`, `warn-below`, `units` (model unit of an `expr`) | Formatted value and unit; class `cs-warn` outside the limits. |
| `<cs-input>` | `name`, `label`, `min`, `max`, `step`, `unit`, `widget` (`slider` default, `number`, `select`, `radio`), `options` (comma-separated) | Changes an input of the model. Disabled in snapshots. |
| `<cs-button>` | `action` (`solve`, `update-guesses`, `stop`, `reset-inputs`); inner text = label | GUI action. After a failed solve, `solve` reads *Try Harder*, whatever its label. Disabled in snapshots. |
| `<cs-status>` | — | State (`unsolved`, `solving`, `solved`, `failed`, `stale`) and message; in a snapshot, its date and any warning. |
| `<cs-plot>` | see below | Saved diagram or plot, or a chart of table columns. |
| `<cs-player>` | `duration` (seconds at ×1, default `10`), `realtime`, `autoplay`, `no-loop`, `source` (`integral` default, `parametric`) | Plays the integral table or a parametric study. One `source` per page. Keys: `Space` (unless a button or link has the focus), `←`/`→`, `Home`. |

**Inputs.** A variable is an input when exactly one statement of the main program sets it to a constant (`T_ev = 8`, `P[1] = 1e6`, `R$ = 'R134a'`), even if other equations contain it. An array element set by a `DUPLICATE` loop is not one.

- `select` and `radio` take string inputs (default `options`: the strings the code compares them with) and numeric inputs, for which `options="..."` lists numbers in the display unit.
- A `select` shows the model's value also when it is not among the options.

**`<cs-plot>` attributes.**

- `ref="name"`: a saved diagram (`diagrams.json`) or plot (`plots.json`). For a diagram, `width` and `height` are the figure size in points, plain positive numbers (default `640` × `440`).
- Or columns: `x`, `y` (comma-separated), `source` (`integral` default, `parametric`), `height` (pixels).
- `x-unit`, `y-unit` (each `y` column is converted from its own unit), `log-x`, `log-y`, `title`.
- `x-range`, `y-range`: `"lo, hi"` or `"lo; hi"`, in display units.
- `cursor`: shows the player position; on a diagram, `cursor="xVar, yVar"`.
- `band-x="lo; hi"` (expressions) with `band-label`: a shaded band.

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
| `data-cs-set="T_ev = -5; T_cond = 45"` | Preset: sets inputs as one undoable edit. Combine with `data-cs-action="solve"` to set and solve. |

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

The lists of `data-cs-translate`, `cursor` and `y` are split at top-level commas only, so `min(a, b)` and `T[1,2]` can be used.

### Units

Model values are in CoolSolve's fixed SI units (`Pa`, `J`, `J/kg`, `J/kg-K`, `W`, `kg`, `kg/s`, `m`, `m^3`, `°C`). Automatic display unit conversions via `unit="..."`:

- Pressure: `Pa → kPa, bar, MPa`
- Energy / enthalpy / entropy: `J → kJ, MJ`; `J/kg → kJ/kg`; `J/kg-K → kJ/kg-K`
- Power: `W → kW, MW`
- Mass & flow: `kg → g, mg`; `kg/s → g/s`
- Geometry: `m → mm, cm`; `m^3 → cm3, L`
- Dimensionless: `- → %`

`degC` and `°C` mean `C`, `l` means `L`, and `J/kg·K` means `J/kg-K`. For any other conversion, give a numeric `scale="..."` (a factor only: there is no °C to K offset). Without one the value stays in the model unit and a binding problem is reported.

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

- `model`: `{ name, title, libraryId? }`. `title` is the library title of a library model, else the model name; never the `<title>` of the dashboard.
- `status`: `{ state, message, coolsolve, canTryHarder, solvedAt?, warning? }`
  - `state`: `unsolved`, `solving`, `solved` or `failed` (also when the solution does not pass verification). In the GUI, the editor adds `stale`.
  - `solvedAt` (ISO 8601 UTC): time of the solve; time of the `.sol` file with `--from-sol`; absent for a library snapshot and for results loaded from a `.sol` in the GUI.
  - `warning`: in a snapshot whose code differs from its solution.
- `variables`: map of variable name to `{ value, units, input, line?, description?, type?, options? }`. `value` of an input is the constant of the code in the GUI, and the solved value in a snapshot.
- `integral`: optional `{ var, units, columns }` for `INTEGRAL` models
- `parametric`: optional `{ sweep, runs }` for the latest parametric study
- `plots`: map of plot `ref` to either a rendered CoolPlot diagram (`kind: "diagram"`, `svg`, optional `svgDark`, `axes`, `states`) or a saved Plotly plot spec (`kind: "integral" | "parametric"`).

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

- **Toolbar *Dashboards* menu**: a click on a dashboard shows it over the editor, *Add dashboard…* (an AI assistant, a template or an HTML file), *Import HTML…*.
- **The pane**: `Escape` or ✕ closes it. Its bar has *Pop out* (a window of its own), *Full screen*, *Reload* and, under `⋯`, *Export standalone file*, *Download source*, *Check*, *Always open in a window* (`<cs-dashboard open="window">`) and *Delete*. Deleting, or replacing a dashboard of the same name, asks for confirmation.
- **Diagrams and plots**: a dashboard shows those saved in the GUI, *Save* on the *Diagrams* tab, *Save plot* on the *Parametric* and *Integral* tabs. Save them before writing the dashboard: the AI prompt lists them.
- **Pop-up windows** follow the editor window. If it is closed, they act on the server's copy of the model and offer *Open the editor*.
- **Inputs**: a `<cs-input>` or a `data-cs-set` preset rewrites the line that sets the value, as one edit of the editor (`Ctrl+Z` reverts it). *Reset inputs* restores only the inputs that this dashboard changed since the model was loaded.
- **Keys**: with the focus in a dashboard, `F2` and `Ctrl+Enter` solve; `Escape` stops a running solve, else closes the dashboard. The other shortcuts of the GUI need the focus outside it.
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

## Writing a dashboard

The two parts below are the core of the prompt that CoolSolve gives to an AI assistant (*Add dashboard…*, or
`coolsolve --dashboard-prompt`), which adds the variables of the model, its saved diagrams and plots, and its code.

<!-- prompt:begin -->
The page is assembled from ready-made blocks: CoolSolve does the drawing, the styling, the units and the solving. Write short HTML with these blocks, no CSS and no JavaScript.

### Complete example

A page for a heat pump. Copy its structure; the variable names, units, pipes and texts are those of *your* model.

```html
<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <meta name="coolsolve-dashboard" content="1">
  <title>Water-to-water heat pump</title>
</head>
<body>
<cs-dashboard autosolve="false"></cs-dashboard>

<header class="cs-header">
  <h1>Water-to-water heat pump</h1>
  <cs-status></cs-status>
</header>

<main class="cs-page">

  <section class="cs-card cs-two-thirds">
    <h2>Performance</h2>
    <div class="cs-kpis">
      <cs-value name="COP" label="COP" decimals="2"></cs-value>
      <cs-value name="Q_dot_cd" label="Heating capacity" unit="kW" decimals="1"></cs-value>
      <cs-value name="W_dot_cp" label="Compressor power" unit="kW" decimals="2"></cs-value>
    </div>
  </section>

  <section class="cs-card cs-third">
    <h2>Inputs</h2>
    <div class="cs-inputs">
      <cs-input name="T_ev" label="Evaporation" min="-10" max="15" step="1"></cs-input>
      <cs-input name="T_cd" label="Condensation" min="35" max="65" step="1"></cs-input>
    </div>
    <div class="cs-buttons">
      <cs-button action="solve"></cs-button>
      <cs-button action="reset-inputs"></cs-button>
    </div>
  </section>

  <section class="cs-card">
    <h2>Cycle</h2>
    <cs-schematic>
      <cs-unit id="cd" type="condenser" at="2,1" label="Condenser" values="Q_dot_cd"></cs-unit>
      <cs-unit id="cp" type="compressor" at="3,2" label="Compressor" values="W_dot_cp, eta_s"></cs-unit>
      <cs-unit id="ev" type="evaporator" at="2,3" label="Evaporator" values="Q_dot_ev"></cs-unit>
      <cs-unit id="xv" type="valve" at="1,2" label="Expansion valve"></cs-unit>
      <cs-unit id="hot_in" type="source" at="1,1" label="Heating return"></cs-unit>
      <cs-unit id="hot_out" type="sink" at="3,1" label="Heating supply"></cs-unit>

      <cs-pipe from="ev" to="cp" state="1" values="T[1], P[1], h[1]"></cs-pipe>
      <cs-pipe from="cp" to="cd" state="2" values="T[2], P[2], h[2]"></cs-pipe>
      <cs-pipe from="cd" to="xv" state="3" values="T[3], P[3], h[3]"></cs-pipe>
      <cs-pipe from="xv" to="ev" state="4" values="T[4], P[4], h[4]"></cs-pipe>
      <cs-pipe from="hot_in" to="cd" color="water" values="T_w_su, M_dot_w"></cs-pipe>
      <cs-pipe from="cd" to="hot_out" color="water" values="T_w_ex"></cs-pipe>
    </cs-schematic>
  </section>

  <section class="cs-card cs-half">
    <h2>State points</h2>
    <cs-table rows="1..4" columns="T[i], P[i], h[i], s[i]"></cs-table>
  </section>

  <section class="cs-card cs-half">
    <h2>p-h diagram</h2>
    <cs-plot ref="ph"></cs-plot>
  </section>

</main>
<script src="coolsolve-dashboard.js"></script>
</body>
</html>
```

### Layout

`<main class="cs-page">` holds `<section class="cs-card">` blocks. A card takes the full width, or `cs-two-thirds`, `cs-half`, `cs-third` of it; the cards of one row add up to the full width. In a card: `<div class="cs-kpis">` (the few most important results, in big), `<div class="cs-list">` (a longer list of `<cs-value>`), `<div class="cs-inputs">`, `<div class="cs-buttons">`. Up to four inputs fit in a `cs-third` card beside the key results; more go in a card of the full width. Always write the closing tag of an element: `<cs-value name="COP"></cs-value>`.

### Elements

- `<cs-value name="Q_dot" label="Heating capacity" unit="kW" decimals="1">`: one result. `expr="Q_dot_1 + Q_dot_2"` instead of `name` for a computation (then `units="W"` gives the unit of the result).
- `<cs-input name="T_ev" label="Evaporation" min="-10" max="15" step="1">`: a slider that changes an input of the model. `min`, `max` and `step` are in the display unit, and `unit="bar"` changes that unit. `widget="number"` gives a box, `widget="select"` a list: `options="R134a, R290"`.
- `<cs-button action="solve">`: runs the model with the new inputs; also `update-guesses`, `stop`, `reset-inputs`.
- `<button data-cs-set="T_ev = -5; T_cd = 55" data-cs-action="solve">Cold day</button>`: a preset.
- `<cs-status>`: whether the page shows a solved model.
- `<cs-table rows="1..4" columns="T[i], P[i]">`: one row for each index of arrays. `rows="1..3, 7"` picks some. The rows take their names from the pipes of the schematic with that `state` ("Compressor → Condenser"); only a page without schematic needs `names="…; …"`.
- `<cs-plot ref="name">`: a diagram or plot of the list *Saved diagrams and plots*, and no other.

Units that `unit="…"` knows: Pa → kPa, bar, MPa; J → kJ, MJ, kWh; J/kg → kJ/kg; J/kg-K → kJ/kg-K; W → kW, MW; kg → g; kg/s → g/s, kg/h; m → mm, cm; m^3 → L; m^3/s → L/s, m^3/h; s → min, h, d; a fraction → %. Without `unit` a value keeps the unit of the tables below; a variable without a unit there is in SI (W, Pa, J/kg, kg/s).

### Schematic

`<cs-schematic>` draws a flow diagram: say which units there are and what is connected to what. CoolSolve draws the symbols, routes the pipes and places the labels.

- `<cs-unit id="…" type="…" at="column,row" label="…" values="…">`. Types: `pump`, `compressor`, `expander` or `turbine`, `fan`, `valve`, `condenser`, `evaporator`, `boiler`, `recuperator`, `exchanger`, `coil`, `tank`, `separator`, `absorber`, `desorber`, `mixer`, `splitter`, `generator` (electric; next to an `absorber`, the vessel of an absorption machine), `motor`, `collector`, `building`, `source` and `sink` (where a stream enters or leaves the drawing), and `box` for anything else.
- `at="column,row"` is a cell of a coarse grid, from `1,1` at the top left, with at most 5 columns: a longer line of units continues on the next row, back towards the left. Every unit, a `source` or `sink` too, has its own cell. Put the units of a closed cycle around a rectangle, in the order of the flow, so that connected units are neighbours; put a heat exchanger between two parts of the cycle in the middle.
- `<cs-pipe from="id" to="id" state="2" values="T[2], P[2], h[2]">`: a pipe, in the direction of the flow. `state` is the number of the state point. Follow the fluid: each unit that the fluid goes through has a pipe in and a pipe out, a closed cycle comes back to its first unit, and a heat exchanger between two streams (a `recuperator` always) has two pipes in and two out: the cold stream and the hot stream both go through it. An `absorber` receives the vapour (in an absorption machine, from the evaporator) and the solution.
- Draw a secondary stream (water, air) only when the model has values for it, from its `source` to its `sink`. Heat and work are no streams: write `Q_dot` or `W_dot` in the `values` of the unit, or draw an arrow between two units with `<cs-pipe from="heater" to="tank" color="heat" values="Q_dot">` (or `color="work"`).
- `values` is a comma-separated list of variables, with a name or a unit where useful: `values="Duty: Q_dot_hx in kW, T[2]"`. Pa, J/kg and W are shown as bar, kJ/kg and kW or MW without asking.
- A pipe is coloured by its temperature, or by `color="hot"`, `"cold"`, `"water"`, `"air"`, `"gas"`, `"fuel"` or a CSS colour. `level="V/V_max"` fills a `tank`.
<!-- prompt:end -->

### Dynamic models

<!-- prompt-dynamic:begin -->
This model is dynamic: its results are a table over the integration variable. `<cs-player>` replays it, and every `<cs-value>`, `<cs-schematic>` and plot follows the player.

```html
<section class="cs-card">
  <cs-player duration="10"></cs-player>
</section>
<section class="cs-card cs-half">
  <h2>Tank temperature</h2>
  <cs-plot x="t" y="T_tank, T_amb" x-unit="h" cursor></cs-plot>
</section>
<section class="cs-card cs-half">
  <h2>Heating power</h2>
  <cs-plot x="t" y="Q_dot_heat" y-unit="kW" cursor></cs-plot>
</section>
```

- `<cs-player duration="10">`: play button and time slider; `duration` is in seconds of animation. One per page.
- `<cs-plot x="t" y="A, B" cursor>`: curves of columns of the *Integral table* below, or of an input (a horizontal line), and of no other variable. Curves in one plot have the same unit. `x-unit`, `y-unit` (units as above), `title`, `y-range="0; 100"`.
- A unit of a schematic can change colour or level: `<cs-unit id="tank" type="tank" at="2,1" label="Tank" values="T_tank" data-cs-fill="T_tank" data-cs-colormap="20:#2563eb,80:#dc2626"></cs-unit>`.
- Something that is no flow diagram can be drawn with an inline `<svg viewBox="…">` whose elements follow the results: `data-cs-value="T"` (the value with its unit, as text), `data-cs-fill="T" data-cs-colormap="20:#2563eb,80:#dc2626"` (colour), `data-cs-rotate="theta" data-cs-origin="100 80"`, `data-cs-translate="0, -100*x"`, `data-cs-scale-y="level" data-cs-origin="0 200"`, `data-cs-show="T > 60"`. Keep such a drawing small and simple.
<!-- prompt-dynamic:end -->

---

## Reference (contract v1)

Everything a dashboard can use, for pages written by hand or by a coding agent: the blocks above, and custom drawings, bindings and scripts.

<!-- prompt-reference:begin -->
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
- `open="tab"` (`tab` default: over the editor; `window`: in a pop-up window).
- `window-size="1100x750"` (preferred pop-up size in pixels).

Images go in `dashboards/assets/` and are referenced as `assets/<file>` (`svg`, `png`, `jpg`, `webp`; no `..` or backslash), also in CSS `url()`. A dashboard has no network access.

In CoolSolve the page reloads itself when the set of variables, their units or input kind, the table columns or the plots change (for example at the first solve): scripts run again and the player returns to its start. While a solve runs, and after one that was stopped or failed, the page stays and its integral table has no rows.

### Custom elements

There are no other `cs-` elements than `<cs-dashboard>` and these:

| Element | Key attributes | Purpose |
|---|---|---|
| `<cs-schematic>` | `label`; holds `<cs-unit>` and `<cs-pipe>` | Flow diagram drawn from its units and connections. |
| `<cs-unit>` | `id`, `type`, `at="column,row"` (integers), `label`, `values`, `level` (0 to 1, for a tank); `data-cs-fill`, `data-cs-show`, `data-cs-action`, … | A component of a schematic. |
| `<cs-pipe>` | `from`, `to` (ids of units), `state`, `values`, `color` (`hot`, `cold`, `water`, `air`, `gas`, `fuel`, a CSS colour; `heat` and `work` are dashed); `data-cs-show`, … | A connection of a schematic, in the direction of the flow. |
| `<cs-table>` | `rows` (`1..4, 7`), `columns` (`T[i], P[i] in bar`), `names` (separated by `;`) | A row per index of the arrays. Without `names`, a row is named by the pipe of the schematic with that `state`. |
| `<cs-stage>` | `width`, `height` (design units), `fit` (`width` default, `contain`) | Scales its schematic and placed children together. `contain` also fits the height of the parent if it has one of its own, else of the window below the stage. |
| `<cs-value>` | `name` (one variable) or `expr`, `unit` (display unit), `scale`, `decimals`, `label`, `hide-unit`, `warn-above`, `warn-below`, `units` (model unit of an `expr`) | Formatted value and unit; class `cs-warn` outside the limits. |
| `<cs-input>` | `name`, `label`, `min`, `max`, `step`, `unit`, `widget` (`slider` default, `number`, `select`, `radio`), `options` (comma-separated) | Changes an input of the model. Disabled in snapshots. |
| `<cs-button>` | `action` (`solve`, `update-guesses`, `stop`, `reset-inputs`); inner text = label | GUI action. After a failed solve, `solve` reads *Try Harder*, whatever its label. Disabled in snapshots. |
| `<cs-status>` | — | State (`unsolved`, `solving`, `solved`, `failed`, `stale`) and message; in a snapshot, its date and any warning. |
| `<cs-plot>` | see below | Saved diagram or plot, or a chart of table columns. |
| `<cs-player>` | `duration` (seconds at ×1, default `10`), `realtime`, `autoplay`, `no-loop`, `source` (`integral` default, `parametric`) | Plays the integral table or a parametric study. One `source` per page. Keys: `Space` (unless a button or link has the focus), `←`/`→`, `Home`. |

**Lists of values** (`values`, `columns`): `[label:] expression [in unit]`, separated by commas. Without a unit, Pa is shown in bar, J/kg in kJ/kg, J/kg-K in kJ/kg-K, and W in kW from 1 kW, in MW from 10 MW.

**Units.** The unit of a variable comes from the model; without one there, from its equations (the terms of a sum and the two sides of an equation have the same dimensions). A variable that still has none is taken in SI where the page asks for a `unit`.

**Classes.** `cs-header`, `cs-page` (a grid of 12 columns), `cs-card` with `cs-half`, `cs-third`, `cs-two-thirds`, `cs-kpis`, `cs-list`, `cs-inputs`, `cs-buttons` are styled by the runtime, as is the `body`; the styles of the page come after and win.

**Inputs.** A variable is an input when exactly one statement of the main program sets it to a constant (`T_ev = 8`, `P[1] = 1e6`, `R$ = 'R134a'`), even if other equations contain it. An array element set by a `DUPLICATE` loop is not one.

- `select` and `radio` take string inputs (default `options`: the strings the code compares them with) and numeric inputs, for which `options="..."` lists numbers in the display unit.
- A `select` shows the model's value also when it is not among the options.

**`<cs-plot>` attributes.**

- `ref="name"`: a saved diagram (`diagrams.json`) or plot (`plots.json`). For a diagram, `width` and `height` are the figure size in points, plain positive numbers (default `640` × `440`).
- Or columns: `x`, `y` (comma-separated; for `integral`, also an input, drawn as a horizontal line), `source` (`integral` default, `parametric`), `height` (pixels).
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
- Energy / enthalpy / entropy: `J → kJ, MJ, kWh, MWh`; `J/kg → kJ/kg`; `J/kg-K → kJ/kg-K`
- Power: `W → kW, MW`
- Mass & flow: `kg → g, mg`; `kg/s → g/s, kg/h`; `m^3/s → L/s, m^3/h`
- Time: `s → min, h, d`
- Geometry: `m → mm, cm`; `m^3 → cm3, L`
- Dimensionless: `- → %`

`degC` and `°C` mean `C`, `l` means `L`, `mass %` and `vol %` are shown in `%`, and `J/kg·K` means `J/kg-K`. For any other conversion, give a numeric `scale="..."` (a factor only: there is no °C to K offset). Without one the value stays in the model unit and a binding problem is reported.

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
<!-- prompt-reference:end -->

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

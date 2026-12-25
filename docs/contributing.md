# Contributing to CoolSolve

[← Back to overview](../README.md)

Thank you for considering a contribution to **CoolSolve**! This guide describes
the workflow that every new feature, enhancement, or bug fix should follow so
the codebase stays clean, consistent, and easy to maintain.

CoolSolve is a tightly integrated stack — a single new feature usually touches
the parser, the solver, the GUI, the configuration file, the tests, the
documentation, and the LaTeX/debug reports. Skipping any of these layers
leads to silent regressions or to a feature that "works on the CLI but is
invisible in the GUI". The checklists below are designed to prevent that.

---

## 1. Guiding Principles

Before writing any code, make sure you accept the following constraints. They
are non-negotiable and apply to every contribution.

1. **Prefer simple solutions.** Avoid clever code; readability beats brevity.
2. **No code duplication.** Before adding new logic, search for similar
   functionality elsewhere in the codebase and reuse or extend it.
3. **Only make changes that are requested.** Do not refactor unrelated code
   along the way; submit refactors as separate, focused contributions.
4. **Keep the codebase clean and organised.** Files have well-defined
   responsibilities (see §3) — respect them.
5. **Document everything that is non-obvious.** Use Doxygen-style comments
   on public C++ APIs and JSDoc-style comments on TypeScript exports.
   Avoid redundant comments that just restate the code.
6. **Never decrease computational efficiency.** CoolSolve is performance
   critical: CoolProp calls dominate runtime, and any new feature must be
   either zero-overhead by default or hidden behind an opt-in flag in
   `SolverOptions`. Profile before merging if you have any doubt.
7. **Backward compatibility.** New configuration keys must have sensible
   defaults so that existing models and `coolsolve.conf` files keep working
   unchanged.

---

## 2. Recommended Workflow

Every contribution should follow these phases in order. Do not skip phases.

```
┌──────────────┐   ┌─────────┐   ┌────────────────┐   ┌──────────────┐   ┌─────────────────┐
│ 1. Plan      │ → │ 2. Code │ → │ 3. Targeted    │ → │ 4. Full test │ → │ 5. Docs &       │
│  (checklist) │   │         │   │    tests       │   │    suite     │   │    review       │
└──────────────┘   └─────────┘   └────────────────┘   └──────────────┘   └─────────────────┘
```

### 2.1 Plan

Walk through the **integration checklist in §3** and write down, for each
applicable item, *what* needs to change and *why*. A typical contribution
touches between four and eight items in that list. The output of this phase
is a short Markdown plan you can paste into the pull request description.

### 2.2 Implement

Make the code changes. Follow §1 strictly. When introducing new public
identifiers (functions, options, REST endpoints, GUI components), keep names
consistent with the existing convention in the affected module.

### 2.3 Run targeted tests

Add or update Catch2 tests covering the new behaviour. Also add negative tests, 
where the feature should not work, and proper error reporting messages should
be provided. Then run only those tests first:

```bash
cd build && cmake --build . -j$(nproc)
./coolsolve_tests "[my-new-feature]"
```

Iterate on the implementation until the targeted tests pass. This loop is
much faster than the full suite.

### 2.4 Run the full test suite

Once the targeted tests pass, run the full suite to catch regressions:

```bash
# Unit tests (parser, evaluator, solvers, config, …)
./coolsolve_tests

# Comprehensive example-file tests (solves all .eescode examples and
# verifies expected values + LHS≈RHS for every equation)
./coolsolve_tests "[examples-comprehensive]"

# Solve and Try Harder on every example, with and without guesses (solver changes)
./coolsolve_tests "[policy-benchmark]"

# Library regression (slow, ~5 min): solves every runnable model of the
# CoolSolve Library and compares it with its .sol baseline → library_regression.md
./coolsolve_tests "[library-regression]"
```

The dashboards have their own tests: `./coolsolve_tests "[dashboard]"` and, from
`build/`, `python3 ../tests/test_dashboard_standalone.py ./coolsolve`,
`test_dashboard_api.py --auto` and `test_gui_dashboards.py --auto`. Their browser
checks need Chromium and the Python package `websockets`: set `CHROME=<path>`
and check that they ran, as they are skipped silently otherwise.

A contribution is **not ready for review** until all three of the first
suites pass on your machine. Pay special attention to `examples/test_examples.md` and
to the CSV file of the benchmark (§5) — large changes in iteration count or
runtime are red flags worth investigating before merging. The matrix of the
single strategies, `./coolsolve_tests "[solver-robustness]"`, is very slow: it is
for the release (§9.4).

A change to the solver, the evaluator, the parser, the units or a built-in
function must also pass the **library regression**, which gives the same
verdicts as `tools/test_models.py` of the CoolSolve Library for the same build
(the library checkout embedded in the build, or `COOLSOLVE_LIBRARY_DIR`); a
target that stops solving or moves beyond its tolerance is a regression, or a
baseline to re-explain in the library (`docs/model_workflow.md` there).

### 2.5 Update documentation

Even purely internal changes usually require a documentation pass — at the
very least the `README.md` features list and the language reference if a new
keyword/function/option is added. See §3 for the full list.

---

## 3. Integration Checklist

For **every** contribution, walk through this list and explicitly note which
items apply. Mark each item as **needed**, **not applicable**, or **already
covered**, and address every "needed" item before submitting the PR.

> The order below roughly follows the data flow: source code →
> parser → solver → outputs → user-facing surfaces. Following this order
> when implementing a feature minimises rework.

### 3.1 Language and Parser

If the feature introduces new syntax, keywords, operators, built-in
functions, fluids, or thermophysical properties:

- [ ] **`src/parser.cpp`** — extend the PEG grammar / lexer; add the new
      production and any keyword recognition (case-insensitive).
- [ ] **`include/coolsolve/ast.h`** — add new AST node kinds if needed.
- [ ] **`src/ir.cpp`** — handle the new AST node when building the IR
      (variable extraction, incidence matrix, LaTeX rendering).
- [ ] **`src/autodiff_node.cpp`** + **`include/coolsolve/autodiff_node.h`** —
      every new mathematical function MUST also implement its analytical
      derivative (forward-mode AD). Finite-difference fallbacks are
      considered a regression — see the principle in §1.7.
- [ ] **`src/variable_inference.cpp`** — if the feature implies a unit or
      a CoolProp property, extend the inference table.
- [ ] **`src/solution_checker.cpp`** — make sure new equation types are
      re-evaluated correctly during post-solve verification.
- [ ] **`tests/test_parser.cpp`** and **`tests/test_evaluator.cpp`** —
      add unit tests for parsing and AD propagation.

### 3.2 Solvers and Numerical Core

If the feature changes the solver pipeline, adds a new solver, or modifies
how blocks are decomposed:

- [ ] **A new option** — first ask whether it is needed (§5, rule 2). Then a
      field in `SolverOptions` (`include/coolsolve/solver.h`) with its default,
      and one line in the table of `src/option_keys.cpp`: name, tier, field
      and, when not every value is valid, a check of the text of the value.
- [ ] **A key that no longer has an effect** — remove its field and its line,
      and add it to `retiredKeys()` in the same file with what decides
      instead: older files get a warning (`O001`), not an error.
- [ ] **`src/solver_*.cpp`** — new solvers go in their own translation
      unit (`solver_<name>.cpp`) following the pattern of
      `solver_newton.cpp`, `solver_lm.cpp`, …
- [ ] **A strategy** honours `SolverOptions::interruption()` in every loop,
      tests convergence with the functions of `solver_common.h` (never with a
      tolerance of its own), returns the point its status belongs to, and lets
      a `CALL ERROR` through (`rethrowIfFatalEvaluationError`).
- [ ] **`src/solver_ladder.cpp`** — the attempts of *Try Harder* and their
      order: a new method joins it on the terms of §5, rule 2.
- [ ] **`src/structural_analysis.cpp`** — if the block decomposition changes.
- [ ] **`tests/test_solver_pipeline.cpp`**, **`tests/test_newton.cpp`**,
      **`tests/test_solver_ladder.cpp`** — add coverage; a model that must
      *not* be solved goes to **`tests/test_solver_verdicts.cpp`**.
- [ ] **The policy benchmark** before and after (§5, rule 4).

### 3.3 Static Configuration File

The canonical example file is `examples/coolsolve.conf`, in three parts:
**User** (what a user may want to set), **Expert** (which methods run),
**Developer** (the parameters of one method). Whenever `SolverOptions`
gains a new key (§3.2):

- [ ] Add it to the part of its tier **commented out**, with its default and
      a short comment: what it does, when to change it. `[config]` fails
      when a key or a default differs from the table of `option_keys.cpp`.
- [ ] Add a line to the effects of `[option-effects]`
      (`tests/test_config.cpp`): a model whose solve the key changes. A key
      without one fails the test.

### 3.4 GUI — Configuration Editor

The Config tab shows the User keys, and the Expert keys in a collapsed
group. For a key of these two tiers:

- [ ] **`gui/src/components/ConfigEditor.tsx`** — add a `ConfigField` in the
      group of its tier: a clear label, the type, the default (`[config]`
      compares both with the table) and one or two sentences for the user.
- [ ] Verify the change in dev mode (`npm run dev`) and in the built
      binary (`coolsolve --gui`). After `npm run build`, run `cmake ..`
      before `make`: the pages are embedded in the binary.

### 3.5 GUI — Frontend (other components)

Beyond the config editor, several other GUI surfaces may need updates:

- [ ] **`gui/src/api/types.ts`** — extend the TypeScript types if the
      REST API response shape changes.
- [ ] **`gui/src/api/client.ts`** — add the corresponding API call, through
      `request()`/`apiFetch()` so that the per-tab session header is sent
      (a direct `fetch`, an `EventSource` or a download link must use
      `withSession()` from `gui/src/api/session.ts`).
- [ ] **`gui/src/stores/modelStore.ts`** / **`uiStore.ts`** — store new
      state fields (Zustand).
- [ ] **`gui/src/utils/sessionModel.ts`** — if the GUI shows new state kept
      in the server session, read it back in `showSessionModel()`: opening a
      library model, *Back*, ZIP upload and the reload of a library tab all
      go through it.
- [ ] **`gui/src/components/CodeEditor.tsx`** — only changes if editor
      behaviour itself changes.
- [ ] **`gui/src/languages/ees.ts`** — add new keywords, built-in
      functions, or fluid names so Monaco highlights them properly.
- [ ] **`gui/src/components/VariableTable.tsx`**,
      **`ArrayTable.tsx`**, **`ParametricStudy.tsx`**,
      **`diagram/`** (Diagrams tab), **`PlotlyChart.tsx`**,
      **`DebugViewer.tsx`**, **`Toolbar.tsx`**, **`Tooltip.tsx`** —
      update only the components that actually expose the feature.
- [ ] **Dashboards**: the pages' runtime is `gui/src/dashboard/`, their host
      `gui/src/components/Dashboard*.tsx`. A new element, attribute or binding
      is added to the runtime, to the checker (`src/dashboard.cpp`) and to the
      contract in [`dashboards.md`](dashboards.md), which is also the AI prompt.

### 3.6 Server / REST API

If the feature has to be reachable from the GUI:

- [ ] **`src/server.cpp`** — add or extend an HTTP route. Keep the
      handler thin: it should call into `CoolSolveRunner` exactly like
      `main.cpp` does, never reimplement core logic.
- [ ] **`include/coolsolve/server.h`** — update only if the public
      `ServerOptions` surface changes.
- [ ] Update SSE progress events if the feature changes solver progress
      semantics.
- [ ] Add at least one targeted test (Python or C++) that hits the new
      route end-to-end. Existing examples: `tests/test_parametric_api.py`,
      `tests/test_library_api.py`, `tests/test_diagram_api.py`,
      `tests/test_bundle_api.py` (`--auto`
      starts the server). A GUI
      behaviour that only a browser shows (keyboard shortcuts) is tested in
      headless Chromium: `tests/test_gui_shortcuts.py`,
      `tests/test_gui_diagrams.py`.
- [ ] Anything that identifies the caller goes through `getSession()`
      (cookie, `X-CoolSolve-Session` header, `?sid=`); never read the cookie
      directly. A session ID names a temp folder: accept only
      `isValidSessionId()` IDs.

### 3.7 File Loading and Saving (ZIP Bundle)

The GUI exchanges complete model state as a ZIP bundle through
`/api/v1/files/upload` and `/api/v1/files/bundle`:

- [ ] **`src/server.cpp`** — if the feature persists user-editable data,
      add it to both the bundle route (`/api/v1/files/bundle`, export) and
      the upload route (`/api/v1/files/upload`, import); the ZIP format itself
      is `src/zip_bundle.cpp`. Keep file extensions stable; add new ones
      rather than reusing existing ones. A new user-editable text file is
      checked as UTF-8 by the upload route (`checkUtf8Text`).
- [ ] Confirm round-trip: download a bundle, upload it back, verify the
      session state is identical.
- [ ] If you change the bundle layout, document the new convention here
      and in `docs/gui.md`.

The entries beside the model files ([GUI §7.2](gui.md#72-zip-bundle-format)):
`diagrams.json`, `plots.json`, `dashboards/*.html`, `dashboards/assets/*`, and
the generated `dashboards/coolsolve-dashboard.js` and `dashboards/results.js`,
which the upload ignores.

### 3.8 Debug Mode (`-d` flag)

CoolSolve's debug mode is the contract by which advanced internals become
inspectable. Anything that produces analytical output **must integrate
into the debug folder** rather than printing to stdout.

- [ ] **`src/runner.cpp` → `CoolSolveRunner::generateDebugOutput()`** —
      write a new `<feature>.md` file in the debug folder. Follow the
      existing pattern: a `# Title`, a brief explanation paragraph, then
      tables/sections with the analytical content.
- [ ] Update the **debug index** (the table written into `README.md` of
      the debug folder at the bottom of `generateDebugOutput()`) so the
      new file appears with a one-line description.
- [ ] Also update the **public debug-folder table** in the main
      `README.md` ("The debug folder contains:" section) so users can
      discover the new file from the project landing page.
- [ ] Markdown output in debug mode must be **deterministic** when
      possible (sorted keys, fixed precision) so debug folders can be
      diffed across runs.

### 3.9 stdout / stderr and GUI Console

CoolSolve uses three message channels with distinct rules:

| Channel               | Use for                                              |
|-----------------------|------------------------------------------------------|
| `stdout`              | The actual program output (JSON / LaTeX / text).     |
| `stderr`              | Progress, warnings, and human-readable errors.       |
| Debug-mode `.md` files| Detailed analytical artefacts (see §3.8).            |

Add user-facing messages with the right channel:

- [ ] User-visible errors must be emitted as **diagnostics**
      (`include/coolsolve/diagnostic.h` → `DiagnosticCollector`) so they
      appear in both the CLI stderr stream and the GUI Console with the
      correct severity.
- [ ] In the GUI, the `Console` component
      (`gui/src/components/Console.tsx`) classifies lines based on
      keywords (`ERROR`, `[Warning]`, `SUCCESS`, …). Use these markers
      consistently so colour-coding works.
- [ ] Never print verbose internals to stdout — that would corrupt the
      JSON/LaTeX output. Verbose internals belong in `-d` debug files.

### 3.10 LaTeX Report

The comprehensive LaTeX report is generated after a successful solve.

- [ ] **`src/latex_report.cpp`** + **`include/coolsolve/latex_report.h`** —
      if the feature contributes new analytical content (new equations,
      new variable categories, new diagnostic plots), include it in the
      report. The report must compile with plain `pdflatex` and degrade
      gracefully when optional plot files are missing (use
      `\IfFileExists`).
- [ ] **`tests/test_latex_report.cpp`** — add a regression test that the
      generated `.tex` contains the new section/macro and is well-formed.
- [ ] Figures the server can draw itself go in as vector PDFs: the thermodynamic
      diagrams are written by coolplot-core's PDF writer at `/api/v1/latex/compile`
      (`thermo_diagrams.pdf`, …), with the PNG of the browser as fallback. The PDF
      writer embeds TrueType fonts found on the platform (a Linux server needs
      `fonts-dejavu-core`).
- [ ] When working on the report locally, compile with:
      `pdflatex -synctex=1 -interaction=nonstopmode <file>.tex`.

### 3.11 Examples and Regression Models

CoolSolve's strongest regression net is the suite of `.eescode` examples.
The `examples/` folder serves the CLI and the tests; **the GUI does not list
it** — models meant for users belong to the
[CoolSolve Library](https://github.com/IntSusEnergySystems/CoolSolve_Library)
(its `docs/model_workflow.md`), which the GUI embeds (*Library* button).

- [ ] If the feature unlocks a new modelling pattern, add a minimal
      `examples/<feature_name>.eescode` that exercises it.
- [ ] Add an entry to `EXPECTED_SOLUTIONS` in
      `tests/test_examples.cpp` with a known target value and a 1 %
      tolerance. **Without this entry the example is parsed but its
      result is not validated.**
- [ ] If the example needs initial guesses, add a
      `examples/<feature_name>.initials` file.
- [ ] `[examples-comprehensive]` does not visit subfolders: the models of
      `examples/dashboards/` are solved by `test_dashboard_standalone.py`
      (export), not checked against expected values.

### 3.12 README and Documentation

The `README.md` and the `docs/` folder are served verbatim by the GUI
binary (see `docs/documentation_strategy.md`), so any change there is
immediately visible to users.

- [ ] **`README.md`** — update the *Features* bullet list, the *Command
      Line Options* table, the *Project Structure* tree (if files were
      added), the *Documentation* table (if a new doc page was added),
      and the *File Formats* / *Debug folder* tables when applicable.
- [ ] **`docs/language_reference.md`** — required for any new keyword,
      operator, built-in function, fluid, or thermophysical property.
      Only document features that are implemented and tested.
- [ ] **`docs/debugging_models.md`** — extend if the feature introduces a
      new failure mode or a new diagnostic file.
- [ ] **`docs/solver_roadmap.md`** — update if an algebraic-solver roadmap
      item is now delivered, or if the new feature replaces a planned approach.
- [ ] **`docs/integral_table.md`** — update if the change is in the dynamic
      solver (`INTEGRAL`): behaviour, the cost of a step, or a planned item.
- [ ] **`docs/gui.md`** — required for any GUI-visible change.
- [ ] **`docs/docs.html`** — if you add a brand-new `.md` page to
      `docs/`, append it to the sidebar nav so the in-app docs viewer
      can find it.
- [ ] Design plans that should not be published go to `docs/plans/`:
      subfolders of `docs/` are not embedded, so they are not served.

### 3.13 Build System

- [ ] **`CMakeLists.txt`** — `src/*.cpp` and `tests/*.cpp` are picked up
      automatically by `GLOB_RECURSE`, so most contributions need no
      build-system change. Only update CMake when adding a **new
      dependency**, a **new build option**, or **non-glob sources**
      (e.g. resource files).
- [ ] If you add a dependency, prefer `FetchContent` and pin a tag.
      Update the *Dependencies* table in `README.md`.
- [ ] The **model library** is the one dependency that is deliberately *not*
      pinned: `COOLSOLVE_LIBRARY_TAG` defaults to `main`, so each configure
      embeds the latest library (`cmake/embed_library.cmake` re-embeds it at
      every build). A release pins a tag (§9). Its file allow-list mirrors
      `EMBED_FILES` in the library's `tools/build_index.py`: change both
      together. See [GUI §9.6](gui.md#96-library-embedding).
- [ ] CoolProp is pinned to one commit, never `master` (see *Pinned CoolProp
      version* below).
- [ ] coolplot-core (the Diagrams tab) is pinned the same way, to a commit of
      the CoolPlot repository (`COOLSOLVE_COOLPLOT_PINNED_TAG`). Moving it means
      regenerating the fixtures of `tests/fixtures/coolplot/` with
      `tools/coolplot_fixtures.py` (the `[diagram]` tests refuse fixtures of
      another commit) and adapting `src/diagram/` to what fails
      ([CoolPlot integration](coolplot_integration.md) §6.4). On macOS the
      floating-point `to_chars`/`from_chars` calls of coolplot-core are
      substituted (`cmake/coolplot_charconv_compat.h`); the configure stops
      when a new commit calls them differently.
- [ ] Verify the **Windows, macOS and Linux build paths** for changes of the
      build system, of platform-specific code or of the packaging: run the
      *Release packages* workflow (`gh workflow run packages.yml --ref <branch>`,
      §9.6), which compiles with MSVC, Apple Clang and the GCC of Ubuntu 22.04
      and runs a smoke test on each; `build_installer.bat` and `coolsolve.nsi`
      stay the hand route for Windows.

#### Pinned CoolProp version

CoolProp changes fluid models and transport correlations, so it moves model
results. CoolSolve is therefore built with **one CoolProp commit**, set by
`COOLSOLVE_COOLPROP_PINNED_TAG` in `CMakeLists.txt` (the default of the cache
variable `COOLSOLVE_COOLPROP_TAG`): a CoolSolve commit determines its CoolProp
commit, on every branch, in the build scripts (`build_gui.sh`,
`build_installer.bat`) and for every developer. `coolsolve --version` prints
the CoolProp version and git revision actually linked, and the library
regression (`tools/test_models.py`, model library) warns when it is not the
revision of its baselines.

An existing build directory keeps the `COOLSOLVE_COOLPROP_TAG` it cached, so
`cmake` prints a **warning** when it differs from the pin. Align the directory
with `cmake -DCOOLSOLVE_COOLPROP_TAG=<pin> ..` (the `.fetchcontent_cache/`
checkout is reused). A commit hash is cloned with its full history (a shallow
clone only holds the branch tips); a branch or tag name stays shallow.

**Bumping the pin is a deliberate change**, made in its own commit:

1. Change `COOLSOLVE_COOLPROP_PINNED_TAG`, then reconfigure
   (`cmake -DCOOLSOLVE_COOLPROP_TAG=<new> ..`) and rebuild; check
   `coolsolve --version`.
2. Run `./coolsolve_tests` and `./coolsolve_tests "[examples-comprehensive]"`.
   Explain every test or example whose result changes (which CoolProp commit,
   or a CoolSolve problem); an expected value is edited only with the CoolProp
   commit and the reference value that justify it.
3. In the model library: set `COOLPROP_BASELINE` in `tools/test_models.py`, run
   the regression, and re-baseline only the targets whose differences are
   explained by CoolProp (library `docs/model_workflow.md`).
4. At a release, record the commit in [`versions.md`](versions.md) (§9.5).

---

## 4. Style and Coding Conventions

### C++ (C++17)

- Follow the existing file structure: declarations in
  `include/coolsolve/*.h`, definitions in `src/*.cpp`.
- Public APIs are commented with Doxygen blocks (`/** … */`).
- Prefer `const` and `noexcept` where they apply.
- Avoid raw pointers for ownership; use `std::unique_ptr` /
  `std::shared_ptr`.
- Use the existing `coolsolve::` namespace for all new symbols.
- New numerical algorithms must include a one-paragraph comment naming
  the source paper or textbook reference (see `solver_lm.cpp` for the
  pattern).

### TypeScript / React

- Functional components with hooks; no class components.
- State lives in Zustand stores (`gui/src/stores/`), never in component
  internal state if it crosses component boundaries.
- API calls go through `gui/src/api/client.ts`; do not call `fetch`
  directly from components.
- Prefer existing CSS variables (light/dark theme support) over
  hard-coded colours.

### Markdown / Documentation

- Use sentence case in headings.
- Wrap lines at ~80 characters where reasonable.
- Use code fences with language tags.
- Reference files with backticks (`` `src/solver.cpp` ``).

---

## 5. Performance Discipline

CoolSolve must remain a fast solver. The following rules apply to every
contribution:

1. **No new allocations in inner loops.** The Newton, LM, and
   TrustRegion solvers are called millions of times — any new code path
   reachable from `BlockEvaluator::evaluateBlock()` or the residual
   evaluation routines must be benchmarked.
2. **A new method or pass earns its place; a key does not replace the
   proof.** It enters as a strategy that only the developer calls, with a
   row in the policy benchmark. When it shows verified solutions that
   nothing else gives, in the same time and without a loss on the held-out
   set, it joins *Try Harder* (or *Solve*, if it costs nothing there), and
   needs no user key. A key whose other values win nothing on the benchmark
   for two releases is retired (§3.2).
3. **CoolProp calls are expensive.** Cache derived quantities; use the
   thread-local `AbstractState` cache (`coolpropCacheEnabled`) rather
   than going through `PropsSI`.
4. **Compare before and after, on what the user runs.** The policy
   benchmark runs *Solve* and *Try Harder* with and without guesses, on the
   examples (`./coolsolve_tests "[policy-benchmark]"`, under a minute) and
   on the library (`"[library-heldout]"`, some minutes), and writes a CSV
   file: `tools/compare_policy_benchmark.py before.csv after.csv` compares
   them cell by cell. A lost cell, another root, or more than ±10 % of work
   on the established models needs an explanation in the PR description
   ([Solver Roadmap §13](solver_roadmap.md)). `[solver-robustness]`, the
   matrix of the single strategies, takes much longer: once, before a
   release.
5. **Release builds only for benchmarks.** Debug builds are 10–50× slower
   (see *Build Type: Release vs Debug* in the README); never benchmark
   in Debug mode.

---

## 6. Pull Request Checklist

Copy the block below into your PR description and tick each box.

```markdown
### Integration checklist (see docs/contributing.md §3)

- [ ] §3.1  Language / parser / AST / IR / AD / inference / solution checker
- [ ] §3.2  Solvers / SolverOptions / table of option_keys.cpp
- [ ] §3.3  examples/coolsolve.conf entry + test_config coverage
- [ ] §3.4  GUI ConfigEditor entry
- [ ] §3.5  GUI components, API types & client, stores, EES Monaco language
- [ ] §3.6  REST endpoints in src/server.cpp
- [ ] §3.7  ZIP bundle round-trip (createZipBundle / extractZipBundle)
- [ ] §3.8  Debug-folder Markdown file + index entry
- [ ] §3.9  stdout / stderr / GUI Console wiring via Diagnostics
- [ ] §3.10 LaTeX report contribution + test_latex_report
- [ ] §3.11 New example .eescode + EXPECTED_SOLUTIONS entry
- [ ] §3.12 README + language_reference + relevant docs/*.md
- [ ] §3.13 CMakeLists.txt / dependency table (only if needed)

### Tests run locally

- [ ] `./coolsolve_tests` passes
- [ ] `./coolsolve_tests "[examples-comprehensive]"` passes
- [ ] (if GUI changed) Manual smoke test in `coolsolve --gui`

### Performance discipline (see §5)

- [ ] No new allocations in inner solver loops
- [ ] A new method or pass is justified by the policy benchmark (§5, rule 2)
- [ ] Policy benchmark: no lost cell, work within ±10 % of the baseline
```

---

## 7. Quick Reference — File Map

When in doubt, the table below tells you where the canonical owner of a
concern lives.

| Concern                                  | Canonical file(s)                                    |
|------------------------------------------|------------------------------------------------------|
| Parsing CoolSolve syntax                 | `src/parser.cpp`, `include/coolsolve/ast.h`          |
| Equation graph / blocks                  | `src/ir.cpp`, `src/structural_analysis.cpp`          |
| Automatic differentiation                | `src/autodiff_node.cpp`                              |
| Block evaluation                         | `src/evaluator.cpp`                                  |
| Solve: blocks, pipeline, tearing         | `src/solver.cpp`                                     |
| *Try Harder*: attempts and starting points | `src/solver_ladder.cpp`, `src/solver_starts.cpp`   |
| Convergence, noise floor, linear step    | `include/coolsolve/solver_common.h`, `src/solver_linear.cpp` |
| Verdict of a solve ("solved")            | `verifySolution` in `src/runner.cpp`                 |
| Physically impossible values             | `src/physical_bounds.cpp`                            |
| Per-strategy solvers                     | `src/solver_<name>.cpp`                              |
| Keys of `coolsolve.conf`, retired keys   | `src/option_keys.cpp`                                |
| Static config example                    | `examples/coolsolve.conf`                            |
| Solver options struct                    | `include/coolsolve/solver.h`                         |
| Post-solve verification                  | `src/solution_checker.cpp`                           |
| Debug-folder generation                  | `CoolSolveRunner::generateDebugOutput()` in `src/runner.cpp` |
| LaTeX report                             | `src/latex_report.cpp`                               |
| HTTP server / REST endpoints             | `src/server.cpp`                                     |
| ZIP bundle import/export                 | `createZipBundle` / `extractZipBundle` in `src/zip_bundle.cpp` (miniz); what the upload keeps: `/api/v1/files/upload` in `src/server.cpp`; tests: `tests/test_zip_bundle.cpp`, `tests/test_bundle_api.py` |
| GUI config editor                        | `gui/src/components/ConfigEditor.tsx`                |
| GUI Monaco syntax highlighting           | `gui/src/languages/ees.ts`                           |
| GUI Zustand stores                       | `gui/src/stores/modelStore.ts`, `uiStore.ts`         |
| GUI REST client                          | `gui/src/api/client.ts`, `types.ts`                  |
| GUI Console                              | `gui/src/components/Console.tsx`                     |
| Model library index / model-folder loader | `src/library_store.cpp`, `include/coolsolve/library_store.h` |
| `$INCLUDE` resolution (project folder, library) | `include/coolsolve/include_resolver.h`, `src/include_resolver.cpp`; import of the routines: `handleInclude()` in `src/parser.cpp`; the session's project: `includeResolverFor()` in `src/server.cpp` |
| Model library routes (`/library/`, `/api/v1/library/*`) | `src/server.cpp`                  |
| Model library embedding (build)          | `cmake/embed_library.cmake`, `CMakeLists.txt`        |
| CoolProp bibliography of the diagram badge (build) | `cmake/embed_bibtex.cmake`                    |
| GUI *Library* menu / opening a library model | `gui/src/components/LibraryMenu.tsx`, `gui/src/utils/library.ts` |
| Per-tab session ID                       | `gui/src/api/session.ts`, `getSession()` in `src/server.cpp` |
| GUI state read back from the session     | `gui/src/utils/sessionModel.ts` (`showSessionModel()`) |
| Model library tests                      | `tests/test_library_store.cpp`, `tests/test_includes.cpp`, `tests/test_library_api.py` |
| Library regression (every library model vs its `.sol`) | `tests/test_library_regression.cpp`            |
| Diagrams: lines, domain, plan, compose record (CoolPlot glue) | `src/diagram/`, `include/coolsolve/diagram/`; ideal gases: `diagram/ideal_gas`; humid air: `diagram/humid_air`; badge: `diagram/references`; SVG/PDF files of a chart and `coolsolve --diagram`: `writeDiagramFile()` in `diagram/engine` |
| Diagram routes (`/api/v1/diagram/*`), `diagrams.json` in the bundle | `src/server.cpp`                      |
| GUI Diagrams tab                         | `gui/src/components/diagram/`, `gui/src/utils/diagrams.ts` |
| Dashboards & model inputs (C++ core)     | `include/coolsolve/dashboard.h`, `src/dashboard.cpp`, `include/coolsolve/model_inputs.h`, `src/model_inputs.cpp`, `cmake/embed_dashboard_doc.cmake` |
| Dashboards & saved plots (server routes, bundle, library snapshots) | `src/server.cpp` (`/api/v1/dashboards/*`, `/api/v1/dashboard-data`, `/api/v1/inputs`, `/api/v1/plots/*`, `/d/{sid}/*`, `/library/.../dashboards/*.html`), `cmake/embed_library.cmake`, `src/library_store.cpp` |
| GUI Dashboards & saved plot tabs         | `gui/src/dashboard/` (runtime + templates), `gui/src/plots/figures.ts`, `gui/src/components/Dashboard{Host,Tab,Window,Menu}.tsx`, `AddDashboardModal.tsx`, `SavedPlotTab.tsx`, `gui/src/utils/session{Actions,Channel}.ts` |
| Dashboard tests                          | `tests/test_dashboard.cpp`, `tests/test_dashboard_standalone.py`, `tests/test_dashboard_api.py`, `tests/test_gui_dashboards.py`, `tests/fixtures/dashboards/`, `examples/dashboards/` |
| Diagram tests and CoolPlot fixtures      | `tests/test_diagram.cpp`, `tests/test_diagram_outputs.cpp` (badge, files, report, CLI), `tests/test_diagram_api.py`, `tests/test_gui_diagrams.py`, `tests/fixtures/coolplot/`, `tools/coolplot_fixtures.py`; the grouping of states on the library models: `tests/test_diagram_states_library.cpp` (hidden tag `[diagram-states-library]`) |
| Comprehensive example tests              | `tests/test_examples.cpp` (`EXPECTED_SOLUTIONS`)     |
| Policy benchmark (examples, library)     | `tests/test_policy_benchmark.cpp`, `tests/policy_benchmark.h`, `tools/compare_policy_benchmark.py` |
| Models that must not be solved           | `tests/test_solver_verdicts.cpp`                     |
| Solver robustness tests                  | `tests/test_solver_robustness.cpp`                   |
| Configuration parsing tests              | `tests/test_config.cpp`                              |
| Documentation strategy                   | `docs/documentation_strategy.md`                     |
| In-app docs sidebar                      | `docs/docs.html`                                     |

---

## 8. Reporting Issues

If you find a bug but do not have time to fix it, please file an issue
that includes:

1. The CoolSolve and CoolProp versions (`./coolsolve --version`).
2. The minimal `.eescode` reproducer (and `.initials` if relevant).
3. The output of `./coolsolve -d <model>.eescode` — the debug folder is
   the single most useful artefact for triage. Attach it as a ZIP.
4. The expected vs. observed behaviour.

For solver-convergence bugs, also attach the relevant section of
`solver_robustness_report.md` if available, and read
[Debugging Models](debugging_models.md) before opening the issue.

---

Thanks again for contributing! Following this guide keeps CoolSolve fast,
correct, and pleasant to maintain.

---

## 9. Release Process

This section documents the steps to publish a new numbered release of
CoolSolve (e.g. `v0.3`, `v1.0`, …). Follow them in order.

### 9.1 Decide on the version number

CoolSolve uses **semantic versioning** with two components: `MAJOR.MINOR`.
- Increment **MINOR** for any release that adds new features without breaking
  existing `.eescode` models or `coolsolve.conf` files.
- Increment **MAJOR** only if the release breaks backward compatibility (e.g.
  the language syntax changes in an incompatible way).

### 9.2 Update version strings

Edit only these three files; everything else (`--help`, `--version`, the installer title, Add/Remove Programs,
the `.deb` and `.dmg` names and metadata) derives from them:

| File | Change (example for 0.5) |
|------|--------------------------|
| `CMakeLists.txt` | `project(CoolSolve VERSION 0.5.0 LANGUAGES CXX)` |
| `coolsolve.nsi` | `!define VERSION "0.5"` and `!define COOLPROP_VERSION "8.1.0dev (8eb3b778)"`: the version and the short hash of the pinned CoolProp (`COOLSOLVE_COOLPROP_PINNED_TAG`, §9.3), which moves between releases |
| `coolsolve.rc` | `FILEVERSION 0,5,0,0`, `PRODUCTVERSION 0,5,0,0`, `"FileVersion"` and `"ProductVersion"` `"0.5.0.0"` |

### 9.3 Tag the model library, check CoolProp

A release embeds a **tagged** library, so that it can be rebuilt identically. The library tag has the name of the
release and goes on a commit **pushed** to GitHub (the builds clone it from there; uncommitted work of a local
checkout is not in it):

```bash
cd ../CoolSolve_Library
git fetch origin
git tag -a vX.Y origin/main -m "CoolSolve Library vX.Y"
git push origin vX.Y
```

Its number of models (for §9.5): `git show vX.Y:library.json` (`models`, and their `status`).

The CoolProp of a build is the pinned commit (*Pinned CoolProp version* in §3.13): `coolsolve --version` prints
its version and git revision; `git -C .fetchcontent_cache/coolprop-src log -1 --format='%h %ad' <pin>` its date.

### 9.4 Release build and tests

Build the release in a **separate build directory**, with the library tag:

```bash
mkdir -p build-release && cd build-release
cmake --fresh -DCMAKE_BUILD_TYPE=Release -DCOOLSOLVE_LIBRARY_TAG=vX.Y ..
make -j$(nproc) coolsolve coolsolve_tests
./coolsolve --version          # CoolSolve X.Y.0, the CoolProp pin, the commit of the library tag
```

`--fresh` (CMake 3.24) forgets the cache of the former release, which keeps its CoolProp commit.

A development build directory may embed something else than the tag: a cached `FETCHCONTENT_SOURCE_DIR_COOLSOLVELIBRARY`
embeds a local checkout (`--version` then shows `<commit>+local-changes`) and `FETCHCONTENT_FULLY_DISCONNECTED`
skips the fetch. The binary directories of the dependencies are shared by all build directories
(`.fetchcontent_cache/*-build`): never build two directories at the same time, and re-run `cmake ..` in the
development directory afterwards.

```bash
./coolsolve_tests
./coolsolve_tests "[examples-comprehensive]"
./coolsolve_tests "[library-regression]"           # the models of the tagged library against their .sol
python3 ../tests/test_library_api.py --auto
python3 ../tests/test_bundle_api.py --auto
./coolsolve_tests "[solver-robustness]"            # last, once, on an idle machine (§5); commit the report
```

All must pass; compare `examples/solver_robustness_report.md` with the previous report cell by cell and explain
every lost cell before going on.

### 9.5 Version history and README

In [`docs/versions.md`](versions.md), the *Next release (unreleased)* section becomes
`## vX.Y — Month Year (current)`, and *(current)* leaves the previous heading. The section has:

1. a table: the three download links (§9.7 gives their fixed URLs, so they are written before the packages
   exist), the GitHub release, the CoolProp commit and date, the library tag and its number of models, the demo;
2. *Installing*: the first-run notes of each platform (SmartScreen, Gatekeeper, `apt install`);
3. *Behaviour changes* (results that can move), *New*, *Fixed*, *Dependencies*.

Write the changelog from `git log --oneline vPREV..main`, not only from the notes gathered under *Next release*:
they miss what was merged without a note. In `README.md`, *Try CoolSolve* lists the three downloads of the new
version. These edits are committed **before** the packages are built (§9.6): the binaries embed the documentation,
and the tag must be the commit they were built from.

### 9.6 Build the packages

The workflow `.github/workflows/packages.yml` builds the Windows installer, the macOS disk image and the Linux
package of one commit on GitHub-hosted machines ([Desktop Application §2](desktop_app_options.md#2-building-the-packages-of-a-release)):

```bash
git push origin main
gh workflow run packages.yml --ref main -f library_tag=vX.Y
gh run list --workflow packages.yml --limit 1      # the run id
gh run watch <run-id>                              # 30-90 min
gh run download <run-id> --dir dist                # dist/coolsolve-{windows,macos,linux}/
```

`gh` must be installed and logged in (`sudo apt install gh`, `gh auth login`). A failed job: `gh run view <run-id>
--log-failed`; fix on `main` and run again (the tag is not there yet). A macOS job *cancelled* after 15 minutes found
no free machine: `gh run rerun <run-id> --failed`, once the run has ended. A change of the build itself is better
tried on a branch (`--ref <branch>`): when the packages are good, fast-forward `main` to the commit they were built
from. Never commit the packages (`.gitignore`). The Windows installer can still be built by hand (`set
"LIBRARY_TAG=vX.Y"` then `build_installer.bat`), the `.deb` with `tools/package_deb.sh` (it then requires the glibc of
the build machine).

### 9.7 Tag and publish

Tag the commit the packages were built from (the run shows it: `gh run view <run-id>`), and publish:

```bash
git tag -a vX.Y <commit> -m "CoolSolve vX.Y"
git push origin vX.Y
tools/release_notes.sh vX.Y > dist/notes.md       # the vX.Y section of versions.md, links made absolute
gh release create vX.Y --repo CoolProp/CoolSolve --title "CoolSolve vX.Y" --notes-file dist/notes.md \
  dist/coolsolve-windows/CoolSolve_vX.Y_Installer.exe \
  dist/coolsolve-macos/CoolSolve_vX.Y_macOS_universal.dmg \
  dist/coolsolve-linux/coolsolve_X.Y.0_amd64.deb
```

The download URLs are fixed by the tag and the file names:

```
https://github.com/CoolProp/CoolSolve/releases/download/vX.Y/CoolSolve_vX.Y_Installer.exe
https://github.com/CoolProp/CoolSolve/releases/download/vX.Y/CoolSolve_vX.Y_macOS_universal.dmg
https://github.com/CoolProp/CoolSolve/releases/download/vX.Y/coolsolve_X.Y.0_amd64.deb
```

Check that each one downloads (`curl -sIL <url> | grep -i content-length`). Releases up to v0.2 point to the
legacy dox.uliege.be host; new releases use GitHub Releases only.

### 9.8 After the release

- Deploy the online demo ([Deployment Guide](deployment_ubuntu_apache.md)); it builds `main` with the library's
  `main`.
- Start a `## Next release (unreleased)` section at the top of `docs/versions.md` for the notes of the next changes.
- Re-run `cmake ..` in the development build directory (§9.4).

### 9.9 Checklist

```markdown
- [ ] Version bumped in CMakeLists.txt, coolsolve.nsi (with the CoolProp pin), coolsolve.rc
- [ ] Library tagged vX.Y on a pushed commit, tag pushed
- [ ] Release build in build-release/ with -DCOOLSOLVE_LIBRARY_TAG=vX.Y; --version checked
- [ ] Tests pass: unit, examples-comprehensive, library-regression, test_library_api/test_bundle_api, solver-robustness (report committed)
- [ ] docs/versions.md (vX.Y section from git log, Installing, three links) and README downloads, committed
- [ ] Workflow packages.yml green on that commit; the three packages downloaded
- [ ] Tag vX.Y on the built commit, pushed; release created with tools/release_notes.sh and the three packages
- [ ] Download URLs checked; demo deployed; Next release section started
```

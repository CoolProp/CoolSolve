<p align="center">
  <img src="docs/logo_coolsolve.png" alt="CoolSolve" width="200">
</p>

# CoolSolve

CoolSolve is a parser, structural analyzer, and equation solver using a language compatible with EES (Engineering Equation Solver), designed as an open-source alternative that integrates with CoolProp for thermodynamic property calculations.

![CoolSolve GUI](docs/coolsolve_gui.png)

## Try CoolSolve

### Desktop Application (v0.6)

| Platform | Download |
|----------|----------|
| Windows 10/11 (x64) | **[CoolSolve_v0.6_Installer.exe](https://github.com/CoolProp/CoolSolve/releases/download/v0.6/CoolSolve_v0.6_Installer.exe)** |
| macOS 12+ (Apple Silicon and Intel) | **[CoolSolve_v0.6_macOS_universal.dmg](https://github.com/CoolProp/CoolSolve/releases/download/v0.6/CoolSolve_v0.6_macOS_universal.dmg)** — not signed by Apple: on the first opening, *System Settings → Privacy & Security → Open Anyway* |
| Ubuntu 22.04+ / Debian 12+ (x64) | **[coolsolve_0.6.0_amd64.deb](https://github.com/CoolProp/CoolSolve/releases/download/v0.6/coolsolve_0.6.0_amd64.deb)** — `sudo apt install ./coolsolve_0.6.0_amd64.deb` |

The application runs its server in a console (Windows), Terminal (macOS) or terminal (Linux) window and opens the GUI
in the default browser; closing that window stops CoolSolve. Installation details: [Version History](docs/versions.md#installing).

See [Version History](docs/versions.md) for all releases, changelogs, and
the CoolProp version bundled in each release.

### Online Demo

Try CoolSolve in your browser: **[https://coolsolve.squoilin.eu/](https://coolsolve.squoilin.eu/)** — and browse the model library at **[/library/](https://coolsolve.squoilin.eu/library/)**.

> **⚠ Disclaimer**: The online demo runs on a private server and corresponds to the latest development version, which may not always be stable. Under high load, the server may respond slowly or be temporarily unavailable.

## Features

- **Parser**: Parses CoolSolve source code (`.eescode` files) into an AST — variables, equations, procedural blocks (`FUNCTION`, `PROCEDURE`, `CALL`), control flow (`IF-THEN-ELSE`, `DUPLICATE`, `REPEAT-UNTIL`, `GOTO` with numeric statement labels in routine bodies), directives (including the conditional compilation `$IF` / `$IFNOT` / `$ELSE` / `$ENDIF`, `$CONSTANT` and `$INCLUDE`), array subscripts and array ranges (`X[1..n]` as arguments, outputs and in routine headers), and named function arguments.

- **Structural Analysis**: Decomposes the equation system into solvable blocks using the Hopcroft–Karp matching algorithm and Tarjan's SCC algorithm.

- **Automatic Differentiation**: Forward-mode AD with exact analytical derivatives for all arithmetic, transcendental, and CoolProp functions — no finite differences.

- **Solver**: *Solve* is Newton's method on each block; *Try Harder* (below) adds the other methods when it fails:
  - **Newton + Line Search**, with a sparse factorisation of the large blocks
  - **Pseudo-Transient Continuation** (cautious steps that grow to Newton's as the residual falls)
  - **Trust-Region Dogleg** with optional hybrd-style Broyden reuse
  - **Levenberg-Marquardt** with geodesic acceleration
  - **Multi-dimensional Bisection** (derivative-free, for singular Jacobians)
  - **Homotopy Continuation** (for distant starting points)
  - **KINSOL** (opt-in: Dennis-Schnabel line search, Picard, Anderson-accelerated fixed-point)
  - **Structural Tearing** (equation tearing for large blocks)
  - **New starting points**: thermodynamic states spread over the known temperatures and pressures of the model, with consistent properties

- **CoolProp Integration**: Thermodynamic property calculations via the low-level `AbstractState` API (2–5× faster than `PropsSI`), with analytical derivatives and thread-local caching. Every pure fluid of CoolProp is a fluid by its CoolProp name, and every incompressible as `'INCOMP::<key>'` (thermal oils, liquid metals, glycols, brines; EES's brine names too). CoolProp mixtures are accepted as fluids (`'R245fa[0.5]&R134a[0.5]'`, with a warning that mixture properties are predictive), natural gases with the GERG-2008 model (`'GERG2008::Methane[0.9]&Ethane[0.1]'`). The lithium bromide - water solution of the absorption machines is available through the EES ASHRAE routines `X_LIBR`, `H_LIBR`, `T_LIBR` and `P_LIBR` (`X_LIBR('SI', T, P)`, analytical derivatives), `VISC_LIBR` and `COND_LIBR` (CoolProp's fits; see [Language Reference §5](docs/language_reference.md#libr-h2o-solutions-ees-ashrae-routines)). The ammonia-water mixture is the EES fluid `NH3H2O` (any three of T, P, X, Q, H, S, U, V) and the procedure `CALL NH3H2O(Code, In1, In2, In3 : T, P, x, h, s, u, v, q)`, on the IAPWS G4-01 formulation with exact derivatives (EES uses another model, so results agree within about 1 %; see [Language Reference §5](docs/language_reference.md#ammonia-water-nh3h2o)). The combustion species that CoolProp has no fluid for, `OH`, `H`, `O`, `N`, `NO` and `NO2`, are ideal gases like `N2` and `CO2` (any two of T, P, h, u, d, s; exact derivatives; the enthalpy of formation and the third-law entropy of EES), evaluated from the NASA-Glenn 9-coefficient polynomials (`thermo.inp` of NASA CEA, 200 K to 20000 K, `NO2` to 6000 K; thermodynamic properties only, see [Language Reference §5](docs/language_reference.md#ideal-gases)). `LowerHeatingValue(Fuel)` and `HigherHeatingValue(Fuel)` give the heating values at 25 °C of the ideal-gas fuels of C, H and O (J/kg of fuel; see [Language Reference §3](docs/language_reference.md#heating-values-lowerheatingvalue-and-higherheatingvalue)). The EES procedure `CALL NASA(Species$, T : cp, h, s)` is built in on the same table of 22 species (molar cp, h and s in the units of the model, exact derivatives, outputs may be left out; see [Language Reference §7](docs/language_reference.md#call-nasa-nasa-glenn-species-properties)). The chemical equilibrium of the 14 combustion species (H2, O2, H2O, CO, CO2, OH, H, O, N2, N, NO, NO2, CH4, Ar) is the EES procedure `CALL CHEM_EQUIL(P, T, A\O, C\O, H\O, N\O : x_H2, …, x_Ar)`: minimum Gibbs energy on the same NASA-Glenn data, exact derivatives, so adiabatic flame temperatures with dissociation are solved directly (see [Language Reference §7](docs/language_reference.md#call-chem_equil-chemical-equilibrium-of-combustion-products)).

- **Lookup Tables**: 1D/2D interpolation, cell access, text cells (`LOOKUP$`, the replacement of string arrays, which are not supported), the row of a key (`LOOKUP$ROW`), and aggregate functions from external CSV files, usable in equations, in `FUNCTION`/`PROCEDURE` bodies and in `INTEGRAL` models. A GUI panel lets you create and edit tables in-browser.

- **Equation-Based Dynamic Solving (`INTEGRAL`)**: Solve initial-value DAE models in the EES integral form (`y = y0 + INTEGRAL(dydt, t, t0, tf)`). Supports coupled ODEs, algebraic variables, RK4/RK45/Euler integrators, a variable-order BDF integrator for stiff models, Richardson extrapolation, and an **Integral** GUI tab. See [Language Reference §12](docs/language_reference.md#12-equation-based-integration-dynamicdae-solving) and [docs/integral_table.md](docs/integral_table.md).

  - **Solution Verification**: a model is solved only when every equation, evaluated again at the solution, is met (LHS ≈ RHS): the same verdict in the command line, the GUI and the parametric studies. A stalled iteration is no solution, and warnings point out a physically impossible value or variables that the equations do not determine.

  - **Try Harder**: recovery of a failed solve, in one click or with `--try-harder`. After a failed run the GUI's *Solve* button becomes *Try Harder*: the blocks that *Solve* solves are solved the same way, and one that fails is reformulated, then tried with other methods and from other starting points, in parallel and for one minute at most. The result does not depend on the number of threads, and the console says what worked. Editing the model, the initials, or the configuration restores the *Solve* button.

- **Output Formats**: JSON, LaTeX, `.sol` files, CSV trajectory files, and a comprehensive **Debug Mode** (`-d`) folder.

- **GUI & REST API**: Embedded single-page app (React/TypeScript) with a code editor, variable table, parametric studies, thermodynamic diagrams, and ZIP bundle round-trip (*Open* reads the ZIP files of any zip tool and says why when one cannot be opened). The server listens on this computer only unless started with `--host`, and refuses cross-site and DNS-rebinding requests. See [GUI & REST API](docs/gui.md).

- **Thermodynamic Diagrams**: log(p)-h, T-s, h-s, p-s, p-ρ, T-ρ, p-T and T-h charts of the model's fluid — pure fluids, CoolProp mixtures, incompressible solutions at their concentration and ideal gases (on CoolSolve's EES/JANAF basis) — and psychrometric and Mollier charts of humid air, in the model's units, with isolines, themes, zoom and the solved cycle on top: states grouped from the model's property calls, or the elements of arrays (any number of overlays), paths along the processes (isobars through the dome, isentropes, …), values on hover. Drawn by the C++ core of [CoolPlot](https://github.com/CoolProp/CoolPlot) from lines computed by the pinned CoolProp (`CoolProp::Plot`) with the model's backend, with a badge naming the equation of state; downloads as SVG or PDF, vector figures in the LaTeX report, the chart spec for CoolPlot in Python, and `coolsolve --diagram` on the command line. Multiple diagrams (`diagrams.json`) and saved parametric/integral plots (`plots.json`) can be pinned as bottom-panel tabs and embedded in dashboards. See [GUI §6.8](docs/gui.md) and [CoolPlot Integration](docs/coolplot_integration.md).

- **HTML Dashboards**: HTML/SVG pages of a model (`dashboards/<name>.html`): values on a flow diagram drawn from its units and pipes, inputs (sliders, numbers, choices) that rewrite their line of the model, GUI actions and presets, the diagrams and plots saved in the GUI, and playback of `INTEGRAL` trajectories and parametric sweeps. Opened in one click over the editor or in a pop-up window (sandboxed), checked against the model (`--dashboard-check`), exported as one offline HTML file (`--dashboard-export`), and written by hand, from a template or with an AI assistant, a simple chatbot included (`--dashboard-prompt`). They travel in the ZIP bundle and in model-library folders. See [Dashboards](docs/dashboards.md).

- **Model Library**: The GUI binary embeds the [CoolSolve Library](https://github.com/IntSusEnergySystems/CoolSolve_Library) — documented, verified EES models (cycles, components, heat transfer, HVAC, …). The toolbar **Library** button follows the library taxonomy and opens a whole model folder (code, initial values, lookup tables, configuration) in one click; the dashboard at `/library/` lists every model, blocked ones included, with an *Open in CoolSolve* link on each. The library is fetched at build time, always at its latest version. Any model imports the functions and procedures of a library model, or of another `.eescode` file of its folder, with **`$INCLUDE <name>`** — in the CLI and the GUI alike (a file of the folder takes precedence over a library model of the same name; the Library menu copies the line, an include bar opens each included file in its own window, the ZIP bundle carries them; e.g. `$INCLUDE hx_ees_function` for the EES `HX` function). See [Model Library Support](docs/model_library_support.md) and [Language Reference §7](docs/language_reference.md#include-functions-and-procedures-of-another-file).

- **Usage Log**: In GUI mode, every solve or *Try Harder* attempt appends one CSV line to a local log file (timestamp, model name and size, outcome, duration, client IP, version). Written after the solve completes, with no impact on solving. Aggregated statistics are available on a hidden `/stats` dashboard, which shows client networks, never full addresses. See [GUI & REST API](docs/gui.md).

## Documentation

| Document | Description |
|----------|-------------|
| [Language Reference](docs/language_reference.md) | CoolSolve language syntax, built-in functions, and configuration keys |
| [Dynamic Solving](docs/integral_table.md) | Equation-based `INTEGRAL` / `$IntegralTable`: algorithms, the cost of a step, limitations, and what is planned next |
| [Debugging Models](docs/debugging_models.md) | Diagnosing and fixing solver failures |
| [Importing EES Models](docs/ees_import.md) | Reading binary EES files (equations, guesses, stored solution, tables, units) and importing/verifying them in CoolSolve |
| [Model Library](https://github.com/IntSusEnergySystems/CoolSolve_Library) | The curated EES model collection, embedded in the GUI: toolbar **Library** button, dashboard at `/library/` |
| [Model Library Support](docs/model_library_support.md) | How CoolSolve embeds and serves the [CoolSolve Library](https://github.com/IntSusEnergySystems/CoolSolve_Library), the features it needs, and the register of EES gaps found while importing models |
| [Solver Roadmap](docs/solver_roadmap.md) | Algebraic solver: architecture, algorithms, measured results, and what is planned next |
| [Solid Phases (design study)](docs/solid_phase_properties.md) | Proposal for ice, dry ice, PCM and brine freezing properties coherent with CoolProp (not implemented) |
| [GUI & REST API](docs/gui.md) | Web interface, REST API, and parametric studies |
| [Dashboards](docs/dashboards.md) | HTML dashboards: v1 authoring contract, CLI validation and standalone export |
| [CoolPlot Integration](docs/coolplot_integration.md) | The Diagrams tab on CoolPlot: architecture, REST contract, diagram definitions, phases and status |
| [Deployment Guide](docs/deployment_ubuntu_apache.md) | Deploying CoolSolve on Ubuntu with Apache |
| [Desktop Application](docs/desktop_app_options.md) | Installers for Windows, macOS (`.dmg`, built on GitHub Actions) and Linux (`.deb`), the release checklist, native-window options |
| [Contributing Guide](docs/contributing.md) | Workflow and integration checklist for new features and bug fixes |
| [Version History](docs/versions.md) | Release notes, download links, and CoolProp version per release |

## Performance and Roadmap

The algebraic solver — algorithms, measured robustness, and what is planned
next — is the [Solver Roadmap](docs/solver_roadmap.md). The dynamic solver
(`INTEGRAL`) — integrators, the cost of a step, and what is planned next — is
[Dynamic Solving](docs/integral_table.md).

## File Formats

CoolSolve uses several file formats for input and verification:

- **.eescode**: The EES source code to be parsed and solved.
- **diagrams.json**, **plots.json**: saved thermodynamic diagrams and saved parametric/integral plots of a model, in its folder.
- **dashboards/**: the HTML [dashboards](docs/dashboards.md) of the model, with their images in `dashboards/assets/`.
- **.initials**: Initial values for variables, used to seed the solver or evaluator. Format: `variable=value` (one per line).
- **coolsolve.conf**: Optional solver configuration, one `key = value` per line, placed in the **same folder** as the `.eescode` file: only the keys it sets override the defaults. Every key, with its default and when to change it, is documented in **[`examples/coolsolve.conf`](examples/coolsolve.conf)**; a model should need none of them. The *Config* tab of the GUI edits the keys of the first two parts of that file (User and Expert); the third part (Developer) tunes the single methods. The main groups:
  - **Solve**: `tolerance`, `maxIterations`, `timeoutSeconds` (of a whole solve), `threads`.
  - **Methods** (Expert): those of *Solve* (`solverPipeline`; default `Newton`) and of *Try Harder* (`deepSearchPipeline`), the new starting points (`multiStartMode`), tearing, equation and variable scaling.
  - **CoolProp**: backend (with the size of the tables of a tabular one), AbstractState API, analytical derivatives, caching, superancillaries, the Chebyshev density solver of the mixtures and the Chebyshev fits of the incompressibles (CoolProp 8.1; off: CoolProp 8.0's results).
  - **Dynamic models** (`INTEGRAL`): integrator, step size, error control, `$IntegralTable` output interval.
  - **LaTeX report**: generation and compiler.

## Building

### Prerequisites

- C++17 compatible compiler (GCC 7+, Clang 5+, or MSVC 2019+)
- CMake 3.16 or later
- Git (for fetching dependencies, including the model library of GUI builds)
- Python 3 (required by CoolProp's CMake scripts at configure time)
- Node.js 18+ and npm (required to build the React GUI frontend)

On Ubuntu/Debian, install all prerequisites at once:

```bash
sudo apt update && sudo apt install -y build-essential cmake git python3 nodejs npm
```

### How Dependencies Are Handled

CoolSolve is a **standalone library** that automatically downloads all its dependencies using CMake's FetchContent mechanism:

| Dependency | Purpose |
|------------|---------|
| **CoolProp** | Thermodynamic property calculations; the miniz library it compiles in reads the ZIP bundles of the GUI |
| **cpp-peglib** | PEG parser generator |
| **nlohmann/json** | JSON serialization |
| **Eigen** | Linear algebra |
| **Catch2** | Unit testing |
| **coolplot-core** | Composition and SVG/PDF writing of the thermodynamic diagrams (`cpp/` of [CoolPlot](https://github.com/CoolProp/CoolPlot), pinned like CoolProp: `COOLSOLVE_COOLPLOT_PINNED_TAG`) |
| **CoolSolve Library** | Model collection embedded in the GUI binary (`COOLSOLVE_EMBED_LIBRARY`, GUI builds only) |

The **CoolSolve Library** is fetched like CoolProp but follows its `main` branch: every `cmake` configure pulls the latest pushed version, and every `cmake --build` re-embeds whatever is on disk, so a GUI binary always carries the current library (`coolsolve --version` prints its commit). To embed a local checkout instead (uncommitted changes included), or to build without it:

```bash
cmake -DFETCHCONTENT_SOURCE_DIR_COOLSOLVELIBRARY=/path/to/CoolSolve_Library ..
cmake -DCOOLSOLVE_EMBED_LIBRARY=OFF ..                  # no library in the binary
cmake -DFETCHCONTENT_FULLY_DISCONNECTED=ON ..           # offline: use what is already fetched
```

Dependencies are cached in `.fetchcontent_cache/` at the project root. This cache **persists across build folder deletions**, so you won't need to re-download dependencies if you clean and rebuild. The first `cmake` run will take several minutes to fetch CoolProp (full history, as the pinned commit is not a branch tip) and its submodules; subsequent runs take only a few seconds.

### Build Steps

```bash
mkdir build && cd build
cmake ..
make -j$(nproc)
```

This will build:
- `coolsolve` - The main executable
- `coolsolve_tests` - The test suite

### Building on Windows

#### Prerequisites
- **[Visual Studio 2022](https://visualstudio.microsoft.com/)** with the **"Desktop development with C++"** workload (includes MSVC, CMake, and Windows SDK)
- **[Python 3](https://www.python.org/downloads/)** (or Anaconda) — required by CoolProp's CMake scripts; must be on `PATH`
- **[Node.js](https://nodejs.org/)** (v18+) — required to build the embedded React GUI
- **[NSIS](https://nsis.sourceforge.net/Download)** — to generate the single-file installer (optional, installer only)

#### Building the GUI frontend
The React frontend must be built before CMake can embed it into the binary:
```bat
cd gui
npm ci
npm run build
cd ..
```
This produces `gui/dist/` which CMake will embed into the `.exe`.

#### CMake build (Developer PowerShell for VS 2022)
```bat
mkdir build
cd build
cmake .. -G "Visual Studio 17 2022" -A x64 -DCOOLSOLVE_BUILD_GUI=ON -DCOOLSOLVE_BUILD_TESTS=OFF
cmake --build . --config Release --target coolsolve
```

The compiled binary is at `build\Release\coolsolve.exe` and is fully self-contained: the Visual C++ runtime is linked into it, and `python tools\check_windows_exe.py build\Release\coolsolve.exe` checks that it needs no DLL that Windows does not have.

#### Generating the installer
After a successful build:
```bat
makensis coolsolve.nsi
```
This produces `CoolSolve_vX.Y_Installer.exe`, a single-file installer that:
- Installs to `Program Files\CoolSolve`
- Adds a Start Menu shortcut
- Associates `.eescode` files with CoolSolve (double-click to open)
- Includes an uninstaller

#### One-click build script
A convenience script `build_installer.bat` in the project root automates all steps above. Edit the paths at the top of the file if your Visual Studio, Anaconda, or NSIS installations are in non-default locations, then right-click → **Run as Administrator**.

### Build Type: Release vs Debug

**Important**: CoolSolve defaults to **Release** mode for optimal performance. CoolProp property calculations are computationally intensive, and Debug mode can be **10-50x slower** than Release. **Do not switch to Debug** for routine work, benchmarks, or robustness reports — only when you genuinely need a debugger on the C++ code. **When you are done debugging, always switch back to Release and rebuild:**

```bash
cmake -DCMAKE_BUILD_TYPE=Release ..
cmake --build . -j$(nproc)    # or: make -j$(nproc)
```

```bash
# Default: Release mode (recommended)
cmake ..

# Explicitly set Release mode
cmake -DCMAKE_BUILD_TYPE=Release ..

# Debug mode (C++ debugger only — revert to Release afterwards!)
cmake -DCMAKE_BUILD_TYPE=Debug ..
```

If you experience slow solve times, verify you're building in Release mode:
```bash
# Check current build type (must show Release)
grep CMAKE_BUILD_TYPE CMakeCache.txt
```

### Updating CoolProp Version

CoolSolve is built with **one pinned CoolProp commit**, recorded in `CMakeLists.txt`
(`COOLSOLVE_COOLPROP_PINNED_TAG`): a CoolSolve commit therefore determines the property
library its results come from. `coolsolve --version` prints the CoolProp version and git
revision actually linked. To build with another CoolProp (tag, branch or commit):

```bash
cmake -DCOOLSOLVE_COOLPROP_TAG=v6.6.0 ..      # a tag
cmake -DCOOLSOLVE_COOLPROP_TAG=abc123def ..   # or a commit hash
```

An existing build directory keeps the value it cached: when it differs from the pin,
`cmake` prints a warning with the command that aligns it
(`cmake -DCOOLSOLVE_COOLPROP_TAG=<pin> ..`). Bumping the pin is a deliberate change, see
[Contributing](docs/contributing.md#pinned-coolprop-version).

### Cleaning the Build

```bash
# Clean build artifacts only (keeps dependency cache)
rm -rf build && mkdir build && cd build && cmake .. && make -j$(nproc)

# Full clean including dependency cache (will re-download everything)
rm -rf build .fetchcontent_cache
```

## Usage

### Basic Usage

```bash
# Parse a .eescode file and output JSON analysis
./coolsolve input.eescode

# Output LaTeX equations
./coolsolve -f latex input.eescode

# Save output to a file
./coolsolve -o output.json input.eescode
```

### Debug Mode

Debug mode creates a folder containing all analysis information, useful for understanding the equation structure and debugging. For a complete guide on diagnosing and fixing solver failures (including the simplified-model workflow), see [Debugging Models](docs/debugging_models.md).

```bash
# Create debug output in <input>_coolsolve/ folder
./coolsolve -d input.eescode

# Specify custom debug output directory
./coolsolve -d my_debug_folder input.eescode
```

The debug folder contains:
| File | Description |
|------|-------------|
| `README.md` | Index of all generated files |
| `coolsolve.conf` | Copy of solver config from source folder (if present) |
| `report.md` | Model statistics, block summary, the branch kept by each `$IF`/`$IFNOT` directive and the files read by `$INCLUDE` |
| `variables.md` | Variable mapping table (Markdown) |
| `variables.csv` | Variable mapping (CSV for external tools) |
| `equations.md` | Equations grouped by solution block |
| `analysis.json` | Full JSON analysis data |
| `coolsolve_residuals.md` | LHS, RHS and residual of every equation: at the solution, or where the solve stopped (the failed block at its solver's last iterate) |
| `equations.tex` | LaTeX formatted equations |
| `incidence.md` | Variable-equation incidence matrix |
| `evaluator.md` | Evaluator structure and block evaluation tests |
| `integral.md` | Integral solver report (dynamic/`INTEGRAL` models) |
| `integral_table.csv` | Full trajectory CSV (dynamic/`INTEGRAL` models) |
| `solution_check.md` | Post-solve equation verification (LHS vs RHS for every equation) |
| `solver_singular_diagnostics.md` | Residuals and Jacobian of the first block that failed with a singular Jacobian, with its non-finite entries and zero rows/columns |
| `solver_final_residuals.md` | Residual of every equation of the block that did not converge, at its solver's last iterate, weighted as the convergence test and sorted worst first, with the block's variables, their last change and their guess |
| `original.eescode` | Copy of the original input |

### Command Line Options

| Option | Description |
|--------|--------------|
| `-o, --output <file>` | Output file (default: stdout); with `--diagram`, the chart (`.svg` or `.pdf`) |
| `-f, --format <fmt>` | Output format: `json`, `latex` (default: json) |
| `-d, --debug [dir]` | Create debug output folder |
| `-g, --guess` | Update .initials file with solution on success |
| `--no-sol` | Do not write the .sol file (an existing one is left untouched) |
| `--no-superancillary` | Disable CoolProp superancillary functions |
| `--try-harder` | Try other methods and other starting points on the blocks that Newton does not solve (the *Try Harder* button of the GUI) |
| `--diagram <file>` | Solve the model, then draw a diagram of a diagram definitions document (the `diagrams.json` of a ZIP bundle, saved by the Diagrams tab) with the solution, to `-o chart.svg` or `-o chart.pdf` (the format from the extension; the spec's page size, 576 × 432 pt by default). The PDF embeds TrueType fonts found on the system (e.g. DejaVu Sans) |
| `--diagram-name <name>` | The diagram of the document to draw (default: the first one) |
| `--dashboard-prompt` | Print an LLM dashboard authoring prompt for the model (uses `.sol` if present; `--request <text>`, `--no-code`) |
| `--dashboard-check <file>` | Statically check a dashboard HTML file against the model (Markdown or `--format json`; exit 1 on errors) |
| `--dashboard-export <file>` | Solve the model (or read `<model>.sol` with `--from-sol`) and write a single self-contained HTML dashboard to `-o <out.html>` (`--dashboard-max-rows <N>` decimates large integral tables, default 5000). The options in parentheses need their `--dashboard-*` command |
| `--version` | Print the CoolSolve version, the CoolProp version and git revision, (GUI builds) the embedded model library commit, and the coolplot-core version with its CoolPlot commit |
| `--gui [port]` | Start the GUI web server (default port: 8550); with an input file, open it in the GUI |
| `--no-browser` | Do not open the browser automatically (with `--gui`) |
| `--host <address>` | Address the GUI server listens on (default: `127.0.0.1`, this computer only; `0.0.0.0` = every network interface, with a warning: the GUI has no authentication) |
| `--allowed-host <name>` | Host name the GUI server answers to, besides `localhost` and IP addresses (repeatable; e.g. the domain behind a reverse proxy). See [GUI section 4](docs/gui.md#4-rest-api-reference) |
| `-h, --help` | Show help message |

### Performance Options

#### Superancillary Functions

CoolProp's superancillary functions are used for the vapor-liquid equilibrium (VLE) of pure fluids (default: enabled). They can be switched off, for example to compare results.

```bash
# Default: superancillaries enabled 
./coolsolve model.eescode

# superancillaries disabled
./coolsolve --no-superancillary model.eescode

# Alternative: use environment variable
COOLPROP_ENABLE_SUPERANCILLARIES=false ./coolsolve model.eescode
```

## Running Tests

```bash
cd build

# Run all unit tests (parser, evaluator, Newton, tearing, config, etc.)
./coolsolve_tests

# Run comprehensive example file tests (solves every .eescode example,
# checks expected values, and runs solution verification on each)
./coolsolve_tests "[examples-comprehensive]"

# Library regression: every runnable CoolSolve Library model against its .sol baseline
# (the checkout embedded in the build, or COOLSOLVE_LIBRARY_DIR=<checkout>; targets selected with
# COOLSOLVE_LIBRARY_TEST_FILTER / COOLSOLVE_LIBRARY_TEST_EXCLUDE, e.g. CSL-0001,CSL-0009:coolsolve)
./coolsolve_tests "[library-regression]"

# Library tests: the model index/loader (unit tests) and, against the running GUI
# server, the Library menu, opening a model folder, per-tab sessions and /library/ pages
./coolsolve_tests "[library]"
python3 ../tests/test_library_api.py --auto

# Thermodynamic diagrams: the CoolPlot glue (unit tests and CoolPlot fixtures), the REST routes,
# and the Diagrams tab in headless Chromium (CHROME=<path> when Chromium is not on the PATH)
./coolsolve_tests "[diagram]"
python3 ../tests/test_diagram_api.py --auto
python3 ../tests/test_gui_diagrams.py --auto

# HTML dashboards & saved plots: C++ unit tests (inputs, checker, data builder, prompt, exporter),
# CLI standalone + Chromium animation/prototype checks, REST API + bundle round-trip, and hosted GUI
./coolsolve_tests "[dashboard]"
python3 ../tests/test_dashboard_standalone.py ./coolsolve
python3 ../tests/test_dashboard_api.py --auto
python3 ../tests/test_gui_dashboards.py --auto

# ZIP bundles: the reader on the archives of the usual zip tools (unit tests), and opening
# them through the GUI server, with the messages of the ZIP files that cannot be opened
./coolsolve_tests "[zip]"
python3 ../tests/test_bundle_api.py --auto

# GUI keyboard shortcuts (F2 = Solve; Ctrl+S, Ctrl+Shift+S, Ctrl+O = Save, Save As, Open) in headless Chromium, against the GUI server
# (needs Chromium/Chrome and the Python package websockets; skipped without them)
python3 ../tests/test_gui_shortcuts.py --auto

# Security guards of the GUI server (LaTeX compiler allow-list, cross-site requests,
# client networks in the statistics, listening on 127.0.0.1 only)
python3 ../tests/test_security_api.py --auto

# Run solver robustness tests (stress-tests every example with multiple
# solver configurations: Newton-only, LM-only, tearing, etc.)
# Requires a Release build — Debug timings are ~10x slower and must not be committed as reports.
./coolsolve_tests "[solver-robustness]"
```

Or using CTest:
```bash
cd build
ctest --output-on-failure
```

The `examples/` folder is used by the CLI and the regression tests only — the GUI offers the model library instead.

The comprehensive test runs all `.eescode` files in the `examples/` folder, validates solutions against known expected values (with 1% tolerance), and performs **solution verification** — independently re-evaluating every equation to confirm LHS ≈ RHS. A detailed report is written to `examples/test_examples.md`.

The library regression solves the main file of each *verified* or *modified* library model and every variant with a `.sol` baseline, with the CLI's pipeline, and requires each baseline variable within `1e-9 + 1e-6·max(|new|, |baseline|)` (the rule of the library's `tools/test_models.py`). It writes `library_regression.md` in the build folder (PASS, DEVIATION with the worst variable, FAIL with the solver message) and is hidden: `./coolsolve_tests` and `ctest` run only its self-tests. See [Contributing §2.4](docs/contributing.md#24-run-the-full-test-suite).

The robustness test runs every solvable example under multiple solver configurations and reports a summary table of successes, failures, and iteration counts per configuration. A detailed report is written to `examples/solver_robustness_report.md`.

## GUI (Web Interface)

The CoolSolve GUI is a React/TypeScript single-page app served by an embedded HTTP server inside the `coolsolve` binary. The GUI is **optional**; the CLI continues to work as described above.

### GUI Prerequisites

- **Node.js + npm**: Required only to build or develop the frontend (no Node.js is needed at runtime once the binary is built).

### Run the GUI in development mode (hot reload)

Use this when working on the GUI itself:

```bash
# Terminal 1: build and run the backend with the embedded HTTP server
mkdir -p build
cd build
cmake -DCOOLSOLVE_BUILD_GUI=ON ..
make -j$(nproc) coolsolve
./coolsolve --gui --no-browser

# Terminal 2: run the frontend dev server with hot reload
cd gui
npm install
npm run dev
# Then open http://localhost:5173 in your browser
```

In this mode, Vite serves the frontend on port `5173` and proxies API calls to the CoolSolve server (default port `8550`).

### Run the GUI from the compiled binary (no dev server)

To use the GUI as an integrated part of the `coolsolve` binary (no Node.js or Vite needed at runtime):

```bash
# 1) Build the frontend once
cd gui
npm install
npm run build        # produces gui/dist/

# 2) Build or rebuild the backend so it embeds gui/dist/ into the binary
cd ../build
cmake -DCOOLSOLVE_BUILD_GUI=ON ..
make -j$(nproc) coolsolve

# 3) Run the GUI
./coolsolve --gui     # opens the default browser, serving on http://localhost:8550
```

The server listens on `127.0.0.1`, so only this computer can reach it. To use it from
another computer, start it with `--host 0.0.0.0` (and `--allowed-host <name>` to reach it
by a name rather than an IP address); the GUI has no authentication, so do this only on a
trusted network or behind a reverse proxy (see the
[Deployment Guide](docs/deployment_ubuntu_apache.md)).

For more detailed information on the GUI architecture and advanced workflows (ZIP bundles, online deployment, thermodynamic diagrams, etc.), see `docs/gui.md`.

## Project Structure

```
CoolSolve/
├── CMakeLists.txt              # Build configuration (handles all dependencies)
├── README.md                   # This file
├── main.cpp                    # CLI entry point
├── .fetchcontent_cache/        # Cached dependencies (auto-generated, git-ignored)
├── include/coolsolve/
│   ├── ast.h                   # Abstract Syntax Tree definitions
│   ├── parser.h                # Parser interface
│   ├── ir.h                    # Intermediate Representation
│   ├── structural_analysis.h   # Analysis algorithms
│   ├── solver.h, solver_common.h # Solver classes, options and statuses; what the methods share (convergence tests, noise floor, linear step)
│   ├── solver_starts.h         # Starting points of Try Harder
│   ├── physical_bounds.h       # The values that no physical state has
│   ├── option_keys.h           # The keys of coolsolve.conf
│   ├── runner.h                # One solve from the source to the verified result, for the CLI, the GUI and the tests
│   ├── autodiff_node.h         # Forward-mode AD types and operations
│   ├── evaluator.h             # Block and system evaluators
│   ├── libr_ashrae.h           # LiBr-H2O solution properties (EES routines X_LIBR, H_LIBR, T_LIBR, P_LIBR)
│   ├── ideal_gas.h             # Ideal gases (N2, CO2, H2O, ...): ideal-gas part of the CoolProp equation of state or NASA-Glenn polynomials, exact derivatives
│   ├── nasa_glenn.h            # NASA-Glenn 9-coefficient polynomials of 22 ideal-gas species (no CoolProp dependency): cp, h, s, composition
│   ├── chem_equil.h            # CALL CHEM_EQUIL: equilibrium of the 14 combustion species (element potentials, NASA-Glenn data, exact derivatives)
│   ├── nh3h2o.h                # Ammonia-water: IAPWS G4-01 formulation, saturation, 15 flashes (fluid and CALL NH3H2O)
│   ├── psychprops.h            # The nine outputs of CALL psychprops (EES PSYCHPROPS), shared by parser and evaluator
│   ├── builtin_procedures.h    # Built-in procedures whose outputs stand at fixed positions (psychprops, NASA), shared by parser and evaluator
│   ├── taylor_jet.h            # Truncated Taylor arithmetic in 3 variables (exact derivatives of the Helmholtz energy)
│   ├── solution_checker.h      # Post-solve solution verification
│   ├── usage_log.h             # GUI solve-attempt log (append + aggregated stats)
│   ├── library_store.h         # Model library index: menu of verified models, model-folder loader
│   ├── include_resolver.h      # `$INCLUDE <name>`: a file of the model folder, else a library model
│   ├── zip_bundle.h            # The GUI's ZIP bundle: written by Save, read from any zip tool by Open
│   ├── version.h               # CoolSolve / CoolProp version info (`--version`)
│   ├── dashboard.h             # HTML dashboards: data builder, checker, standalone export, AI prompt
│   ├── model_inputs.h          # Inputs of a model (set to a constant) and the rewriting of their lines
│   └── solver.h                # Solver pipeline, all SolverOptions declarations
├── include/coolsolve/integral/
│   └── *.h                     # Equation-based dynamic solver (IntegralProblem, IntegralTable, Integrator, IntegralSolver)
├── include/coolsolve/diagram/
│   └── *.h                     # Thermodynamic diagrams: CoolPlot glue (fluid, domain, planning, engine)
├── src/
│   ├── parser.cpp              # CoolSolve language parser
│   ├── ir.cpp                  # IR building and LaTeX generation
│   ├── structural_analysis.cpp # Matching and SCC algorithms
│   ├── autodiff_node.cpp       # AD function implementations
│   ├── evaluator.cpp           # Evaluator implementations
│   ├── libr_ashrae.cpp         # ASHRAE LiBr-H2O correlations and their analytical derivatives
│   ├── ideal_gas.cpp           # Ideal gases from alpha0 of CoolProp or the NASA-Glenn data: state from any two inputs, implicit-function derivatives
│   ├── nasa_glenn.cpp          # The NASA-Glenn table (thermo.inp, McBride-Zehe-Gordon) and its evaluation
│   ├── chem_equil.cpp          # Gibbs minimum of the 14 species: concave dual at constant volume, implicit-function derivatives
│   ├── nh3h2o.cpp              # Ammonia-water Helmholtz formulation (IAPWS G4-01)
│   ├── nh3h2o_flash.cpp        # Ammonia-water saturation solver and the three-property flashes
│   ├── evaluator_nh3h2o.cpp    # NH3H2O in the evaluator: fluid functions, CALL NH3H2O, units, derivatives
│   ├── diagram/                # Thermodynamic diagrams: lines from CoolProp::Plot, compose record for coolplot-core
│   │   ├── fluid.cpp                      # Fluid string and fluid model of a chart (FluidRegistry name, backend)
│   │   ├── domain.cpp                     # T-p box, ranges, saturation anchors, marked points, scale, dome ends
│   │   ├── planning.cpp                   # Curve requests of a spec: values, rounding, item ids
│   │   ├── cycles.cpp                     # Cycles from the solved variables, paths between states (isobars through the dome, ...)
│   │   ├── ideal_gas.cpp                  # Ideal gases on CoolSolve's EES/JANAF basis: provider and lines
│   │   ├── humid_air.cpp                  # Psychrometric and Mollier charts of humid air (HAPropsSI)
│   │   ├── references.cpp                 # The badge: references of the equation of state, versions
│   │   ├── states.cpp                     # States of a model grouped by the property calls they share
│   │   └── engine.cpp                     # Caches, compose record, scene, state under the cursor, options
│   ├── integral/               # Equation-based dynamic solver (INTEGRAL / $IntegralTable)
│   │   ├── integrator_euler_explicit.cpp  # Forward Euler (fixed step)
│   │   ├── integrator_euler_implicit.cpp  # Backward Euler, A-stable (fixed step)
│   │   ├── integrator_rk4.cpp             # Classic RK4 (fixed step, default)
│   │   ├── integrator_rk45.cpp            # Dormand-Prince RK45 (adaptive)
│   │   ├── integrator_bdf.cpp             # Variable-order BDF (NDF) for stiff models (adaptive)
│   │   ├── implicit_newton.cpp            # Newton iteration and Jacobian of BDF and implicit Euler
│   │   ├── richardson.cpp                 # Richardson extrapolation wrapper
│   │   ├── integral_table.cpp             # Trajectory storage + interpolation + CSV
│   │   ├── integral_extraction.cpp        # IR → IntegralProblem classification
│   │   └── integral_solver.cpp            # Time-march loop, reuses algebraic Solver
│   ├── runner.cpp              # Parse, analyse, solve, verify; the debug folder
│   ├── option_keys.cpp         # The table of the keys of coolsolve.conf and the reading of the file
│   ├── solver.cpp              # Blocks, pipeline, tearing, partitioned solver
│   ├── solver_ladder.cpp       # Try Harder: the attempts on a block that Solve does not solve
│   ├── solver_starts.cpp       # Starting points spread over the thermodynamic states of a model
│   ├── solver_ptc.cpp          # Pseudo-transient continuation
│   ├── solver_newton1d.cpp     # Blocks of one unknown: Newton, probing, bisection
│   ├── solver_linear.cpp       # Sparse factorisation of large blocks, rank loss at a solution
│   ├── physical_bounds.cpp     # The values that no physical state has
│   ├── solver_bisection_nd.cpp # Multi-dimensional bisection solver
│   ├── solver_homotopy.cpp     # Homotopy continuation solver
│   ├── solver_lm.cpp           # Levenberg-Marquardt solver
│   ├── solver_kinsol.cpp       # KINSOL (SUNDIALS-style) solver: line search / Picard / Anderson
│   ├── solver_newton.cpp       # Newton + line search solver
│   ├── solver_trust_region.cpp # Trust-region dogleg solver
│   ├── usage_log.cpp           # GUI solve-attempt log: CSV append + cached statistics
│   ├── library_store.cpp       # Model library index and loader (independent of HTTP), embedded snapshot accessor
│   ├── include_resolver.cpp    # Resolution of `$INCLUDE` names (project folder, library) for the CLI and the GUI
│   ├── zip_bundle.cpp          # ZIP bundle writer and reader (miniz): Deflate, ZIP64, folders, code page 437 names, errors
│   ├── version.cpp             # CoolSolve and CoolProp (version, git revision) at run time
│   ├── dashboard.cpp           # HTML dashboards (data, checker, export, prompt, library snapshots)
│   ├── model_inputs.cpp        # Detection and rewriting of model inputs (dashboards, parametric studies)
│   └── solution_checker.cpp    # Post-solve equation-by-equation verification
├── tests/
│   ├── test_parser.cpp         # Parser/IR unit tests (Catch2)
│   ├── test_evaluator.cpp      # AD/Evaluator unit tests (Catch2)
│   ├── test_newton.cpp         # Newton solver unit tests
│   ├── test_solver_pipeline.cpp # Pipeline, LM, config tests
│   ├── test_solver_integration.cpp # Full-system solver integration tests
│   ├── test_new_solvers.cpp    # BisectionND, Homotopy, advantage tests
│   ├── test_solver_robustness.cpp  # Robustness tests (stiff/near-singular blocks)
│   ├── test_solver_verdicts.cpp # What "solved" means: the corpus of false successes, warnings
│   ├── test_solver_ladder.cpp  # Try Harder: attempts, order, threads, budget
│   ├── test_multistart.cpp     # New starting points
│   ├── test_policy_benchmark.cpp # Benchmark of Solve and Try Harder on the examples (slow, hidden)
│   ├── test_evaluation_overhead.cpp # Work of an evaluation and of an integral march
│   ├── test_tearing.cpp        # Structural tearing unit tests
│   ├── test_config.cpp         # coolsolve.conf: reading, one table of keys, effect of every key
│   ├── test_fluids.cpp         # CoolProp fluid property tests
│   ├── test_examples.cpp       # Integration tests with example files
│   ├── test_library_store.cpp  # Model library index/loader unit tests
│   ├── test_library_regression.cpp # Library regression: every runnable library model vs its .sol (slow, hidden) + self-tests
│   ├── test_includes.cpp       # `$INCLUDE`: resolution, imported routines, precedence, errors
│   ├── test_zip_bundle.cpp     # ZIP bundle: archives of the zip tools (fixtures/zip/), round trip, refused archives
│   ├── test_bundle_api.py      # Opening ZIP files through the REST API, error messages, uncaught exceptions (needs the GUI build)
│   ├── fixtures/zip/           # The same model zipped by Info-ZIP, 7-Zip, bsdtar, Python, macOS and Windows layouts (tools/zip_fixtures.py)
│   ├── test_diagram.cpp        # Diagrams: planning, domain, CoolPlot fixtures, invariants, cycles, paths, states, errors
│   ├── test_diagram_states_library.cpp # The grouping of states on every library model vs the name heuristic (hidden)
│   ├── test_diagram_outputs.cpp # Diagrams: badge, SVG/PDF files, report figures, `coolsolve --diagram`
│   ├── test_diagram_api.py     # Diagram routes, definitions, `diagrams.json` in the bundle (REST, needs the GUI build)
│   ├── fixtures/coolplot/      # Compose records and scenes written by CoolPlot (tools/coolplot_fixtures.py)
│   ├── test_library_api.py     # Library menu, open, per-tab sessions, /library/, `$INCLUDE` (REST, needs the GUI build)
│   ├── test_gui_shortcuts.py   # GUI keyboard shortcuts (F2, Save, Save As, Open) in headless Chromium (needs the GUI build)
│   ├── test_gui_diagrams.py    # Diagrams tab in headless Chromium: chart, cycle states, arrays overlays, zoom, report figure (needs the GUI build)
│   ├── test_charconv_compat.cpp # The to_chars/from_chars substitute of coolplot-core on macOS vs the standard functions
│   ├── test_ees_tools.py       # EES import tools (ees_extract.py, compare_solution.py) on synthetic files (plain Python, no build)
│   ├── test_security_api.py    # GUI server guards: LaTeX compiler, cross-site requests, stats (REST)
│   ├── test_dashboard.cpp      # Dashboards: inputs, checker, data builder, prompt, export
│   ├── test_dashboard_standalone.py # Command line and exported pages (browser checks in headless Chromium)
│   ├── test_dashboard_api.py   # Dashboard routes and bundle round-trip (REST, needs the GUI build)
│   ├── test_gui_dashboards.py  # Dashboards in the GUI, headless Chromium (needs the GUI build)
│   ├── fixtures/dashboards/    # Two hand-written dashboards with their results
│   └── test_kinsol.cpp         # KINSOL solver unit tests (3 modes + config)
├── cmake/                      # embed_assets / embed_library / embed_bibtex / embed_dashboard_doc: GUI, docs, model library, CoolProp's bibliography and the dashboard contract embedded in the binary;
│                               # coolplot_charconv_compat.h: to_chars/from_chars of coolplot-core on macOS
├── tools/                      # EES import helpers: ees_extract.py, compare_solution.py (see docs/ees_import.md);
│                               # update_coolsolve.sh: server update, run as root (see docs/deployment_ubuntu_apache.md)
│                               # package_deb.sh, package_macos.sh, smoke_test.sh: Linux .deb, macOS .dmg, their check (see docs/desktop_app_options.md)
│                               # release_notes.sh: notes of a GitHub release from docs/versions.md
│                               # coolplot_fixtures.py: CoolPlot fixtures of the [diagram] tests
│                               # zip_fixtures.py: ZIP fixtures of the [zip] tests
└── examples/                   # Example .eescode files for the CLI and the regression tests
    └── dashboards/             # Four models with their dashboards
```

## How It Works

CoolSolve follows a standard equation-solving pipeline:

1. **Parsing** — Source code (`.eescode`) is parsed into an AST and then transformed into an Intermediate Representation (IR) that builds the variable-equation incidence matrix.

2. **Structural Analysis** — The Hopcroft–Karp algorithm matches equations to output variables, Tarjan's algorithm finds strongly connected components (SCCs), and blocks are topologically sorted.

3. **Automatic Differentiation** — Forward-mode AD computes exact derivatives alongside values, building the Jacobian matrix analytically.

4. **Evaluation** — The evaluator computes residuals F(x) and Jacobian J for each block.

5. **Solving** — Each block is evaluated directly when it is explicit, and solved by Newton's method otherwise. With *Try Harder*, a block that fails is reformulated, then tried with other methods and from other starting points. Every equation is verified at the solution. For detailed algorithm descriptions, see the [Solver Roadmap](docs/solver_roadmap.md).

6. **Dynamic Solving** — When the model contains `INTEGRAL(...)` calls, CoolSolve time-marches the state variables and re-solves the algebraic subsystem at each step. See [Dynamic Solving](docs/integral_table.md).

For implementation details, see the [Language Reference](docs/language_reference.md) and [Contributing Guide](docs/contributing.md).

## Example

```ees
T_in = 25            // Temperature in Celsius
P = 101325           // Pressure in Pa
h = enthalpy('Water', T=T_in, P=P)
s = entropy('Water', T=T_in, P=P)
```

CoolSolve parses these 4 equations, identifies the variable-equation structure, and evaluates the thermodynamic properties using CoolProp. Temperatures are written in **°C** in the model — CoolSolve's unit system is fixed (it cannot be changed through `coolsolve.conf`) and the conversion `°C → K` required by CoolProp's SI interface is performed automatically behind the scenes.

For the full language syntax, built-in functions, and CoolProp integration details, see the [Language Reference](docs/language_reference.md).

## Future Work

The [CoolSolve Library](https://github.com/IntSusEnergySystems/CoolSolve_Library) is embedded, browsable and importable (`$INCLUDE <name>`); next steps are a command-line access (`coolsolve --library`), an *Export for EES* that writes the included routines into one file, editor completion of library functions — see [Model Library Support](docs/model_library_support.md). What remains for the Diagrams tab (upstream issues, several diagrams per model, diagrams in library model folders) is in [CoolPlot Integration](docs/coolplot_integration.md) §9. 

Planned improvements for the algebraic solver include starting points for compositions and humid air, and pseudo-arclength continuation. See [docs/solver_roadmap.md](docs/solver_roadmap.md). What remains for the dynamic solver is in [Dynamic Solving](docs/integral_table.md).

Planned property models for the absorption machines: a more recent LiBr-H2O correlation (the EES `LiBrH2O` library, Pátek & Klomfar 2006; register item `CS-GAP-LIBR-PK`) next to the ASHRAE routines, and the transport properties of ammonia-water (conductivity, viscosity, surface tension; `CS-GAP-NH3H2O` remainder) — see [Model Library Support](docs/model_library_support.md).

## Acknowledgements & License

CoolSolve is released under the [MIT License](LICENSE).

**Main contributor**: [Sylvain Quoilin](https://www.uliege.be/cms/c_9054334/en/directory?uid=U203754) — [ISES Research Group](https://www.ises.uliege.be/), Université de Liège.

This work is part of the broader development of [CoolProp](https://github.com/CoolProp/CoolProp), an open-source thermophysical property library.



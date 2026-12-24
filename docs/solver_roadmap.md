# CoolSolve — Solver Architecture & Roadmap

*Last updated: December 2026 (CoolSolve 0.5, `9dc4e70`).*

This document describes the algebraic solver: its architecture, the
algorithm portfolio, what its tests measure today, and the plan to improve
it. Dynamic models (`INTEGRAL`) are documented in
[Dynamic Solving](integral_table.md); the items of the plan that concern
them are listed in §12.

The plan (§5–§14) comes from a review of the solver made in December 2026.
The [solver review](solver_review.md) keeps its reproductions and
measurements in full; this page carries what the plan needs and can be read
on its own.

---

## 1. Architecture

### 1.1 How a block is solved

The equations are decomposed into blocks (Hopcroft–Karp matching, Tarjan
SCC), solved in topological order. Each block goes through, in this order:

1. **Explicit evaluation** — a block `x = expr(known)` is evaluated directly
   (`tryExplicitSolve`); most blocks of a model end here.
2. **Newton1D** — the other size-1 blocks (Newton + probing + bisection).
3. **Pre-passes** — symbolic block reduction (`enableSymbolicReduction`,
   blocks of size ≥ 2), then tearing (`enableTearing`, blocks of size ≥
   `tearingMinBlockSize`). When a pre-pass solves the block, the pipeline
   does not run.
4. **The solver pipeline** (`solverPipeline`) — sequential (each strategy
   in turn; the chain restarts from the best point, up to 10 rounds, while
   the residual keeps dropping by 5 %) or parallel (first to converge wins).
5. **Multi-start** (`multiStartMode`) — when the block still fails, steps
   3–4 are replayed from alternative starting points (step 4 only, when
   the candidates run in parallel: §8, B9).

A solved model is then verified: `checkSolution` re-evaluates every original
equation (`src/solution_checker.cpp`).

### 1.2 Two user-facing policies: Solve and Try Harder

| | **Solve** (default) | **Try Harder** (Deep Search) |
|---|---|---|
| Pipeline | `Newton` | `deepSearchPipeline`: Newton → TrustRegion → LM → BisectionND → Homotopy → Partitioned → Kinsol |
| Pre-passes, equation scaling | off (opt-in) | forced on |
| Multi-start | off (`multiStartMode = deepsearch`) | on: 4 restarts on 4 threads |
| Blocks concerned | every block | every block, from the start of the model |
| Reachable from | CLI, GUI, parametric studies | GUI only: the *Solve* button becomes *Try Harder* after a failure (`{"deepSearch": true}` to `/api/v1/solve`) |

Deep Search is `Solver::effectiveOptions()`; `deepSearch` is never read from
`coolsolve.conf`. §9 redesigns it.

### 1.3 File structure

| File                       | Content                                                               |
|----------------------------|-----------------------------------------------------------------------|
| `solver.h`                 | All solver class declarations, `SolverOptions`, enums, `Newton1DSolver` |
| `solver_common.h`          | Shared utilities: `computeScalingFactors()`, weighted residuals and convergence tests, `NonMonotoneHistory`, `isFatalEvaluationError()` |
| `solver.cpp`               | Orchestrator, tearing, partitioned, pipeline, multi-start, Deep Search, symbolic-reduction integration, `coolsolve.conf` parsing |
| `solver_newton.cpp`        | Newton + non-monotone Armijo backtracking line search + Broyden quasi-Newton |
| `solver_newton1d.cpp`      | Specialized 1D root-finding: 4-phase Newton + probing + bisection hybrid, Newton steps that increase \|F\| are rejected |
| `solver_trust_region.cpp`  | Trust Region Dogleg + optional hybrd-style Broyden/QR reuse |
| `solver_lm.cpp`            | Levenberg-Marquardt |
| `solver_bisection_nd.cpp`  | N-dimensional bisection (sign-pattern simplex) |
| `solver_homotopy.cpp`      | Homotopy continuation (predictor-corrector) |
| `solver_kinsol.cpp`        | KINSOL (SUNDIALS-style): inexact Newton + Dennis-Schnabel line search, Picard, Anderson FP |
| `solver_symbolic.cpp`      | Symbolic block reduction (inversion + extraction + substitution) |
| `solver_hybrd_qr.h`/`.cpp` | Incremental QR factorization (`computeInitialQR()`, `rank1QRUpdate()`) |
| `solution_checker.cpp`     | Post-solve verification of every original equation |
| `symbolic_reduction.h`     | Symbolic reduction data structures and API |
| `structural_analysis.h`    | Graph decomposition API (Tarjan SCC + re-decomposition) |
| `structural_analysis.cpp`  | Tarjan SCC, Dulmage-Mendelsohn, block re-decomposition |

### 1.4 CoolProp integration

| Concern | Implementation |
|---------|----------------|
| Backend | Low-level `AbstractState` API (2–5× faster than `PropsSI`); `PropsSI` only as a fallback |
| Caching | `thread_local AbstractStateCache` keyed by `(backend, fluid)`. Each parallel-solver thread gets its own cache automatically. The key `coolpropCacheEnabled` is parsed but not consulted (§6, M6). |
| Derivatives | `first_partial_deriv()` provides exact analytical derivatives in single phase. A forward-FD consistency check (5 % tolerance, 2 extra `update()` calls) catches bad analytical derivatives near phase boundaries for pseudo-pure fluids and falls back to finite differences. **Inside the saturation dome of a pure fluid** (HEOS) `first_partial_deriv()` is the derivative of the homogeneous phase, which the check rejected: the derivatives are those of the lever rule in (T, Q) instead, exact, from `first_saturation_deriv()` at the saturated liquid and vapour (two `QT` updates of a second state, superancillary-fast) — every pair of T, P, Q, h, s, u, ρ (`twoPhaseDerivatives`, `src/evaluator.cpp`; pseudo-pure fluids, mixtures and the tabular backends keep the check). Toggle via `coolpropEnableAnalyticalDerivatives` (default `true`). |
| Superancillaries | Enabled by default (`coolpropEnableSuperancillaries`); disable with `--no-superancillary`. |

**Supported CoolProp input pairs** (used by symbolic CoolProp call
inversion):

| Input pair            | Inputs                | Use case                              |
|-----------------------|-----------------------|---------------------------------------|
| `PT_INPUTS`           | Pressure, Temperature | Standard forward evaluation           |
| `HmassP_INPUTS`       | Enthalpy, Pressure    | When `h` is known, solve for `T`      |
| `PSmass_INPUTS`       | Pressure, Entropy     | Isentropic processes                  |
| `HmassSmass_INPUTS`   | Enthalpy, Entropy     | When both `h` and `s` are known       |
| `DmassP_INPUTS`       | Density, Pressure     | When `ρ` is known                     |
| `QT_INPUTS`           | Quality, Temperature  | Saturation properties                 |

---

## 2. Solver algorithms

All algorithms below are implemented and tested. *Solve* and *Try Harder*
are the two policies of §1.2; "opt-in" means the user must add the
strategy to `solverPipeline` or switch the option on.

| Algorithm | Used by | Notes |
|-----------|---------|-------|
| **Newton + non-monotone line search** | Solve, Try Harder | Grippo-Lampariello-Lucidi (1986) non-monotone Armijo (`lsNonMonotoneMemory`, default 10, bounded by `R × φ_current`); Broyden quasi-Newton rank-1 updates (`broydenRecomputeInterval`, default 0 = always full J) |
| **Newton1D** | Automatic for size-1 blocks | 4-phase Newton + probing + bisection hybrid. A Newton step that increases \|F\| (e.g. the jump over the pole of `phi = V/(U*A)`) is rejected and retried with half the step; a step that changes the sign of F is kept as a bracket. A bracket that shrinks below `stepTolerance` without a residual below `lsRelaxedTolerance` encloses a jump of F (a pole, the penalty value of a failed CoolProp call), not a root: it is given up and the next bracket tried (Phase 2's, best first) |
| **Trust Region Dogleg** | Try Harder; opt-in | Adaptive initial radius (Cauchy-step-based), graduated ρ-threshold radius adaptation, gradient-direction recovery after >15 consecutive rejections. Optional hybrd-style Broyden/QR reuse via `trBroydenRecomputeInterval` (default 0 = disabled) — see §4.6 |
| **Levenberg-Marquardt** | Try Harder; opt-in | Nielsen's λ adaptation; cumulative Marquardt diagonal scaling; geodesic acceleration (Transtrum & Sethna 2012) — one extra residual eval/iter, often halves iteration count on curved problems |
| **BisectionND** | Try Harder (skipped when block > `bisectionNDMaxBlockSize`); opt-in | Sign-pattern simplex, derivative-free — robust when Jacobian is singular or zero |
| **Homotopy continuation** | Try Harder; opt-in | Fixed-point homotopy `H = t·F(x) + (1−t)·(x − x0)`, predictor-corrector with adaptive step, Newton + LM corrector fallback, final polish |
| **Partitioned** | Try Harder (last resort); opt-in | Per-variable diagonal updates; returns `MaxIterations` for small blocks |
| **KINSOL** | Try Harder (line search mode); opt-in | In-tree port of the three SUNDIALS KINSOL globalisation modes: inexact Newton + Dennis-Schnabel line search (`linesearch`, default), Picard fixed-point (`picard`), Anderson-accelerated fixed-point (`fp`) |
| **Tearing** | Opt-in (`enableTearing`); forced in Try Harder | Greedy FVS + acyclic sequential solve + Newton on tear residuals (Schur complement; the acyclic variables follow the tear step to first order). Each outer step (sweep + tear step) is damped by a bounded backtracking line search (non-monotone Armijo shared with Newton, at most four halvings, then the shortest step is kept): a full step no longer throws the iterate onto another root, e.g. a negative leakage velocity in `air_screw_compressor` |
| **Symbolic block reduction** | Opt-in (`enableSymbolicReduction`); forced in Try Harder | CoolProp call inversion + explicit extraction + equation substitution; automatic re-decomposition into sub-blocks. See [Symbolic Block Reduction](symbolic_redecomposition.md). |
| **Equation scaling** | Opt-in (`enableEquationScaling`); forced in Try Harder | Row/column equilibration of the Newton step. See §4.8 |
| **Multi-start fallback** | Try Harder (`multiStartMode = deepsearch`, default); `always` or `never` | Per-block retry from CoolProp-consistent pressure regimes (thermo blocks) or scale factors (algebraic blocks); parallel candidates (`multiStartNumCores`, default 4) |
| **Explicit solve** | Automatic | `tryExplicitSolve()` detects `x = expr(known)` pattern, evaluates RHS directly |
| **Cancel token propagation** | Most solvers | Checked inside the iteration loops of Newton, TR, LM, BisectionND, KINSOL, Partitioned and Homotopy's outer loop. Gaps: Newton1D, Homotopy's corrector, tearing, parallel multi-start (§8, B1) |

### 2.1 Performance & profiling infrastructure

| Feature | Notes |
|---------|-------|
| `PipelineTiming` | Per-solve timing breakdown, displayed in GUI |
| CoolProp call profiling | Per-call timing for `PropsSI`, `AbstractState`, `HAPropsSI`; warmup tracked separately. The counters are one global object shared by parallel threads (§6, M5) |
| Variable scaling | Shared `computeScalingFactors()` in `solver_common.h`, used by Newton/TR/LM/BisectionND |
| Equation scaling | `enableEquationScaling` (default off, on in Try Harder). See §4.8 |
| `--no-superancillary` flag | Disables the CoolProp superancillary functions |

---

## 3. Robustness results

From `examples/solver_robustness_report.md` (23 November 2026, 50 example
files; tolerance 1e-6, 30 s timeout per block):

| Configuration | With initials | Without initials |
|---------------|--------------:|-----------------:|
| Newton only (close to *Solve*) | 43/46 (93.5 %) | 31/45 (68.9 %) |
| Six-strategy chain (the report's "Default pipeline") | 44/46 (95.7 %) | 36/45 (80.0 %) |
| Chain + tearing + symbolic reduction | 44/46 | 36/45 |
| Chain + equation scaling | 44/46 | 33/45 |
| Chain + "multi-start parallel" | 44/46 | 36/45 |
| Homotopy only | 42/46 | 31/45 |

### 3.1 What these numbers do and do not say

The report measures strategies, not the policies the user runs, and counts
a solver's claim of success, not a verified answer:

- Its "Default pipeline" is neither *Solve* (Newton at `1e-9`, no timeout)
  nor *Try Harder* (which adds KINSOL, the pre-passes, equation scaling and
  multi-start). Its multi-start rows change only `multiStartNumCores`, which
  leaves the mode at `deepsearch`: multi-start never engages in them.
- Success is the solver's verdict: no `checkSolution`, no reference value.
  A wrong root counts as solved (unseeded `humidair2`, `exchangers2`).
- Without initials it calls the solver directly, skipping lookup tables,
  the configured evaluator and `INTEGRAL` dispatch (`lookup_demo` fails all
  16 unseeded configurations for that reason alone).
- Times are averaged over successes only, one traced run per cell: a slow
  failure that disappears from the average is not a speedup.

A paired measurement made for the review (runner path, `1e-9`, median of
five untraced runs, verdict = solver success **and** `checkSolution` **and**
the reference value) gives the baseline the plan starts from:

- **With initials**: Solve, tearing, symbolic reduction and both pass the
  same 47/50; summed solve times 139 ms (Solve), 142 ms (symbolic),
  262 ms (tearing), 266 ms (both). The pre-passes cost without winning
  anything here (`air_screw_compressor` 6.1 → 63.4 ms).
- **Without initials**: Solve 34/50, tearing 35/50. Failures dominate the
  cost: 960 ms summed over all solves against 172 ms on the passes.
- **Hard set without initials** (13 models, §3.2): Solve 0, multi-start
  (`always`, 4 workers) 3, Deep Search 3, the spread-start prototype of
  §9.3 8 verified answers.

§6 replaces the strategy matrix by a benchmark of the policies.

### 3.2 Hardest models

The largest and most coupled models in the suite (used for stress
testing new solver work):

`zorlu_heat_pump` (63 vars), `condenser_3zones` (62 vars),
`heat_pump_MSTh_SB_R10` (39 vars), `orc_r245fa` (38 vars),
`orc_co2` (28 vars), `cooling_tower` (22 vars),
`air_screw_compressor` (13-var near-singular compressor-leak block).

The **hard set without initials** used by §9: `cooling_tower`,
`cooling_tower2`, `orc_co2`, `humidair2`, `chemical_equilibrium_octane`,
`scroll_compressor`, `piston_compressor`, `refrigeration_compressor`,
`cooling_coil`, `orc_extraction`, `heat_pump_MSTh_SB_R10`,
`internal_combustion_engine_cpbar`, `exchangers2`.

To explore: since the CoolProp pin `75af7816` (p,T flash rework, CoolProp #3360, bisected to
`3f06ccf7`), `air_screw_compressor` no longer converges from the default guesses at the default
`tolerance = 1e-9` (SingularJacobian in block 13, tearing at its iteration limit); it converges from
1e-8, and at 1e-9 from its `.initials` (shipped since). Mechanism not analysed (flash precision vs the
residual floor of the leakage block?).

---

## 4. Implementation notes

The sections below describe non-obvious implementation choices that are
still relevant as background reading when modifying these solvers.

### 4.1 Symbolic block reduction + re-decomposition

Controlled by `enableSymbolicReduction` (default `false`). Three
techniques applied iteratively until a fixed point:

1. **CoolProp call inversion**: if the model has
   `h = enthalpy(water, T=T, P=P)` and `h` is the matched output but
   one named-arg input is an unknown block variable while the other is
   external, reformulate as `T = temperature(water, H=h, P=P)`.
2. **Explicit extraction**: equations where all RHS variables are
   external or already-reduced are directly evaluated, removing their
   output variable from the block.
3. **Equation substitution**: variables that appear in zero other
   block equations after extraction are removed along with their
   defining equation.

After reduction, **post-reduction re-decomposition** (Tarjan SCC on the
reduced dependency graph) splits the remaining monolithic block into
independent sub-blocks solved sequentially. Example reduction ratios on
real models:

| Model | Original | Reduced | Sub-blocks |
|-------|---------:|--------:|------------|
| `condenser_3zones` | 62 | 56 | 13 (largest 30) |
| `heat_pump_MSTh_SB_R10` | 39 | 34 | 19 (largest 8) |
| `orc_co2` | 28 | 25 | 13 (largest 8) |
| `air_screw_compressor` | 13 | 6 | 6 (fully decomposed) |

Full algorithm details in [Symbolic Block Reduction](symbolic_redecomposition.md).

### 4.2 Non-monotone line search

Implemented in all three gradient-based solvers (Newton, TrustRegion,
LM). Controlled by `lsNonMonotoneMemory` (default `10`; set to `1` for
classic monotone behaviour).

The monotone Armijo condition is replaced with the Grippo-Lampariello-
Lucidi (1986) non-monotone variant: instead of requiring
`φ(x_{k+1}) < φ(x_k)`, the solver compares against
`max(φ(x_{k-M+1}), ..., φ(x_k))` where `M` is the memory parameter.
This allows the solver to temporarily accept larger merit values to
escape narrow curved valleys and saddle points, with the same global
convergence guarantees.

**Bounded non-monotone reference**: the raw `max(history)` can be
arbitrarily larger than the current merit when a single early bad
iterate inflates the window. To prevent this, all solvers use
`boundedRef(phi, R = 10)` which caps the reference at
`min(max(history), R × currentPhi)`.

When `M = 1`, all three solvers degenerate to exact monotone behaviour.

### 4.3 Trust Region (current state)

- **Adaptive initial radius** (`trAdaptiveRadius`, default `true`):
  `delta = min(trInitialRadius, max(cauchyNorm, 1.0))`.
- **Smoother rho-based radius adaptation**: graduated ρ thresholds
  (grow at ρ > 0.75, hold at ρ > 0.5, shrink proportionally otherwise
  using `max(0.1, 1 − ρ) × delta`).
- **Gradient-based recovery**: after >15 consecutive rejections, the
  solver resets to a gradient-direction step with a small radius.
- **Optional hybrd-style Broyden/QR reuse** via
  `trBroydenRecomputeInterval` (default 0 = disabled) — see §4.6.

### 4.4 Levenberg-Marquardt (current state)

- **Nielsen's λ adaptation** (`lmNielsenUpdate`, default `true`):
  `λ = λ × max(1/3, 1 − (2ρ − 1)³)` on acceptance and exponential
  increase (`λ × ν` with ν doubling) on consecutive rejections.
- **Cumulative Marquardt diagonal scaling**:
  `D_k = max(D_{k-1}, diag(J^T J))`.
- **Geodesic acceleration** (`lmGeodesicAcceleration`, default `true`):
  adds a second-order correction to the LM step by evaluating the
  directional second derivative of `F` along the velocity step. Costs
  one extra residual evaluation per iteration but can halve iteration
  count on curved problems. Includes acceleration/velocity ratio guard.

### 4.5 Broyden quasi-Newton (Newton solver)

Implemented as a hybrid Newton-Broyden mode in `src/solver_newton.cpp`.

Broyden's method avoids recomputing the full Jacobian at every iteration
by maintaining rank-1 updates:

```
B_{k+1} = B_k + (ΔF - B_k Δx) Δx^T / (Δx^T Δx)     [Broyden Type I]
```

- **`broydenRecomputeInterval`** option (default `0` = always full
  Jacobian; `K > 0` = recompute every `K` iterations).
- Computes true Jacobian on iteration 0, then uses Broyden Type-I
  rank-1 updates for intermediate iterations.
- **Automatic fallback**: forces full Jacobian recomputation when
  (a) Broyden step fails line search, (b) residual stalls for
  ≥ 3 iterations, or (c) scheduled recompute interval reached.
- Primarily an **efficiency** improvement (fewer CoolProp calls on
  large blocks). For a 30-var block, full Newton costs ~31 CoolProp
  calls/iteration (30 for Jacobian + 1 for residual). With Broyden
  (`K = 5`), on average only ~7 calls/iteration.

### 4.6 Incremental QR factorization & hybrd-style TrustRegion

The `solver_hybrd_qr.h`/`.cpp` module implements incremental QR
factorization via rank-1 updates (Golub & Van Loan §12.5; the same
numerically-stable building block as MINPACK's `r1updt`/`r1mpyq`).

When `trBroydenRecomputeInterval > 0`, the TrustRegion solver uses the
QR factorization as the Broyden state representation rather than a dense
matrix. Powell's restart criterion (force a full-Jacobian recompute
after `trBroydenRestartRejects` consecutive trust-region rejections,
default 2) is implemented.

**Empirical findings.** Validated non-regressively against the full unit
suite and on a curated subset of the hardest models. The feature causes
zero regressions and the underlying QR module is independently valuable,
but on real CoolProp models (n ≤ 63) the wall-clock benefit is
**neutral** — the saved CoolProp calls do not currently dominate
per-iteration cost, because each Broyden iteration still pays the full
`O(n³)` cost of reconstructing `J = Q·R` and re-running
`ColPivHouseholderQR`. Realizing the speedup would require a genuinely
"hybrd-native" solve against the maintained `R` directly (§10, P3).

### 4.7 Block evaluation

A block reads the variables it does not own from the state of
`SystemEvaluator` by reference. Each reference, operator and standard
function is resolved once per block, not looked up by name at every
evaluation. An explicit assignment carries no gradient, and
`Solver::solveBlocks` evaluates it without trace or diagnostics.
`warmupCoolProp()` runs only when the model calls a property function.

On `greenhouse_steady_state` (147 equations, no property call) the
process takes about 0.02 s and the solve about 1.6 ms. A model whose
time is in the property calls is unchanged. A flat list of operations
on doubles, in place of the walk of the AST, is at most about 2.7×
where that walk dominates (see §14, not recommended).

The same evaluation is what a time step of a dynamic model calls. The
march, the integrators and what remains to do there are in
[Dynamic Solving](integral_table.md).

### 4.8 Equation scaling

`enableEquationScaling` (default off) is the row counterpart of
`enableScaling`. When it is on, the Newton step of Newton, TrustRegion
(before the dogleg), KINSOL line search and Homotopy's Newton corrector
is `solveEquilibrated()` (`solver_common.h`): rows of `J` scaled so the
largest entry lies in [0.5, 1), then the columns, by powers of two
(LAPACK `xGEEQU`), then the same `ColPivHouseholderQR`. KINSOL's
singularity test uses the rank of that matrix, so a Jacobian that is
rank-deficient only through scale is treated as full rank. Line search,
merit, convergence tests, variable scaling and Broyden updates are
unchanged. LM, BisectionND, Partitioned, Newton1D and the tearing outer
step are not. Off, the step is the plain QR of `J` (one extra branch;
the step itself is the same).

On, each step copies `J` and spends an `O(n²)` scaling beside the
`O(n³)` QR. Left off by default: with it on everywhere the examples keep
their verdicts, but `CSL-0026` (a singular consistent block) moves to
another solution of its family, and `CSL-0326` (3599 unknowns) takes
about twice as long. On the robustness suite the default pipeline with
the option on stays 44/46 with initials and loses two models without
them (`cooling_coil`, `heat_pump_MSTh_SB_R10`: 36/45 → 34/45). It is
the remedy for a block whose equations have terms of very different
sizes (`CS-BUG-BLOCK-SCALE-SPREAD`, the adiabatic flame), not a general
improvement. Try Harder forces it on, together with tearing and symbolic
reduction, because it runs only after a failed solve. §9 engages it
only on the blocks whose row scales call for it.

---

## 5. Improvement plan

### 5.1 Decision

Keep Newton as the first attempt of every block: it solves 47 of the 50
seeded examples, in milliseconds. Then, in this order:

1. **Make "solved" trustworthy**, and the same in the CLI, the GUI, the
   parametric studies and the tests. A false success stops every fallback
   before it can run: no new algorithm fixes it.
2. **Measure the policies the user runs** (Solve, Try Harder) by the time
   to a verified answer, failed attempts included.
3. **Make failures cheap and bounded**: one deadline, real cancellation, no
   repeated work.
4. **Redesign Try Harder** as a diagnosis-driven escalation of the failing
   block only. A recovery method joins it when the benchmark shows verified
   wins nothing else gives, at an equal budget.
5. **Speed up large blocks** and the most expensive property models.
6. **Show fewer options**: strategies become rungs of Try Harder rather
   than knobs. CoolSolve has 74 `coolsolve.conf` keys today, 56 of them for
   the algebraic solver, about 40 of which tune one strategy.

### 5.2 Phases

| Phase | Content | Needs | Done when |
|-------|---------|-------|-----------|
| 0 | Measurement that can be trusted (§6) | — | the benchmark reproduces the numbers of §3.1; the false-success corpus runs in `./coolsolve_tests` |
| 1 | One verdict (§7) | 0 | the corpus passes; the 47 seeded verified examples stay verified; no unexplained library deviation |
| 2 | Bounded failures, no repeated work (§8) | 1 | every strategy honours one deadline and the Stop button; work counts drop with identical verdicts |
| 3 | A smarter Try Harder (§9) | 1, 2 | §9.6 |
| 4 | Large blocks, expensive properties (§10) | 0 | `CSL-0326` time and memory down, same verdicts |
| 5 | Fewer options (§11) | 3 | the GUI shows about ten solver keys; each key left has a test of its effect |

Phase 4 is independent of Phases 1–3 and can run beside them; so can the
small items of Phase 2 that do not use the candidate record of V1 (B2,
B3, B4, B7, B8). The items of
the dynamic solver (§12) follow the rules of Phase 1. Items are numbered
by phase: M (measurement), V (verdict), B (bounded work), T (Try Harder),
P (performance), O (options), D (dynamic). Effort: S ≤ 2 days, M ≤ 1 week,
L > 1 week, each plus its validation (§13).

---

## 6. Phase 0: measurement that can be trusted

**Verdict of a run** (used by every test, benchmark and surface): the
solver reports success; every value is finite; `checkSolution` meets every
original equation, with the model's tables and configuration; in tests,
the reference values match. Production has no reference values: the
physical checks of V6 stand in for them. Every other outcome is a failure,
classified as parse/structure, numerical failure, timeout or cancel, wrong
root (equations met, reference or physics not) or non-finite.

| # | Item | Effort |
|---|------|--------|
| M0 | **Matched baselines.** The library regression compares 356 targets: 255 match, 101 deviate, none fails to solve or verify. Its baselines come from CoolProp `75af7816`, the build from the pin `4e195377`. Re-baseline the targets whose differences the pin explains (contributing §3.13), keep the old baselines, and inspect the large changes first (`CSL-0326`: `q_nb[15]` near 0 → 44.21). Every later solver change starts from zero unexplained deviations. | M |
| M1 | **False-success corpus** `[false-success]`: the reproductions of §7 and §12 as fast Catch2 tests that require *no* success, no `.sol` and no warm start of a sweep. Each starts as a known failure (`[!shouldfail]`) and flips when its fix lands. | S |
| M2 | **Policy benchmark**, replacing the "Default" rows of `[solver-robustness]` (the strategy rows stay as diagnostics). Through `CoolSolveRunner`, the CLI's path, on scratch copies; the unseeded column suppresses only the `.initials` sidecar (files without one are labelled controls). A frozen manifest (the duplicated 99-byte header filter currently skips `expander_module` and `orc_solar_complex`). Rows: *Solve* and *Try Harder* with the shipped configuration. Each cell: verdict class, time to verdict including failed attempts, work counters (block evaluations, Jacobians, property calls), timeouts. Release, untraced, warm-up excluded, order rotated, median of repeated runs and tail over models. Records revision, CoolProp pin, library snapshot, worker count and effective options. Writes Markdown for reading and CSV for a cell-by-cell A/B diff. | M |
| M3 | **Held-out set**: the library models run with *Solve* and *Try Harder* without their initial guesses (the `[library-regression]` machinery, hidden tag). Recovery methods are tuned on the 50 examples; this set guards against tuning them to those models. | S |
| M4 | **Gate the comprehensive test**: `[examples-comprehensive]` prints mismatches and equation violations but asserts on neither. Make both failures, with the known negatives listed (`orc_complex`: unsupported `module`; `turbocompressor_interpolate`: missing table; `cooling_tower2`). | S |
| M5 | **Fix the measurement code.** `g_profilingStats` (`src/evaluator.cpp`) is a global incremented by parallel block evaluations: a data race by inspection; make it worker-local, merged after the join, and run `[parallel]` and `[multistart]` under ThreadSanitizer. Count warm-up once, as a subset of the total (`rankine1`: 554.9 ms warm-up reported in a 1,121.4 ms total for a 566.6 ms run); snapshot counters before the debug re-evaluations; time failures too. An attempt owns its result: `solveBlockSequential` reads the cumulative trace size as the attempt's iterations, and multi-start restores the guess before saving its best point. Replace the symbolic `[performance]` test, which times the same disabled option twice, by a structural assertion and a reducible block with a checked root. | M |
| M6 | **Test option effects, not just parsing.** Each key gets a test that its value changes behaviour. Found so far: `coolpropCacheEnabled = false` still gives 9 cache hits for 1 miss (`getOrCreate` never consults it); `tearingInnerIterations` is read into an unused variable; the GUI shows `enableTearing` with "default: true" while the default is false (`ConfigEditor.tsx`; fix the label now). | S |

---

## 7. Phase 1: one verdict

Each line of a model is a separate statement. To reproduce a CLI case,
save the model as `case.eescode` in a fresh directory and run
`./build/coolsolve /path/to/case.eescode`; check the exit status **and**
the `.sol`: `Solver: SUCCESS` is printed before verification.

| Case | Model | Today | Required |
|------|-------|-------|----------|
| A | `1 + 0.001*(x-1)^2 = 0.9995` (no real root) | exit 0 at `x = 1`: a stall at residual 5e-4 accepted by the relaxed test | failure; the same with both sides ×1000 (today `SingularJacobian`) |
| B1 | `y = x` ⏎ `1e-12*(y+x^2-1) = 0` | accepted at `x = y = 1` before the first step | 0.618034 |
| B2 | the same with `+1` (no real root) | accepted at 1 | failure |
| C | `x+y = 4` ⏎ `x-y = 2`, `maxIterations = 1` | `MaxIterations` returned with the exact `x = 3, y = 1` | one consistent status and point |
| D | `a = exp(1000)` | runner success with `a = inf`; the checker's maximum error is 0 (NaN never wins `>`) | failure at the source, with variable and cause |
| E | unseeded `humidair2` | solver success at `T = 10000 °C`, `W ≈ −20`; the CLI refuses it, a parametric study would publish it and seed the next point | the same verdict everywhere |

| # | Item | Effort |
|---|------|--------|
| V1 | **One candidate record.** Every strategy returns, for the point it actually returns: `x`, `F`, the row scales, the status and why it stopped (strict convergence, rounding-limited, relative improvement, stall, iteration limit, cancelled, timed out, fatal). Exhaustion is declared after checking the last accepted step (case C; Newton also tests its small-step exit on the old norm). Scales are refreshed after Broyden and residual-only probes. The pipeline, the trace, multi-start and best-point selection read this record instead of re-evaluating (B5). A cancelled or fatal attempt is never promoted for its small norm. Tests: iteration limits of 1 and 2 on case C, a nonlinear case far from a root. | M |
| V2 | **Noise-floor acceptance instead of the relaxed tolerance.** Four paths accept a stalled iterate at `‖F‖ < lsRelaxedTolerance` (1e-2 in weighted units): Newton, Newton1D (twice, including its final polish) and Partitioned. A stall becomes acceptable only when every row is within the tolerance plus two units of its **noise floor**: `Σ_j \|J_ij\| ulp(x_j)` plus the round-off jitter of `F` measured by a few ulp-perturbations of `x`. This is `noiseFloor()` of `src/nh3h2o_flash.cpp`, the rule of the ammonia–water module's private Newton: move it to `solver_common.h` and reuse it (it costs a few evaluations, only on a stall). Any other stall is a failure handed to the next strategy. Sequence: first record the stop reason (V1) and count how many verified results of the examples and the library end through the relaxed exit today; then switch. Tests: case A in both scalings, an exact double root (`(x-1)^2 = 0`, linear convergence), a pole, a large cancelling energy balance. `lsRelaxedTolerance` then retires (O3). | M |
| V3 | **Tiny but decisive rows** (cases B1, B2). `relativeResidualWeight` switches every row of a block to the absolute test once one row scale reaches 1, a choice made for `condenser_3zones` and `CSL-0127`, whose tiny equations are rounding noise of a block of large terms; `relaxedResidualNorm` revisits only the rows that missed that test, and the checker's unit floor hides the error too. Keep the convergence test; add at apparent convergence a row-wise backward-error check, `\|F_i\|` against its own terms `S_i`, excusing a row whose residual is within its noise floor (V2). In B1, `\|F_2\|/S_2 ≈ 1/3`, far above any rounding. First flag the cases, measure them, then decide; protect `condenser_3zones`, `CSL-0127` and legitimate near-zero balances. Extend `[tiny-implicit]` (`tests/test_library_gaps.cpp`) from one coefficient (1e-5) to a sweep across the tolerance, with and without real roots. | M |
| V4 | **Finite values at their source.** Reject a non-finite residual, Jacobian, explicit value (`tryExplicitSolve` publishes without a check) or checked value, with the variable and the cause. The checker counts non-finite equations explicitly instead of reporting a zero maximum. | S |
| V5 | **One final verdict for every surface.** The runner owns the verdict of §6; the CLI, `/api/v1/solve`, both parametric paths (cached and full; today raw success updates `lastSolution`), the tests and the benchmark call it. A failed point never seeds the next one. The block solve inside a march keeps its cheap internal test (§12). Tests: a sweep whose middle point has no root, through both paths. | S |
| V6 | **Physical checks and wrong roots.** Equations alone cannot choose a branch: unseeded octane passed every equation with `y_NO ≈ −0.0019` (expected +0.0019); unseeded `exchangers2` with `A ≈ 939879` (reference 7.378). Add checks the model implies (mole and mass fractions in [0, 1], quality in [0, 1] where a property call needs it, positive absolute temperatures and pressures), reported as warnings in Solve and as rejections of a candidate in Try Harder (§9), which has other candidates to try. Never clamp arbitrary variables. | M |
| V7 | **Rank loss is a model diagnostic.** `exchangers2` has its `AU = A*U` closure commented out: the three wall heat balances and the reciprocal-U equation are dependent, so any `A` of a family solves it. Detect numerical rank loss at the solution (the QR of the last Jacobian is already there) and say so, with the variables of the null direction, in the console and `solver_final_residuals.md`. Do not tune Newton to reproduce one point of a family. | S |

---

## 8. Phase 2: bounded failures, no repeated work

| # | Item | Effort |
|---|------|--------|
| B1 | **One absolute deadline and real cancellation.** Today: `solveSystemBlock` creates a fresh thread-local `TimeoutGuard` per block; async strategies do not inherit it; `solveBlockParallel` waits in `future::get()` without a timeout; parallel multi-start replaces the user's token by its stop flag; Newton1D checks neither; tearing checks the timeout but not cancellation; Homotopy builds its corrector options without the token; a cancelled solve is reported as `MaxIterations`. Carry one deadline and one token through every strategy, probe, line search, corrector and wave. `timeoutSeconds` becomes the budget of a whole solve (one point of a sweep), the meaning a user expects (a behaviour change, for `versions.md`); per-stage budgets are internal (§9.2). Add `Cancelled` and `TimedOut` statuses that are never retried. Tests: a deadline during a parallel race, cancellation during a multi-start wave, two consecutive costly blocks (an indivisible property call or factorization may overrun). | M |
| B2 | **No sleeping monitor on the critical path.** On `advanced_features`, the parallel Newton/TR pair takes 0.31 ms without a token and **50.33 ms** with the GUI's unset token: `solveBlockParallel` joins a monitor that sleeps 50 ms between polls. Workers read the token and the shared winner flag themselves. Keep fatal-error precedence and define the winner of simultaneous successes (§9.2, determinism). | S |
| B3 | **Deduplicate Newton1D probes.** With 1,000 external variables equal to 1, a scalar problem took 20,107 evaluations at 102 distinct points (107 without them): phase 2 generates up to 20 probes per external and evaluates before sorting. Deduplicate exact finite values in insertion order, keep invalid probes as barriers, never merge nearby values across a narrow root. Count probes, not only traced iterations. | S |
| B4 | **Stop repeating rejected steps; explicit budgets.** With `solverPipeline = LevenbergMarquardt` and `maxIterations = 5`, a flat non-root (`(x-1)^2+(y-1)^2+1 = 0`, `(x-1)^2+2*(y-1)^2+2 = 0`) took 300 iterations at residual 2: `runSolverStrategy` imposes hidden minima (300/500 for TR, LM and KINSOL, 200 for Homotopy) and LM rebuilds `J` and `JᵀJ` at an unchanged point after each rejection. Reuse `F`, `J`, `JᵀJ`, `JᵀF` there; exit as stalled when the step cannot change the iterate. Put the per-strategy budgets in one table, visible in the trace. Test that a flat non-root falls through quickly and a curved valley still converges. | S |
| B5 | **One evaluation per result.** With tracing off, the linear model of case C costs five block evaluations: initial comparison, Jacobian, line search, next evaluation, attempt report. `Solver::solve` always builds a `SolverTrace`; `solveBlockSequential` evaluates a failed endpoint separately for the trace and the best point. Separate counters and the last point (always kept) from the vector history (traced runs only); reuse residuals at identical points within an unchanged block (V1). Never reuse a probe as the independent final check. Test identical results, diagnostics and counters with tracing on and off. | M |
| B6 | **Residual-only evaluation without gradients.** `computeJacobian = false` still seeds gradients of width `n` in implicit blocks: per residual call 15.5 / 135 / 436 µs for `n` = 64 / 256 / 512, against 20.2 / 201 / 1,143 µs for a full call (a cyclic block `v_i = 0.5*v_next + 1`). CoolProp and NH3H2O input clamps use nonzero gradients to tell unknowns from supplied values: keep that distinction (a per-input flag), compare residuals, warnings and domain errors with full evaluations, then measure. Start with blocks without gradient-dependent behaviour. | M |
| B7 | **Skip property partials that cannot reach the Jacobian.** `h^2 = enthalpy(Water, T=80, P=200000)` evaluates a property derivative (and two forward-difference validation updates) although `J` comes from the left side only. Reuse the humid-air dependency test for fixed state inputs, keeping concentration derivatives. Extend `[residual-only]` with work counts and an unknown-temperature control. | S |
| B8 | **A way back from an out-of-range quality.** `1000000 = enthalpy(Water, x=q, P=200000)` has derivative ≈ −2.2e6 inside [0, 1] and **zero** at `q = −0.2` and `1.5` (a hard projection): the step loses its direction back. Compare a one-sided recovery derivative or feasible trial steps on a coupled block with a known interior solution; final checks stay unclamped. | S |
| B9 | **Share block execution rules.** Parallel multi-start candidates call `solveBlockSequential` directly, bypassing reduction and tearing, while sequential candidates call `solveBlock`: comparing worker counts also changes the algorithm. The reduced scalar paths infer explicitness from the left-hand name alone (reuse `isExplicitAssignment()`, which excludes self-reference); the temporary `reducedEval` and `subEval` lack the block's lookup store; a reduction is committed before the reconstructed original block is validated. One retry policy object serves every path (it becomes the ladder of §9). Tests: a reduced self-reference, a reduced equation reading a CSV. | M |

---

## 9. Phase 3: a smarter Try Harder

### 9.1 What is wrong with Try Harder today

1. **It re-solves everything with the heaviest settings.** Tearing and
   symbolic reduction run *before* Newton on every eligible block, including
   the blocks *Solve* had converged: costly (`air_screw_compressor`
   6.1 → 63.4 ms seeded, `zorlu_heat_pump` 20.7 → 183.4 ms unseeded) and
   able to move a block that was fine to another root.
2. **One fixed order for every failure.** A singular Jacobian at the first
   iterate, a stall far from a root and an iteration limit reached while
   converging get the same seven strategies in the same order. Multi-start
   comes only after all of them failed, and each candidate replays the
   whole chain: up to 10 rounds × 7 strategies, again for each of 4
   candidates, on one hopeless block.
3. **No budget.** `timeoutSeconds` is per block and 0 by default; the only
   bound is the Stop button, which does not reach every strategy (B1).
4. **The solvers decide what "solved" means.** A relaxed stall or a
   success-shaped wrong root ends the search (Phase 1).
5. **Silent and GUI-only.** The outcome does not say which method worked
   nor suggest keeping the solution as guesses; the CLI cannot run it, so
   neither can a benchmark.
6. **About 20 interacting keys** shape it (`deepSearchPipeline`, its mode,
   four multi-start keys, three forced flags, every strategy's tuning), and
   `isMultiStartActive()` depends on `deepSearch` itself.

### 9.2 Design

The aims: no cost for a model that solves; escalate only the block that
fails; cheap and likely remedies first, chosen from how the block failed;
one budget; one verdict; the same answer on every run; a result that tells
the user what to do next.

**Resume, not restart.** Try Harder runs *Solve* block by block. The blocks
that converged before converge again, with the same root and the same cost
(the server does not keep the solver between requests, so this replays the
first solve's cheap work). Only a block that fails *Solve* enters the
ladder. When the ladder solves it, the next blocks go back to *Solve*.

**Diagnose, then order the ladder.** The candidate record (V1) of the
failed attempt gives the diagnosis:

| Diagnosis | Signal | Rungs, in order |
|-----------|--------|-----------------|
| Slow convergence | iteration limit with a residual still falling steadily | R0, then the default order |
| Scale spread | row scales `S_i` of the block spanning many decades | R1 (equation scaling), then default |
| Singular start | `SingularJacobian` at iteration 0–1, or rank loss | R1, R3 (spread starts), R2 |
| Domain wall | property or evaluation errors on trial points, clamped inputs | R2 (TrustRegion, PTC first), R3 |
| Stall away from a root | stall or line search failure, residual far above its noise floor | R3, R2, R4 |
| Non-finite start | `F` not finite at the guess | R3 (no local method can start) |

The default order is R0 → R1 → R2 → R3 → R4; the thresholds are set on the
benchmark.

**The ladder** (each rung ends at the first candidate that passes the
verdict of §6 with the physical checks of V6; the best point of the block
is kept across rungs):

- **R0 Continue** — Newton from where it stopped, with a larger iteration
  budget.
- **R1 Reformulate** — symbolic reduction and re-decomposition (exact,
  cheap); equation scaling when the row scales call for it rather than
  always; then Newton.
- **R2 Globalize from the same start** — TrustRegion; pseudo-transient
  continuation (§9.4, new); LM with the stall exit of B4; tearing for blocks
  of size ≥ `tearingMinBlockSize`.
- **R3 New starts** — the existing thermodynamic multi-start (one regime
  for the whole block: cheap and effective on compressors) and spread
  starts (§9.3: heat exchangers, towers, air handling, cycles). Each start
  runs Newton, then PTC. Candidates run in parallel waves.
- **R4 Global and derivative-free** — Homotopy (with pseudo-arclength once
  available, §9.5), BisectionND (n ≤ 8), and only those of KINSOL's modes
  and Partitioned that show verified wins nothing else gives on the
  benchmark; the others leave the ladder and stay available to experts.
- **Not in the first version: upstream causes.** A block can fail at every
  start because an upstream block took a wrong branch. The report names the
  upstream blocks that feed the failing one; re-solving them is an open
  question for later.

**Budget.** One absolute deadline for the whole Try Harder run (B1), shared
by rungs in fixed proportions (for instance a quarter for R0–R2, half for
R3, the rest for R4; unused time passes on). `timeoutSeconds` caps it; with
no timeout set, Try Harder uses a built-in budget of the order of a minute,
calibrated on the benchmark. Stop cancels everywhere.

**Determinism.** A parallel wave keeps, among its verified candidates, the
one of lowest index in a fixed candidate order, not the first to finish: it
stops when the lowest-index candidate still running has a higher index than
a verified one. Two runs give the same root.

**Outcome.** The console says, for each rescued block, which rung and
method solved it, and suggests *Update guesses*, so that the next *Solve*
converges with Newton alone. The debug folder gets the ladder trace (one
table per rescued or failed block: rung, method, time, stop reason). On a
failure, the console names the block, the diagnosis and its worst
equations (`solver_final_residuals.md` already has them).

**Surfaces.** The GUI button is unchanged. The CLI gets `--try-harder`
(README *Command Line Options*), which the benchmark (M2) and the library
tools use. Parametric studies keep *Solve* per point.

**Options.** The ladder replaces `deepSearchPipelineMode`, the forced
pre-pass flags and `multiStartMode = deepsearch`. `deepSearchPipeline`
stays as an expert override of the strategies of R2 and R4 (§11).

### 9.3 Spread starts (Drive-Spread Continuation)

The review's prototype (scratch drivers, not in the code): the existing
multi-start rebuilds every property-backed variable of a block at **one**
`(T, P)` regime. That rescues compressors but, for heat exchangers,
cooling towers, humid-air units and many cycles, it collapses the driving
forces the equations need (`ΔT`, `Δh`, wet-bulb lift, the high/low pressure
split): the Jacobian is singular at the first step, or Newton settles on a
tiny-residual wrong branch. Spreading the states instead — across the hull
of the known temperatures and pressures, with properties recomputed at each
state's own `(T, P)`, typed companions (efficiencies mid-range, flows on
log scales, humidity ratios moist but unsaturated), a short walk away from
rank-deficient neighbourhoods, then Newton/TrustRegion — verified 8 of the
13 hard models (multi-start 3, Deep Search 3). It alone recovered
`cooling_tower`, `orc_co2`, `humidair2` and `chemical_equilibrium_octane`,
the last two on the correct branch where the others returned wrong roots.

Changes before it enters R3:

1. **States from structure, not names.** The prototype ordered states by
   name roles (`_su`/`_ex`, high/low, wet/dry). `groupStates()`
   (`src/diagram/states.cpp`, used by the Diagrams tab) already groups the
   variables of a model into states by the property calls they share. Move
   it to a module that both the solver and the diagrams use, spread those
   states, and keep names only as a tie-breaker for ordering.
2. **No reference values in the acceptance.** The prototype stopped at the
   first recipe whose result matched the test's reference value, which
   production does not have. Accept by the verdict and the physical checks
   (V6), and measure how many of the eight wins remain.
3. **Generic spreads, not model-class recipes.** The recipes (`bc_hx`,
   `cycle_orc`, `cycle_co2`, `ahu_path`, `chem_hot`, …) and the seed of
   2.5–4 kJ/kg-K for a wet specific heat are tuned to the examples. Keep a
   few generic spreads (the hull of the known states, a wider band, a
   low-discrepancy sequence inside it) and validate on the held-out set
   (M3).
4. **Walk with PTC.** The prototype's walk was damped Gauss–Newton on
   ½‖F‖², whose stopping points include non-roots (the flat valley of B4);
   those of pseudo-transient continuation are roots (§9.4). Compare both.
5. **Engage by diagnosis** (singular start, stall away from a root, a
   candidate rejected by the verdict), after the one-regime multi-start on
   the blocks it suits: it found `scroll_compressor` in 0.27 s with four
   workers, where Deep Search took 3 s and missed.

Still missed by every method so far: `cooling_coil`, `orc_extraction`,
`heat_pump_MSTh_SB_R10`, `internal_combustion_engine_cpbar`, and
`exchangers2`, a model issue (V7).

### 9.4 Pseudo-transient continuation (to explore)

**The method.** Pseudo-transient continuation (PTC, ΨTC) follows the
pseudo-time flow `V·dx/dτ = −F(x)` to its steady state, one backward-Euler
step at a time:

```
(V/δ_k + J(x_k)) s_k = −F(x_k),     x_{k+1} = x_k + s_k
δ_{k+1} = δ_k · ‖F(x_{k−1})‖ / ‖F(x_k)‖        (switched evolution relaxation)
```

A small pseudo-time step `δ` gives short, safe steps; as the residual falls,
`δ` grows and the iteration becomes Newton, with Newton's quadratic final
convergence (Kelley & Keyes 1998). A step that fails (a property call out
of range, a non-finite residual, a large increase of the residual) is
rejected and retried with a smaller `δ`.

**Why it suits CoolSolve.**

- Its **stationary points are the roots** of `F`. Levenberg–Marquardt is a
  pseudo-time flow too, but on ½‖F‖²: it can settle where `JᵀF = 0` with
  `F ≠ 0` (the flat non-root of B4). PTC cannot stop at such a point
  (whether it reaches a root is another matter, below), and the regularizing
  shift `V/δ` keeps the step defined where `J` is singular, without
  squaring its condition number as `JᵀJ` does.
- **Many models are steady states of a physical transient** (heat
  exchangers, towers, storage, cycles): the pseudo-time flow often moves
  like the plant settling, where a full Newton step jumps across the domain
  of a property function.
- **The matching provides `V`.** PTC needs to pair each equation with an
  unknown, and to know the sign of that pairing; the textbook `V = I`
  assumes both. The Hopcroft–Karp matching pairs equation `i` with its
  output variable `m(i)`. Take `V = diag(J_{i,m(i)}(x_0))`, the matched
  diagonal at the start (with a floor from the column scale when it is
  zero; frozen or refreshed with `J`, to measure). Then `V` carries the
  units of `F/x`, so `δ` is dimensionless, and each equation relaxes its
  own variable in the direction that lowers its residual. For a small `δ`
  the step tends to `−δ V⁻¹ F`: the per-variable update of the Partitioned
  solver (`−ω F_i / J_{i,m(i)}`, the same pairing) with `ω = δ`; for a
  large `δ`, to Newton. PTC therefore spans Partitioned and Newton with
  one automatic control, and could replace Partitioned in the ladder.
- **It costs what Newton costs** per iteration: one factorization of a
  matrix of `J`'s pattern, no line search, no corrector loop, the same
  equation scaling (`solveEquilibrated()`). It needs more iterations.

**Relation to the existing homotopy.** CoolSolve's homotopy is the
fixed-point homotopy `t·F(x) + (1−t)·(x − x0)`, whose Jacobian
`t·J + (1−t)·I` has PTC's form with `δ = t/(1−t)` and `V = I` in raw
variables, where a step of 1 Pa weighs as much as a step of 1 in a mass
fraction. It also tracks the path tightly (up to 200 steps of up to 30
corrector iterations), where PTC takes one linear solve per pseudo-time
step and lets the residual drive `δ`. PTC with the matched `V` is the
cheaper and better-scaled relative; Homotopy keeps the role of following a
path through folds (§9.5).

**Limits.** The flow may have no stable steady state near the start. A
root is stable for the flow when every eigenvalue of `V⁻¹J` there has a
positive real part; with the matched `V`, `V⁻¹J` has a unit diagonal, so
this holds where the matched couplings dominate, not in general. An
eigenvalue with a negative real part repels the flow from the root, and
complex ones can make it oscillate. Then `δ` stays
small and the method crawls: it must end at its share of the budget and
report a stall, never accept one (V2). Equations that the matching leaves
weakly paired (explicit algebraic constraints) may need `V_ii = 0`, the
differential-algebraic form analysed by Coffey, Kelley & Keyes (2003).

**What to build and measure.** A strategy `PseudoTransient` in its own
file (`src/solver_ptc.cpp`, contributing §3.2), using the block's matching,
the evaluation and linear solve of Newton, and fixed internal parameters
(initial `δ`, its bounds, the rejection factor), calibrated on the
benchmark: **no new `coolsolve.conf` key**. It is not the time march of
`INTEGRAL` (that integrator works on the reduced problem of a dynamic model
with a finite-difference Jacobian of `f`); it reuses the block problem and
its analytic Jacobian. Compare on the hard set and the held-out set, at an
equal budget: against TrustRegion, LM and Homotopy from the same start
(R2), against Partitioned in R4, and as the walk of the spread starts
(§9.3). It enters the ladder if it has verified wins of its own or matches
the others for less work.

### 9.5 Other rungs to evaluate

Each joins the ladder on the same condition: verified wins nothing else
gives on the hard set, no loss on the held-out set, at an equal budget.

- **Pseudo-arclength continuation in Homotopy** (Keller 1977): passes the
  turning points where the homotopy path folds back in `t` (stalls of the
  `scroll_compressor` class: line search failures, Homotopy at its
  iteration limit). The November report shows Homotopy rescuing
  `cooling_coil` and `heat_pump_MSTh_SB_R10` in some configurations; under
  short budgets nothing recovers them yet. 1–2 weeks.
- **Simplex and positivity starts for compositions.** Mole-fraction blocks
  (`chemical_equilibrium_octane`) and clearance-scale algebra stall near
  `‖F‖ ≈ 0.01`; BisectionND refuses blocks above 8 unknowns. A start on the
  simplex of the fractions, iterated in log or logit variables.
- **N-dimensional residual probing.** Newton1D's pole-aware probing,
  generalized to larger blocks where BisectionND never runs; fail fast on a
  non-finite residual at the guess before spending the budget.
- **Humid-air starts.** Humidity ratios and relative humidities beyond the
  `R = 0.5` default of the inference, combined with the spread starts, so
  that an ε-NTU model never starts at `ω → 1` with equal wet-bulb ends.

### 9.6 Done when

- *Try Harder* verifies at least the union of today's recoveries on the
  hard set — `piston_compressor`, `refrigeration_compressor`,
  `scroll_compressor`, `cooling_tower2`, `internal_combustion_engine`
  (multi-start or Deep Search) and `cooling_tower`, `orc_co2`, `humidair2`,
  `chemical_equilibrium_octane` (spread starts) — within its budget, by the
  verdict of §6, not by a reference value;
- the held-out set loses no model, and no model moves to another root;
- *Solve* is unchanged on every verified model (same verdict, same root,
  time within noise);
- the CLI and the GUI give the same outcome for the same model.

---

## 10. Phase 4: large blocks and expensive properties

The full library regression takes about 114 s, of which `CSL-0326`
(*thermosyphon_hx*) takes 50–61 s and eight ammonia–water models about
54 s together.

| # | Item | Effort |
|---|------|--------|
| P1 | **Sparse factorization of large blocks.** 95 % of `CSL-0326`'s run is the dense `ColPivHouseholderQR` of the 3599 × 3599 Jacobian of one block in `NewtonSolver::solve` (6 iterations of 10 s; the 3332 block evaluations take 3 s). The matrix has 19 074 structural non-zeros (5.3 per row); a sparse LU with its pattern takes 15 ms (SuperLU, 42 351 non-zeros in L + U). One dense double matrix costs about 99 MiB, and the path holds several (`BlockEvaluator`'s nested vectors, the copy of `setBlockEvaluate`, Newton's unscaled and scaled matrices). Order: benchmark Eigen `SparseLU` on recorded Jacobians; then sparse assembly and reuse of the symbolic analysis for a fixed pattern (with the dependencies that branches and procedures can add, not only the first iterate's non-zeros). Choose the crossover by size, density and fill; check the linear residual and fall back to pivoted QR on rank or accuracy trouble. Measure peak memory, assembly, factorization and total time on `CSL-0326`, its `:row` variant, `CSL-0127:gascooler` and small dense controls. | L |
| P2 | **Ammonia–water models** (`CSL-0364`, `CSL-0352:coolsolve`, `CSL-0354`, `CSL-0361`, `CSL-0360`, `CSL-0363`, `CSL-0249`, `CSL-0347`; all match). Profile by input triple, phase, rejected trial and duplicate state before attributing the time to flashes. One known duplication: `src/evaluator_nh3h2o.cpp` calls `solveState` for specific heat and expansion, then `singlePhaseExtras` (`src/nh3h2o_flash.cpp`) solves the same flash again. Share one validated state; consider per-evaluation reuse keyed by sorted SI inputs and model, distinct from the saturation warm start. Compare derivatives, phase boundaries and invalid-input diagnostics. Internal to the module. | M |
| P3 | **Hybrd-native `O(n²)` triangular solve for TrustRegion's Broyden mode** (§4.6): solve against the maintained `R` instead of rebuilding `J = Q·R` and re-running the pivoted QR. Only if profiles show significant time there; it gives up rank-revealing pivoting. | M |
| P4 | **Dynamic column scaling in Newton and LM**: extend `diag ← max(diag, ‖J[:,j]‖)`, already in TR, through a shared helper in `solver_common.h`. Without a new key: it becomes the behaviour of `enableScaling` if the benchmark shows a gain with no verdict lost, otherwise it is dropped. | M |

---

## 11. Phase 5: fewer options

`coolsolve.conf` has 74 keys today; 56 belong to the algebraic solver, and
about 40 of those tune a single strategy (8 for TrustRegion, 7 for LM, 6 for
KINSOL, 6 for the line search, 4 for Partitioned, 3 for tearing, 2 for
BisectionND, …). The GUI shows them all in one editor. The user should need
none of them to solve a model: *Solve*, then *Try Harder*, then *Update
guesses*.

| # | Item | Effort |
|---|------|--------|
| O1 | **Three tiers.** **User** (the main GUI editor and the main part of `examples/coolsolve.conf`): `tolerance`, `maxIterations`, `timeoutSeconds`, `threads`, the CoolProp, `INTEGRAL` and LaTeX keys. **Expert** (a collapsed *Expert* group and section): `solverPipeline`, `deepSearchPipeline`, `enableTearing`, `enableSymbolicReduction`, `enableEquationScaling`, `enableScaling`, `multiStartMode`. **Developer** (not in the GUI; an appendix of the conf file; the diagnostic rows of the benchmark): the per-strategy keys (`tr*`, `lm*`, `kinsol*`, `ls*`, `partitioned*`, `bisectionND*`, `broyden*`, tearing sizes), `pipelineMode`, `relativeTolerance`, `stepTolerance`, `verbose`, `debugReductionPath`. Every key stays accepted: backward compatibility (contributing §1.7). | M |
| O2 | **One `threads` key** for all parallel work (multi-start waves, parallel pipelines), with `multiStartNumCores` accepted as an alias. | S |
| O3 | **Retire** (accepted with a deprecation warning for one release, then removed): `tearingInnerIterations` (no effect since the linearized sweep), `multiStartEnabled` (legacy alias of `multiStartMode`), `deepSearchPipelineMode` (the ladder decides its parallelism), `lsRelaxedTolerance` (after V2), the `partitioned*` keys if PTC replaces Partitioned; `coolpropCacheEnabled` is implemented or retired (M6). | S |
| O4 | **One description of every key**: name, type, default, tier, documentation. `SolverOptions`' defaults, `loadSolverOptionsFromFile()`, `examples/coolsolve.conf`, the GUI's `ConfigEditor.tsx` and the benchmark's column labels are generated from it or tested against it, so that a default cannot differ between them again (the `enableTearing` label of M6). | M |
| O5 | **A rule for new options**, to be written into contributing §5.2 ("default off for any new analysis pass"): a new method enters as a developer-tier strategy with a benchmark row. When it shows verified wins nothing else gives, at equal budget and with no loss on the held-out set, it joins the Try Harder ladder and needs no user key. A key whose non-default value wins nothing on the benchmark for two releases is retired. | S |

---

## 12. Dynamic solver items

These belong to [Dynamic Solving](integral_table.md) (§7.2 there) and
follow the verdict of Phase 1. Each is a case of the false-success corpus
(M1).

| # | Item | Effort |
|---|------|--------|
| D1 | **No non-finite or invented values in a march.** `y = 1 + INTEGRAL(exp(1000),t,0,1,0.25)` succeeds with the trajectory `1, inf, inf, inf, inf`; `den = 0` ⏎ `y = 1/den + INTEGRAL(rate,t,0,1,0.25)` ⏎ `rate = 1` succeeds with `0, 0.25, …, 1`, an initial condition invented by `evalBaseExpr`, which substitutes zero for a division by zero. `evaluateRHS` reads the integrand without a finite check, and `evalRow` catches every exception and keeps a partial state; `checkSolution` skips integral declarations. Require finite outputs, initial states, right-hand sides and accepted states, with time, variable and cause; reuse the normal expression evaluator for the bases; tell retryable trial errors from fatal model errors. Test both models with every integrator, plus a valid trajectory. | M |
| D2 | **A failed output row is never published.** With `integralMethod = BDF`, a `CALL ERROR` at `t = 0.5` in a function of an output variable exits 0, with the row `t = 0.5` holding `z` from `t = 0.25` (the state advanced, the algebraic re-solve failed). Propagate the error and its time; extend the BDF row test (`tests/test_integrator_bdf.cpp`). | S |
| D3 | **Try the minimum step before giving up.** RK45 with `integralMinStep = 0.1` and an initial trial of 0.2 on `rate = -2.5*y` stops at `t = 0` after one rejection: the rejection branch of `IntegralSolver::solve` clamps the next step to the minimum, then fails because it equals the minimum. Retry at the floor when the rejected step was larger; fail when a step at the floor is rejected, time cannot advance, or the attempts run out. Test through the production march for RK45 and BDF (the unit-test march already retries and cannot show the failure). Expected: ten steps, `y(1) = 0.08208508`. | S |
| D4 | **Count the actual work.** `rhsEvaluations` adds the stepper's count, not the re-solves of `evalRow` nor the failed calls. RK45 evaluates `k7` at the accepted endpoint, which an output row and the next `k1` can evaluate again (up to eight algebraic solves per step instead of six). Count right-hand sides, rows and Jacobians separately, then reuse a matching accepted endpoint, invalidated on rejection or input change. | S |

---

## 13. How to land a change

- **One branch per item.** A change of the core (solver, evaluator,
  structural analysis) is not merged before the maintainer's review. Its
  note lists the files touched (core or module-internal), what guarantees
  that other models are unaffected, and the baselines before and after.
- **Every change**: the false-success corpus (M1), `./coolsolve_tests`,
  `[examples-comprehensive]` (gated, M4), and the targeted tests of the
  item, negative cases included (contributing §2.3).
- **Numerical changes**: the policy benchmark (M2) in A/B, compared cell by
  cell for both policies, seeded and unseeded; every lost cell is
  reproduced and attributed with an on/off toggle of the change before a
  decision. The library regression at the matched pin (M0) shows no new
  unexplained deviation. Phase 3 changes also run the held-out set (M3).
  Repeat difficult starts with fixed perturbations of the supplied guesses;
  compare serial and parallel runs.
- **Speed changes**: work counts first, then paired Release medians and
  tails. Report the cost of the whole workload and the common verified
  successes separately. An early wrong answer, a dropped model or a
  different root is never a speedup.
- **Tolerances**: a solver's convergence criterion is never relaxed to pass
  a test; comparison tolerances (reference values, EES results) are another
  matter and are named as such.
- **Performance discipline** (contributing §5): Phase 1 can cost time on
  paths that today end in a false success; report those models separately
  — they are corrections, not regressions of the ±10 % rule.
- **Documentation**: this page (the item's status, the measured results),
  `examples/coolsolve.conf` and the GUI for any key (§11), the README
  (*Features*, *How It Works*, *Command Line Options*) when a policy
  changes.

---

## 14. Not recommended

| Improvement | Why skip |
|-------------|----------|
| **A new solver before Phase 1** | A false success stops the pipeline before any fallback runs; a different portfolio cannot fix it. |
| **Loosening the global tolerance** | A `1e-6` run did not raise the number of verified unseeded passes, and the solver criterion stays strict (§13). |
| **Tuning Newton to reproduce one point of a family** | `exchangers2` is a model with dependent equations: fix the model, report the rank loss (V7). |
| **Clamping arbitrary variables to physical ranges** | Hides wrong roots instead of rejecting them; the physical checks of V6 reject candidates without changing the equations. |
| **Name-based recipes as the main mechanism of the spread starts** | Overfit to the examples' naming; spread structural states (§9.3). |
| **Anderson acceleration or Picard as a default rung** | No Jacobian → slower than Newton when Newton works. KINSOL's fixed-point modes stay in the expert pipeline unless the benchmark shows verified wins nothing else gives (R4). |
| **Code complexity monitor** | LOC tracking is noise, not signal. |
| **Nonlinear preconditioning (residual weighting)** | Variable scaling and the diagnosed equation scaling of R1 address the same problem. |
| **Better initial guess via a simplified model** | Requires model-specific knowledge and a meta-solving infrastructure. Try Harder's starts and *Update guesses* cover the generic case; the manual workflow is in [Debugging Models](debugging_models.md). |
| **Compiled block evaluation** | A flat list of operations on doubles touches only the walk of the AST (§4.7): at most about 2.7× where that walk dominates. Slot evaluation already removed the name lookups. |

---

## 15. References

**Trust-region / hybrd / Broyden:**

- Powell, M. J. D. (1970): *A Hybrid Method for Nonlinear Equations*.
  In P. Rabinowitz (ed.), *Numerical Methods for Nonlinear Algebraic
  Equations*, Gordon and Breach. (The `scipy.optimize.fsolve` algorithm.)
- Moré, J. J., Garbow, B. S., Hillstrom, K. E. (1980): *User Guide for
  MINPACK-1* (ANL-80-74), Argonne National Laboratory.
- Broyden, C. G. (1965): *A class of methods for solving nonlinear
  simultaneous equations*. Math. Comp. 19.
- Dennis, J. E., Moré, J. J. (1977): *Quasi-Newton methods, motivation
  and theory*. SIAM Review 19.
- Kelley, C. T. (2003): *Solving Nonlinear Equations with Newton's
  Method* (SIAM), Chapter 4.

**Linear algebra:**

- Golub, G. H., Van Loan, C. F. (2013): *Matrix Computations*, §12.5
  for rank-1 QR updates.

**Continuation:**

- Keller, H. B. (1977): *Numerical Solution of Bifurcation and
  Nonlinear Eigenvalue Problems*. In *Applications of Bifurcation
  Theory*, Academic Press.
- Allgower, E. L., Georg, K. (2003): *Introduction to Numerical
  Continuation Methods*, SIAM.

**Pseudo-transient continuation:**

- Kelley, C. T., Keyes, D. E. (1998): *Convergence analysis of
  pseudo-transient continuation*. SIAM J. Numer. Anal. 35.
- Mulder, W. A., van Leer, B. (1985): *Experiments with implicit upwind
  methods for the Euler equations*. J. Comput. Phys. 59. (Switched
  evolution relaxation.)
- Coffey, T. S., Kelley, C. T., Keyes, D. E. (2003): *Pseudotransient
  continuation and differential-algebraic equations*. SIAM J. Sci.
  Comput. 25.

**Line search / least squares:**

- Grippo, L., Lampariello, F., Lucidi, S. (1986): *A nonmonotone line
  search technique for Newton's method*. SIAM J. Numer. Anal. 23.
- Zhang, H., Hager, W. W. (2004): *A nonmonotone line search technique
  and its application to unconstrained optimization*. SIAM J. Optim. 14.
- Madsen, K., Nielsen, H. B., Tingleff, O. (2004): *Methods for
  Non-Linear Least Squares Problems* (2nd ed.), DTU. Source of
  Nielsen's λ update.
- Transtrum, M. K., Sethna, J. P. (2012): *Geodesic acceleration and
  the small-data limit of nonlinear least squares*. PNAS 109.

# CoolSolve — Solver Architecture & Roadmap

*Last updated: December 2026 (after CoolSolve 0.5).*

This document describes the algebraic solver: its architecture, the
algorithm portfolio, what its tests measure, what the improvement plan of
December 2026 has done and what it leaves. Dynamic models (`INTEGRAL`) are
documented in [Dynamic Solving](integral_table.md); the items of the plan
that concern them are in §12.

---

## 1. Architecture

### 1.1 How a block is solved

The equations are decomposed into blocks (Hopcroft–Karp matching, Tarjan
SCC), solved in topological order. A value that the model gives stays out
of the loop of the blocks that read it, also when it is an output of a
`CALL` that another equation fixes. Each block goes through, in this order:

1. **Explicit evaluation** — a block `x = expr(known)` is evaluated directly
   (`tryExplicitSolve`); most blocks of a model end here.
2. **Newton1D** — the other size-1 blocks (Newton + probing + bisection).
3. **Tearing** (`enableTearing`, off by default, blocks of size ≥
   `tearingMinBlockSize`). When it solves the block, the pipeline does not
   run.
4. **The solver pipeline** (`solverPipeline`, `Newton` by default) —
   sequential (each strategy in turn; the chain restarts from the best
   point, up to 10 rounds, while the residual keeps dropping by 5 %) or
   parallel (first to converge wins).
5. **Try Harder** (§9) — only when asked for: the ladder of attempts, on a
   block that steps 1–4 do not solve.

### 1.2 Two user-facing policies: Solve and Try Harder

| | **Solve** (default) | **Try Harder** |
|---|---|---|
| On a block that Newton solves | steps 1–4 of §1.1 | the same steps, the same iterations, the same root |
| On a block that fails | the model fails, with the block and its equations | the ladder of §9: reformulation, other methods, other starts |
| Time | `timeoutSeconds` (0: no limit) | the same; without one, 60 s for all the ladders of a solve |
| Reachable from | CLI, GUI, parametric studies | GUI (the *Solve* button becomes *Try Harder* after a failure), CLI `--try-harder`; every solve with `multiStartMode = always` |

`SolverOptions::deepSearch` selects Try Harder; it is not a key of
`coolsolve.conf`.

### 1.3 What "solved" means

One verdict (`verifySolution`, `src/runner.cpp`) serves the CLI, the GUI,
the parametric studies, the tests and the benchmark. A model is solved when
the solver reports success **and** every original equation is met at the
solution, evaluated again with the tables and the configuration of the
model (`src/solution_checker.cpp`). Otherwise the status is `CheckFailed`,
nothing is written to the `.sol`, and the point seeds no other one.

- **Convergence** is `tolerance` alone, on the residual of each equation
  relative to its terms (*Convergence* in the
  [Language Reference](language_reference.md)). No looser tolerance accepts
  a stalled iteration.
- **Rounding noise** is measured, not assumed: a stalled point is a solution
  only when no representable point does better (`isAtNoiseFloor`,
  `solver_common.h`), i.e. every equation is within its tolerance plus the
  effect of one ulp of the variables and the jitter of its own evaluation.
- **Tiny equations**: an equation of terms far smaller than the others of
  its block can pass the test of the block without being met. It is weighed
  by its own terms and iterated further (`confirmConvergence`).
- **Finite values**: an infinite or undefined value is an error at its
  source, with the variable, the equation and the values it reads.
- **Interruption**: `timeoutSeconds` is the time of a whole solve. Every
  strategy polls one function (`SolverOptions::interruption`) and returns
  `Cancelled` or `TimedOut`, never retried. An evaluation that lasts asks it
  too, before each property call and at each turn of a loop of a user
  function (`EvaluationGuard`), and the solver keeps its last iterate.

Two warnings say that a solution may not be the one wanted: **W003**, a
value that no physical state has (`src/physical_bounds.cpp`: temperatures,
pressures, densities, humidities, fractions of a composition), and
**W004**, variables that the equations do not determine (rank loss of the
Jacobian at the solution, `findRankLoss`).

### 1.4 File structure

| File                       | Content                                                               |
|----------------------------|-----------------------------------------------------------------------|
| `solver.h`                 | Solver classes, `SolverOptions`, statuses, trace |
| `solver_common.h`          | Shared by the strategies: scaling, weighted residuals and convergence tests, noise floor, `NonMonotoneHistory`, `solveNewtonStep()`, fatal errors |
| `solver.cpp`               | Orchestrator: blocks, tearing, pipeline, partitioned, warnings |
| `solver_ladder.cpp`        | *Try Harder* (§9): the attempts, their order, their threads and budget |
| `solver_starts.h`/`.cpp`   | Starting points spread over the thermodynamic states of a model (§9.3) |
| `solver_ptc.cpp`           | Pseudo-transient continuation (§9.4) |
| `solver_newton.cpp`        | Newton, non-monotone Armijo line search, Broyden updates |
| `solver_newton1d.cpp`      | One unknown: Newton, probing, bisection |
| `solver_trust_region.cpp`  | Trust region dogleg, optional Broyden/QR reuse |
| `solver_lm.cpp`            | Levenberg-Marquardt |
| `solver_bisection_nd.cpp`  | N-dimensional bisection (sign-pattern simplex) |
| `solver_homotopy.cpp`      | Homotopy continuation (predictor-corrector) |
| `solver_kinsol.cpp`        | KINSOL modes: inexact Newton + line search, Picard, Anderson |
| `solver_linear.cpp`        | Sparse factorisation of large blocks, rank loss at a solution |
| `solver_hybrd_qr.h`/`.cpp` | Rank-1 updates of a QR factorisation |
| `physical_bounds.h`/`.cpp` | The values that no physical state has |
| `solution_checker.cpp`     | Verification of every original equation |
| `option_keys.h`/`.cpp`     | The keys of `coolsolve.conf`: name, tier, field, range (§11) |
| `structural_analysis.h`/`.cpp` | Matching, blocks, Dulmage–Mendelsohn |

### 1.5 CoolProp integration

| Concern | Implementation |
|---------|----------------|
| Backend | Low-level `AbstractState` API (2–5× faster than `PropsSI`); `PropsSI` only as a fallback |
| Caching | `thread_local AbstractStateCache` keyed by `(backend, fluid)`: each thread has its own states. `coolpropCacheEnabled = false` makes a new state for each call (a check, much slower) |
| Derivatives | Only with respect to the inputs that depend on an unknown of the block. `first_partial_deriv()` gives them in single phase; forward differences (5 % tolerance) catch the bad ones near phase boundaries of pseudo-pure fluids and mixtures, and then replace both. **Inside the saturation dome of a pure fluid** (HEOS) they are those of the lever rule in (T, Q), exact, from `first_saturation_deriv()` at the saturated liquid and vapour (`twoPhaseDerivatives`, `src/evaluator.cpp`). Toggle: `coolpropEnableAnalyticalDerivatives` (default `true`) |
| Superancillaries | Enabled by default (`coolpropEnableSuperancillaries`); disable with `--no-superancillary` |
| Ammonia–water | Its own module (`src/nh3h2o*.cpp`, no CoolProp). Each thread keeps its last 64 solved states: `h`, `s` and `v` of one state are one flash |

---

## 2. Solver algorithms

*Solve* and *Try Harder* are the two policies of §1.2; "opt-in" means the
user must add the strategy to `solverPipeline` or switch the option on.

| Algorithm | Used by | Notes |
|-----------|---------|-------|
| **Newton + non-monotone line search** | Solve, Try Harder | Grippo-Lampariello-Lucidi (1986) non-monotone Armijo (`lsNonMonotoneMemory`, default 10, bounded by `R × φ_current`); optional Broyden rank-1 updates (`broydenRecomputeInterval`, default 0 = always the full Jacobian) |
| **Newton1D** | Automatic for size-1 blocks | 4-phase Newton + probing + bisection hybrid. A Newton step that increases \|F\| (e.g. the jump over the pole of `phi = V/(U*A)`) is rejected and retried with half the step; a step that changes the sign of F is kept as a bracket. A bracket that shrinks to a jump of F (a pole, the penalty value of a failed property call) holds no root: the next one is tried |
| **Pseudo-transient continuation** (`PseudoTransient`) | Try Harder; opt-in | Implicit Euler steps on `V dx/dτ = −F`, from cautious steps to Newton's. §9.4 |
| **Trust Region Dogleg** | Try Harder; opt-in | Adaptive initial radius, graduated radius adaptation, gradient-direction recovery after >15 consecutive rejections; optional Broyden/QR reuse (`trBroydenRecomputeInterval`, §4.6) |
| **Levenberg-Marquardt** | Try Harder; opt-in | Nielsen's λ adaptation; cumulative Marquardt diagonal scaling; geodesic acceleration (Transtrum & Sethna 2012) |
| **BisectionND** | Try Harder (blocks ≤ `bisectionNDMaxBlockSize`); opt-in | Sign-pattern simplex, derivative-free |
| **Homotopy continuation** | Try Harder; opt-in | Fixed-point homotopy `H = t·F(x) + (1−t)·(x − x0)`, predictor-corrector with adaptive step |
| **Partitioned** | Try Harder (last); opt-in | Per-variable diagonal updates |
| **KINSOL** | Try Harder (line search mode); opt-in | The three SUNDIALS KINSOL modes: inexact Newton + Dennis-Schnabel line search (`linesearch`, default), Picard (`picard`), Anderson (`fp`) |
| **Tearing** | Opt-in (`enableTearing`); first attempt of Try Harder | Greedy FVS + acyclic sequential solve + Newton on tear residuals (Schur complement; the acyclic variables follow the tear step to first order), each outer step damped by a bounded line search |
| **Equation scaling** | Opt-in (`enableEquationScaling`); first attempt of Try Harder | Row/column equilibration of the Newton step. §4.8 |
| **Sparse factorisation** | Automatic, large sparse blocks | §10, P1 |
| **New starts** | Try Harder (`multiStartMode`) | States spread over the known range, or one state for the whole block. §9.3 |
| **Explicit solve** | Automatic | `x = expr(known)`: the right-hand side, evaluated once |

Symbolic block reduction, a pre-pass of earlier versions, is gone: since
the decomposition keeps the given outputs of a `CALL` out of the loop
(§1.1), it could reduce no block (§14).

### 2.1 Performance & profiling infrastructure

| Feature | Notes |
|---------|-------|
| `PipelineTiming` | Time of each stage, shown in the GUI and in `profiling.md`; the CoolProp warm-up is part of the total |
| Work counters | Block evaluations, property calls (failed ones included) and their time, atomic: parallel attempts count together |
| Variable scaling | `computeScalingFactors()` in `solver_common.h`, used by every strategy |
| `[policy-benchmark]` | *Solve* and *Try Harder* on the examples, with and without guesses, by the time to a **verified** answer (§3) |
| `[library-heldout]` | The same on the models of the library |

---

## 3. Results

### 3.1 Examples and library

"Before" is `main` at the start of the plan with the dashboards (`43c6fcb`), "after" the branch of the plan, on the same machine,
five models at a time (24 December 2026). *Verified*: every equation is met and the values are the reference ones. The time counts
every model, failures included.

| Models | Policy, guesses | Verified: before → after | Time: before → after | Longest |
|--------|-----------------|--------------------------|----------------------|---------|
| Examples (49 that parse) | *Solve*, with | 47 → 47 | 0.15 → 0.13 s | |
| | *Solve*, without | 34 → 34 | 1.0 → 1.0 s | |
| | *Try Harder*, with | 48 → 48 | 0.9 → 0.2 s | |
| | *Try Harder*, without | **38 → 45** | **118 → 17 s** | 63 → 9 s |
| Library (352) | *Solve*, with | 352 → 350 (1) | **69 → 25 s** | 21 → 7 s |
| | *Solve*, without | 251 → 251 | 60 → 41 s | 14 → 10 s |
| | *Try Harder*, with | 351 → 350 (1) | 104 → 26 s | 29 → 7 s |
| | *Try Harder*, without | **277 → 314** | **1342 → 563 s** | 369 → 59 s |

(1) `CSL-0137` and `CSL-0260` are refused: they have a variable without equation (V8, §7). Corrected in the library since (2026-12-25).

- *Try Harder* without guesses gains 39 library cases and loses two, which end at another root (`CSL-0112`, `CSL-0272:coolsolve`).
  The solutions that are not the reference ones, or that the final check refuses, go from 21 to 17, and from 6 to 1 on the examples.
- With guesses, 437 models of the examples and the library give the values of `main` to the tolerance of the solver; one more solves
  (`nh3h2o_absorption_two_stage`), the two of note (1) no longer do.
- `CSL-0326`, one block of 3599 unknowns, is not in the table: 50 to 60 s → 3 s.
- Compare two versions on the same day: the load of the machine changes these times by a factor of two.

### 3.2 Hardest models

The largest and most coupled models in the suite (used for stress
testing new solver work): `zorlu_heat_pump` (63 variables),
`condenser_3zones` (62), `heat_pump_MSTh_SB_R10` (39), `orc_r245fa` (38),
`orc_co2` (28), `cooling_tower` (22), `air_screw_compressor` (a 13-variable
near-singular leakage block).

The **hard set without initials** (`COOLSOLVE_BENCH_MODELS=hard`):
`cooling_tower`, `cooling_tower2`, `orc_co2`, `humidair2`,
`chemical_equilibrium_octane`, `scroll_compressor`, `piston_compressor`,
`refrigeration_compressor`, `cooling_coil`, `orc_extraction`,
`heat_pump_MSTh_SB_R10`, `internal_combustion_engine_cpbar`, `exchangers2`.

*Solve* finds none of them. Still missed by *Try Harder*: `cooling_coil`
(an upstream block takes a wrong branch), `internal_combustion_engine_cpbar`
and `exchangers2`, a model issue (V7, §7).

---

## 4. Implementation notes

The sections below describe non-obvious implementation choices that are
still relevant as background reading when modifying these solvers.

### 4.1 The attempts of a strategy

- **Budgets** of iterations are in one table (`strategyIterationLimit`);
  `maxIterations` is the user's, for Newton.
- **An accepted trial point is evaluated once**, with its Jacobian: the next
  iteration does not evaluate it again. LM and TrustRegion keep their linear
  algebra while they reject steps.
- **A diverged end point is no start** for the next strategy of a pipeline,
  which goes back to the best point.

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

Left off in *Solve*: with it on everywhere, the examples keep their
verdicts, but `CSL-0026` (a singular consistent block) moves to another
solution of its family. It is the remedy for a block whose equations have
terms of very different sizes, such as `1E9*x + 1E-6*y = 3E9` beside
`x - 1E-7*y = 2`, which *Solve* alone does not solve: the first attempt of
*Try Harder* has it on (§9.2).

---

## 5. Improvement plan of December 2026

### 5.1 Decision

Keep Newton as the first attempt of every block: it solves almost every
model with its guesses, in milliseconds. Then, in this order:

1. **Make "solved" trustworthy**, and the same in the CLI, the GUI, the
   parametric studies and the tests. A false success stops every fallback
   before it can run: no new algorithm fixes it.
2. **Measure the policies the user runs** (Solve, Try Harder) by the time
   to a verified answer, failed attempts included.
3. **Make failures cheap and bounded**: one deadline, real cancellation, no
   repeated work.
4. **Redesign Try Harder** as an escalation of the failing block only. A
   recovery method joins it when the benchmark shows verified wins nothing
   else gives, at an equal budget.
5. **Speed up large blocks** and the most expensive property models.
6. **Show fewer options**: strategies become attempts of Try Harder rather
   than knobs.

### 5.2 Status

Items are numbered by phase: M (measurement), V (verdict), B (bounded work),
T (Try Harder), P (performance), O (options), D (dynamic).

| Phase | Content | Status |
|-------|---------|--------|
| 0 | Measurement that can be trusted (§6) | done |
| 1 | One verdict (§7) | done |
| 2 | Bounded failures, no repeated work (§8) | done, except B6 and B8 |
| 3 | A smarter Try Harder (§9) | done; §9.5 lists what could join it |
| 4 | Large blocks, expensive properties (§10) | P1 and P2 done; P3, P4 open |
| 5 | Fewer options (§11) | done |
| — | Dynamic solver (§12) | done |

**What comes next**, by expected value: the starts for compositions and
humid air (§9.5), which the models still missed call for; B8; B6 on large
blocks without property calls.

---

## 6. Phase 0: measurement that can be trusted

**Verdict of a run** (used by every test, benchmark and surface): the
solver reports success; every value is finite; every original equation is
met, with the model's tables and configuration; in tests, the reference
values match. Production has no reference values: the physical checks of V6
stand in for them. Every other outcome is a failure, classified as
parse/structure, numerical failure, timeout or cancel, wrong root (equations
met, reference or physics not) or non-finite.

| # | Item | What was done |
|---|------|---------------|
| M0 | Matched baselines | Done differently: two builds are compared with each other on the same models (`tools/compare_policy_benchmark.py`), not with baselines of another CoolProp |
| M1 | False-success corpus | `[false-success]` (`tests/test_solver_verdicts.cpp`): the cases of §7 and §12 as fast tests that require *no* success |
| M2 | Policy benchmark | `[policy-benchmark]`: *Solve* and *Try Harder* through `CoolSolveRunner`, with and without guesses; verdict, time with the failures, work counters. CSV for a comparison cell by cell |
| M3 | Held-out set | `[library-heldout]`: the same on the models of the library. Try Harder is tuned on the examples; this set guards against tuning it to them |
| M4 | Gate the comprehensive test | `[examples-comprehensive]` fails on a mismatch or a violated equation; the known negatives are listed |
| M5 | Fix the measurement code | Atomic counters, warm-up counted once, failed property calls timed, counters taken before the evaluations of the debug report. ThreadSanitizer reports nothing on `[parallel]`, `[deadline]`, `[multistart]`, `[ladder]` and `[option-effects]` |
| M6 | Test option effects, not just parsing | `[option-effects]`: each key has a test that its value changes the solve, and a key without one fails the test |

`[solver-robustness]` (the matrix of single strategies) stays as a slow
diagnostic of the strategies: it counts what a strategy reports as solved,
right or wrong. The policies are measured by M2 and M3.

---

## 7. Phase 1: one verdict

| Case | Model | Before | Now |
|------|-------|--------|-----|
| A | `1 + 0.001*(x-1)^2 = 0.9995` (no real root) | solved at `x = 1`, a stall at residual 5e-4 | failure, also with both sides ×1000 |
| B1 | `y = x` ⏎ `1e-12*(y+x^2-1) = 0` | accepted at `x = y = 1` before the first step | 0.618034 |
| B2 | the same with `+1` (no real root) | accepted at 1 | failure |
| C | `x+y = 4` ⏎ `x-y = 2`, `maxIterations = 1` | `MaxIterations` with the exact solution | solved |
| D | `a = exp(1000)` | solved with `a = inf` | failure, with the variable and the cause |
| E | `humidair2` without guesses | solved at `T = 10000 °C` | *Solve* fails; *Try Harder* finds the physical root |
| F | `C = 1000` ⏎ `C = 1000` ⏎ `T = TO + 5` | solved with `TO = 1`, its default guess | failure that names `TO` and the equations that are too many |

| # | Item | What was done |
|---|------|---------------|
| V1 | One candidate record | A strategy returns the point its status and residual belong to; an iteration limit is declared after the last point is tested |
| V2 | Noise-floor acceptance instead of the relaxed tolerance | `isAtNoiseFloor` (`solver_common.h`), §1.3. `lsRelaxedTolerance` and `relativeTolerance` are retired |
| V3 | Tiny but decisive rows | `confirmConvergence`: a row that passes only by the weight of its neighbours is iterated on its own terms |
| V4 | Finite values at their source | Residual, Jacobian, explicit value and checked value |
| V5 | One final verdict for every surface | `verifySolution` in the runner; a failed point never seeds the next one of a study |
| V6 | Physical checks and wrong roots | `physical_bounds.cpp`. Warning W003 in *Solve*; in *Try Harder* such a root is only a fallback, kept when nothing better is found, and the outcome (V006) says so |
| V7 | Rank loss is a model diagnostic | Warning W004, with the variables that are not determined (`exchangers2`: any area `A` of a family solves it) |
| V8 | Structural singularity (case F) | A model with as many equations as unknowns, one of them redundant, left a variable without equation at its guess. `StructuralAnalyzer` refuses it (coarse Dulmage–Mendelsohn decomposition), and names the variables that no equation gives and the equations among which one is too many. Two library models have the mistake (§3.1) |

**Known limits.** The bounds of V6 do not follow a temperature through the
user's own procedures. V8 is structural: a redundancy that only the numbers
show is W004.

---

## 8. Phase 2: bounded failures, no repeated work

| # | Item | What was done |
|---|------|---------------|
| B1 | One absolute deadline and real cancellation | `SolverOptions::interruption`; statuses `Cancelled` and `TimedOut`; `timeoutSeconds` is the budget of a whole solve. An evaluation stops within one property call (`EvaluationGuard`): one Jacobian of a large block with a mixture takes more than 10 s, and `CSL-0324` spent 130 s of the 60 s of Try Harder. Only a single property call or factorisation may still overrun it |
| B2 | No sleeping monitor | The workers read the token and the stop flag themselves (50 ms saved per parallel block with the GUI's token) |
| B3 | Deduplicate the probes of Newton1D | One evaluation per distinct value |
| B4 | No repeated rejected steps; explicit budgets | §4.1 |
| B5 | One evaluation per result | §4.1 |
| B6 | **Open.** Residual-only evaluation without gradients | An evaluation without Jacobian still carries gradients of width `n` in an implicit block: 15.5, 135 and 436 µs per call for `n` = 64, 256 and 512, against 20.2, 201 and 1143 µs with the Jacobian. The input clamps of CoolProp and of the ammonia–water module read the gradients to tell the unknowns from the given values: that needs a flag per input first |
| B7 | No property derivative that cannot reach the Jacobian | Only the inputs that depend on an unknown are differentiated: −20 % CPU on the 14 slowest models |
| B8 | **Open.** A way back from an out-of-range quality | `1000000 = enthalpy(Water, x=q, P=200000)` has a zero derivative outside [0, 1]: the step loses its direction. Try a one-sided recovery derivative; final checks stay unclamped |
| B9 | Share block execution rules | Solved by removal: the symbolic reduction and the older multi-start, which had their own copies of the rules, are gone (§14) |

---

## 9. Phase 3: Try Harder

### 9.1 What was wrong

The former *Try Harder* re-solved every block with the heaviest settings,
also those that *Solve* had solved (slow, and able to move them to another
root); used one fixed chain of seven methods, replayed for each start; had
no time limit; and accepted relaxed stalls and wrong roots. It was reachable
from the GUI only.

### 9.2 The ladder

`Solver::solveBlockTryHarder` (`src/solver_ladder.cpp`). A block is first
solved exactly as *Solve* does. Only one that fails, or whose root has an
impossible value, goes on:

1. **Reformulated**: tearing and equation scaling, from the same guess
   (at most a quarter of the time).
2. **The attempts**, independent of each other, on `threads` threads, in
   this order:
   - pseudo-transient continuation from the guess (§9.4);
   - the new starts (§9.3), each with 25 iterations of Newton: a good start
     needs about ten, and a bad one does not hold up the next;
   - the same starts with Newton, PTC and TrustRegion in full;
   - the other methods of `deepSearchPipeline` from the guess.

| Property | How |
|----------|-----|
| **Never less than *Solve*** | The ladder starts from the result of *Solve*; a root found by *Solve* with an impossible value is given back when nothing better is found |
| **The same answer on every run** | The solution is that of the first attempt *in the order of the ladder* that succeeds, not of the first to finish: a success stops only the attempts after it. Any number of threads gives the same root, as long as time does not run out |
| **Bounded** | `timeoutSeconds`, or 60 s for all the ladders of a solve; an attempt takes at most a quarter of what is left |
| **No trivial root** | A root where a variable vanishes (all flows zero) or with an impossible value is a fallback only |
| **Says what worked** | Diagnostic V006: the attempt that solved the block, and the advice to keep the solution as guesses (*Update guesses*). The debug folder lists every attempt with its status and time |

The order was measured on the blocks of the library that *Solve* does not
solve. Choosing the order from a diagnosis of the failure (the table of the
original plan) was not needed: with short first passes, a wrong first choice
costs milliseconds.

### 9.3 Starting points

`src/solver_starts.cpp` spreads the thermodynamic states of a block over the
range of the known temperatures and pressures, with properties computed at
each state's own point. One state for the whole block
(`generateMultiStartCandidates`), the older idea, suits compressors, but
collapses the driving forces (`ΔT`, `Δh`, wet-bulb lift, pressure ratio)
that heat exchangers, towers and cycles need, and the Jacobian is singular
at the first step.

- States come from the **property calls** that share variables, not from the
  names of the variables.
- The remaining variables (flows, effectivenesses) follow from the equations
  that fix them once the states are known (`propagate`), then settle by a
  few damped steps (`settle`).
- No recipe for a class of models, and no reference value in the acceptance.

### 9.4 Pseudo-transient continuation

`src/solver_ptc.cpp`, strategy `PseudoTransient`: the steady state of
`V·dx/dτ = −F(x)`, by implicit Euler steps

```
(V/δ_k + J(x_k)) s_k = −F(x_k),     x_{k+1} = x_k + s_k
δ_{k+1} = δ_k · ‖F(x_{k−1})‖ / ‖F(x_k)‖        (switched evolution relaxation)
```

A small `δ` gives short, safe steps; as the residual falls, `δ` grows and
the iteration becomes Newton (Kelley & Keyes 1998). A step that fails (a
property call out of range, a large increase of the residual) is retried
with a smaller `δ`.

- Its **stationary points are the roots** of `F`; Levenberg–Marquardt can
  settle where `JᵀF = 0` with `F ≠ 0`.
- **`V` is the matched diagonal of `J`**: the assignment of largest product
  pairs each equation with a variable, so that `δ` has no unit and each
  equation relaxes its own variable. For a small `δ` this is the
  per-variable update of Partitioned, for a large `δ` Newton.
- It costs what Newton costs per iteration, and has no key.
- **Limit**: a root whose `V⁻¹J` has an eigenvalue of negative real part
  repels the flow. The steps then stay short and the method ends as stalled.

### 9.5 What could join the ladder

On the condition of the rule O5 (§11): verified wins nothing else gives, no
loss on the held-out set, at an equal budget.

- **Starts for compositions**: on the simplex of the fractions, iterated in
  log or logit variables.
- **Humid-air starts**: humidity ratios and relative humidities away from
  `ω → 1` with equal wet-bulb ends.
- **Pseudo-arclength continuation in Homotopy** (Keller 1977): passes the
  points where the path folds back in `t`.
- **Upstream causes**: a block can fail at every start because an upstream
  block took a wrong branch. The report could name the blocks that feed the
  failing one.

Two limits to know: a model that *Try Harder* solves in nearly 60 s (`CSL-0315`: 53 s) may not solve on a slower
machine (raise `timeoutSeconds`), and a parametric study does not show the warnings O001 of `coolsolve.conf`.

### 9.6 Done when

| Criterion | Result |
|-----------|--------|
| The named hard models solve without guesses, within the budget | yes, all nine: `piston_compressor`, `refrigeration_compressor`, `scroll_compressor`, `cooling_tower`, `cooling_tower2`, `internal_combustion_engine`, `orc_co2`, `humidair2`, `chemical_equilibrium_octane`; also `orc_extraction` and `heat_pump_MSTh_SB_R10`, which nothing solved before |
| The held-out set loses no model, no model moves to another root | two of 352 move to another root without guesses (`CSL-0112`, `CSL-0272:coolsolve`), 39 are gained; none is lost with guesses but the two that V8 refuses (§3.1) |
| *Solve* unchanged on every verified model | yes, but for the two that V8 refuses |
| The CLI and the GUI give the same outcome | one runner, one verdict; `--try-harder` |

---

## 10. Phase 4: large blocks and expensive properties

| # | Item | Status |
|---|------|--------|
| P1 | Sparse factorisation of large blocks | Done (`solveSparse`, `src/solver_linear.cpp`): Eigen `SparseLU` from 200 unknowns on, below 5 % of non-zeros, with one step of refinement; the pivoted QR takes over when the backward error or the growth of the solution is too large. `CSL-0326` (one block of 3599 unknowns): 50–60 s → 3 s. The Jacobian itself is still stored dense |
| P2 | Ammonia–water models | Done (`src/evaluator_nh3h2o.cpp`): each thread keeps its last 64 solved states, matched on exact inputs; `cp` and the expansion coefficient no longer solve the flash twice. −46 % CPU on the 10 models of the library |
| P3 | **Open.** `O(n²)` triangular solve for the Broyden mode of TrustRegion (§4.6) | Only if a profile shows time there; it gives up rank-revealing pivoting |
| P4 | **Open.** Dynamic column scaling in Newton and LM | `diag ← max(diag, ‖J[:,j]‖)`, already in TrustRegion. Without a new key: the behaviour of `enableScaling` if the benchmark shows a gain and no loss, otherwise dropped |

---

## 11. Phase 5: fewer options

The user should need no key to solve a model: *Solve*, then *Try Harder*,
then *Update guesses*.

| # | Item | What was done |
|---|------|---------------|
| O1 | Three tiers | **User** (Config tab and first part of `examples/coolsolve.conf`): tolerance, iterations, time, threads, CoolProp, `INTEGRAL`, LaTeX. **Expert** (a collapsed group): which methods run. **Developer** (the file only): the parameters of one method. The 74 keys are 65: 21 User, 6 Expert, 38 Developer |
| O2 | One `threads` key | For all parallel work; `multiStartNumCores` is accepted as its former name |
| O3 | Retired keys | Accepted, without effect, with a warning (code O001) that says what decides instead: `relativeTolerance`, `lsRelaxedTolerance`, `deepSearchPipelineMode`, `tearingInnerIterations`, `multiStartEnabled`, `multiStartMaxRestarts`, `trEta`, `enableSymbolicReduction`, `debugReductionPath` |
| O4 | One description of every key | The table of `src/option_keys.cpp`: name, tier, field, valid values. The sample file, the Config tab and the tests are checked against it |
| O5 | A rule for new options | contributing §5.2 |

---

## 12. Dynamic solver items

See [Dynamic Solving](integral_table.md). Each is a case of the
false-success corpus.

| # | Item | What was done |
|---|------|---------------|
| D1 | No non-finite or invented values in a march | An initial value is an equation of the model like the others (`__int_base_<k>`): it may call functions, and an undefined one is an error. A state, a rate or an iterated variable that is not finite ends the march with its time, variable and cause. A `CALL ERROR` that only a trial point of RK45 or BDF meets shortens the step, as a point without solution does; at the initial point, at a row, or with a fixed step it ends the march |
| D2 | A failed output row is never published | The error ends the march, with its time |
| D3 | The minimum step is tried before giving up | RK45 and BDF; a step at the minimum that is rejected ends the march and says why |
| D4 | Count the actual work | Algebraic solves of the steps, of the Jacobians and of the rows are counted apart, and a point already solved is not solved again: six solves per step of RK45, four of RK4 |
| D5 | Outputs at the rows only | Explicit variables that no rate reads are solved at the rows of the table, not at every stage |

**A deliberate deviation from the plan**: D1 asked for finite *outputs* too.
An efficiency `W/Q` is 0/0 at the start of many valid models, and no rate
reads it: its cell stays empty, with the warning I003. The last row, the
solution of the model, must be finite.

---

## 13. How to land a change

- **One branch per item.** A change of the core (solver, evaluator,
  structural analysis) is not merged before the maintainer's review. Its
  note lists the files touched (core or module-internal), what guarantees
  that other models are unaffected, and the baselines before and after.
- **Every change**: `./coolsolve_tests` (with the false-success corpus),
  `[examples-comprehensive]`, and the targeted tests of the item, negative
  cases included (contributing §2.3).
- **Numerical changes**: the policy benchmark (M2) and the held-out set (M3)
  in A/B, compared cell by cell for both policies, with and without guesses;
  every lost cell is reproduced and attributed with an on/off toggle of the
  change before a decision. Compare serial and parallel runs.
- **Read the noise.** A model solved by a long path (hundreds of iterations)
  can change verdict with any change of the last digit of a derivative, and
  one solved near the 60 s of Try Harder with the load of the machine.
  Repeat such a cell alone before drawing a conclusion.
- **Speed changes**: work counts first, then paired Release medians. An early
  wrong answer, a dropped model or a different root is never a speedup.
- **Tolerances**: a solver's convergence criterion is never relaxed to pass
  a test; comparison tolerances (reference values, EES results) are another
  matter and are named as such.
- **Documentation**: this page (the item's status, the measured results),
  `examples/coolsolve.conf` and the GUI for any key (§11), the README when a
  policy changes.

---

## 14. Not recommended

| Improvement | Why skip |
|-------------|----------|
| **Symbolic block reduction** (removed) | It took out of a block what the model gives, and a strongly connected block has nothing of the kind. It reduced a block of 4 models of the library, always through an output of a `CALL` that another equation fixes. The decomposition now does that itself, for every model (§1.1), and goes further: the block of 644 unknowns of `orc_solar_complex` has 587, against 629 with the reduction. None of the 476 blocks of the examples and the library was left to reduce |
| **Loosening the global tolerance** | A `1e-6` run did not raise the number of verified passes without guesses, and the solver criterion stays strict (§13) |
| **Tuning Newton to reproduce one point of a family** | `exchangers2` is a model with dependent equations: fix the model, report the rank loss (V7) |
| **Clamping arbitrary variables to physical ranges** | Hides wrong roots instead of rejecting them |
| **Name-based recipes for the starts** | Overfit to the naming of the examples (§9.3) |
| **Judging each analytical derivative on its own** | When finite differences contradict one derivative of a property call, the other one is suspect too: keeping it lost a model (`CSL-0222`) |
| **Anderson acceleration or Picard as a default** | No Jacobian: slower than Newton when Newton works |
| **Nonlinear preconditioning (residual weighting)** | Variable and equation scaling address the same problem |
| **Better initial guess via a simplified model** | Requires model-specific knowledge. Try Harder's starts and *Update guesses* cover the generic case; the manual workflow is in [Debugging Models](debugging_models.md) |
| **Compiled block evaluation** | A flat list of operations on doubles touches only the walk of the AST (§4.7): at most about 2.7× where that walk dominates |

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

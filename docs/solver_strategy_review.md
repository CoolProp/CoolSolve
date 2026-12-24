# Review guide: the solver strategy on branch `feat/solver-strategy`

**Status: pushed, not merged.** The branch does the improvement plan of the [Solver Roadmap](solver_roadmap.md) (§5: phases 0 to 3
and 5, half of phase 4, the dynamic items). It changes the core of the solver, so it is **not** to be merged into `main` before the
maintainer has reviewed §2 and §3 (roadmap §13). The roadmap says what each item does; this page says what to look at.
Remove it once the branch is merged.

## 1. Before and after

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

(1) `CSL-0137` and `CSL-0260` are refused: they have a variable without equation (V8, §7).

Same machine, five models at a time, `main` @ `43c6fcb` against the branch: `[policy-benchmark]` and `[library-heldout]`. *Verified*
means that every equation is met **and** the values are the reference ones. `CSL-0326`, one block of 3599 unknowns, is not in the
library set: 50 to 60 s before, 3 s now.

## 2. What can change the result of a user's model

| Change | Who sees it |
|---|---|
| A stalled iteration is a solution only at the measured rounding noise of its equations (it was: residual below 1e-2) | A model that stopped short of a solution now goes on, or fails. With its guesses, no model of the examples or the library is lost |
| A variable that no equation determines is an error, although the numbers of equations and unknowns agree | **Two library models no longer solve, and need a correction** (§4) |
| An infinite or undefined value is an error where it appears | `a = exp(1000)` |
| In a dynamic model, an undefined initial value or a row that cannot be solved ends the run | They were replaced by 0, or by the previous row |
| `timeoutSeconds` is the time of the whole solve | It was per block and per method: a value set for the old meaning may be too short |
| *Try Harder* tries other starting points | It can find another root than before (§4). No model that *Solve* solves moved |
| `multiStartMode = always` is *Try Harder* on the blocks that fail | It replaces the older multi-start |
| Nine keys of `coolsolve.conf` are retired, with the warning `O001` | Their lines are ignored; the solve goes on |

`tolerance`, 1e-9, is what it was. No acceptance is looser than before.

## 3. The files, by how much review they need

**Core, every model runs it:**

| File | What to look at |
|---|---|
| `src/solver_newton.cpp`, `solver_trust_region.cpp`, `solver_lm.cpp`, `solver_newton1d.cpp` | The acceptance of a point: `tolerance`, or `isAtNoiseFloor` (`solver_common.h`) on a stall. A full step is evaluated with its Jacobian, which saves one evaluation per iteration |
| `src/solver.cpp` | `confirmConvergence` (an equation of tiny terms), `solveSystemBlock`, `solveBlocks`; 1951 lines touched, most of them removed |
| `src/structural_analysis.cpp` | `singularityMessage`; an output of a `CALL` that another equation fixes stays out of the block |
| `src/evaluator.cpp` | Only the inputs that depend on an unknown are differentiated; `EvaluationGuard` (the time limit and *Stop* inside an evaluation) |
| `src/solver_linear.cpp` | From 200 unknowns on, below 5 % of non-zeros: sparse factorisation, checked by its backward error, the dense one otherwise |
| `src/runner.cpp`, `src/solution_checker.cpp` | `verifySolution`, the only verdict for the command line, the GUI and the studies |
| `src/option_keys.cpp` | The table of the keys: names, tiers, accepted values |

**Reached only when *Solve* has failed and *Try Harder* is asked for:** `src/solver_ladder.cpp`, `solver_starts.cpp`, `solver_ptc.cpp`.
`src/physical_bounds.cpp` also gives the warning `W003` after a solve; it never limits an iterate.

**Reached by some models only:** `src/integral/` (dynamic models), `src/evaluator_nh3h2o.cpp` (ammonia–water).

**Removed:** the symbolic block reduction (`solver_symbolic.cpp`) and the older multi-start. The message of `fdc59a8` says that the
reduction "could reduce no block": this is true since `bf06bec` only. Before it, the reduction worked on 4 models of the library
(`hx_fem_evaporator`, `orc_solar_complex`, `heat_pump_vitocal_300g`, `investment_npv_irr`), always through an output of a `CALL`; the
decomposition now does this for every model, and goes further (587 unknowns for `orc_solar_complex`, 629 with the reduction).

## 4. The models that move

**Refused, to correct in the library.** Both have as many equations as unknowns, but one is missing and another is too many; their
reference values are the guesses of their `.initials`.

- `CSL-0137` (`hx_lmtd_ua`): nothing determines `h_h_ex_1`, `M_dot_c_1` and `Q_dot_1` of case 1 (one equation is missing), and case 2
  has one too many. With the guess `UA_1 = 500` the model gave `UA_1 = 500`.
- `CSL-0260` (`scroll_compressor_reed_valve`): `t_sat_ex_cp = t_sat_su_cd` repeats what the two pressures already say, and the
  compressor lacks an equation. With guesses 5 % higher, 107 of its 162 values change.

**Without guesses, *Try Harder* finds another root than `main`** for `CSL-0112` (the root that *Solve* finds, on `main` too) and
`CSL-0272:coolsolve` (`cp_g_67`: a temperature below 0 K inside a procedure, where `W003` does not look). With their guesses both are
unchanged.

**The robustness matrix** (`examples/solver_robustness_report.md`, one method at a time) has 12 cells less and 5 more among those of
both versions:

| Cells lost | Why |
|---|---|
| `cooling_coil` (2) and `orc_extraction` (4) without guesses | `main` called them solved with wrong values: a thermal resistance of 1e15, an equation not met |
| Levenberg–Marquardt alone, with guesses: `exchangers3`, `heat_pump_MSTh_SB_R10`, `orc_extraction` | Stalls above the rounding noise |
| KINSOL fixed point alone: `piston_compressor`, `refrigeration_compressor` | Accepted by `relativeTolerance` (retired), before `tolerance` was met |
| `humidair2`, TrustRegion with Broyden updates | It fails on `main` too when run again |

## 5. What was checked

- `./coolsolve_tests` and `[examples-comprehensive]`; the API and browser tests of the GUI; ThreadSanitizer on the parallel tests.
- 437 models of the examples and the library through the command line, with their guesses, `main` against the branch: the same values.
  What differs is residuals of balances at the rounding level, and one pump power of 1.7 W that moves by 1e-4 W, within the tolerance
  (`heat_pump_nh3_two_stage_flooded`). The two models of §4 are refused; `nh3h2o_absorption_two_stage` failed and now solves.
- The robustness matrix, once.
- **Not checked**: Windows and macOS builds, and the GUI on a real exercise with students.

## 6. Known limits

- `1E9*x + 1E-6*y = 3E9` with `x - 1E-7*y = 2` needs `enableEquationScaling`, or *Try Harder*.
- A model that *Try Harder* solves in nearly 60 s (`CSL-0315`: 53 s) may not solve on a slower machine: raise `timeoutSeconds`.
- A parametric study does not show the warnings `O001` of `coolsolve.conf`.
- Open items of the plan: B6, B8, P3, P4, and the starts for compositions and humid air (§9.5).

## 7. How to check it yourself

```bash
git checkout feat/solver-strategy && cd build && cmake .. && make -j && ./coolsolve_tests
```

```bash
./coolsolve_tests "[examples-comprehensive]"
```

```bash
./coolsolve --try-harder ../examples/orc_extraction.eescode
```

# CoolSolve Solver Robustness Report

**Generated:** Thu Dec 24 19:58:15 2026

Total example files tested: 49

**Legend:** OK = converged, PARSE = parse error, ANALYSIS = structural analysis error.  
Failure cells show: `ErrorCategory blkN |F|=residual` where N is the failed block size.

## Summary: Solve Success Rate by Configuration

| # | Configuration | Initials | Tearing | Solved | Total | Rate | Avg time (s) |
|---:|---|:---:|:---:|---:|---:|---:|---:|
| 1 | Default pipeline (with initials) | Yes | No | 44 | 45 | 97.8% | 0.018 |
| 2 | Newton only (with initials) | Yes | No | 43 | 45 | 95.6% | 0.002 |
| 3 | TrustRegion only (with initials) | Yes | No | 42 | 45 | 93.3% | 0.002 |
| 4 | TrustRegion + Hybrd K=5 (with initials) | Yes | No | 42 | 45 | 93.3% | 0.002 |
| 5 | LevenbergMarquardt only (with initials) | Yes | No | 35 | 45 | 77.8% | 0.113 |
| 6 | BisectionND only (with initials) | Yes | No | 20 | 45 | 44.4% | 0.001 |
| 7 | Homotopy only (with initials) | Yes | No | 43 | 45 | 95.6% | 0.021 |
| 8 | Partitioned only (with initials) | Yes | No | 17 | 45 | 37.8% | 0.010 |
| 9 | Default + Tearing (with initials) | Yes | Yes | 44 | 45 | 97.8% | 0.008 |
| 10 | Default + EquationScaling (with initials) | Yes | No | 44 | 45 | 97.8% | 0.006 |
| 11 | Default pipeline (NO initials) | No | No | 35 | 45 | 77.8% | 0.244 |
| 12 | Newton only (NO initials) | No | No | 31 | 45 | 68.9% | 0.003 |
| 13 | TrustRegion only (NO initials) | No | No | 25 | 45 | 55.6% | 0.001 |
| 14 | TrustRegion + Hybrd K=5 (NO initials) | No | No | 25 | 45 | 55.6% | 0.001 |
| 15 | LevenbergMarquardt only (NO initials) | No | No | 22 | 45 | 48.9% | 0.002 |
| 16 | BisectionND only (NO initials) | No | No | 16 | 45 | 35.6% | 0.000 |
| 17 | Homotopy only (NO initials) | No | No | 31 | 45 | 68.9% | 0.066 |
| 18 | Partitioned only (NO initials) | No | No | 14 | 45 | 31.1% | 0.011 |
| 19 | Default + Tearing (NO initials) | No | Yes | 35 | 45 | 77.8% | 0.250 |
| 20 | Default + EquationScaling (NO initials) | No | No | 34 | 45 | 75.6% | 0.040 |
| 21 | Try Harder (with initials) | Yes | No | 44 | 45 | 97.8% | 0.004 |
| 22 | Try Harder (NO initials) | No | No | 41 | 45 | 91.1% | 0.239 |
| 23 | KINSOL linesearch (with initials) | Yes | No | 40 | 45 | 88.9% | 0.003 |
| 24 | KINSOL picard (with initials) | Yes | No | 19 | 45 | 42.2% | 0.001 |
| 25 | KINSOL fp/Anderson (with initials) | Yes | No | 32 | 45 | 71.1% | 0.001 |
| 26 | KINSOL linesearch (NO initials) | No | No | 26 | 45 | 57.8% | 0.001 |
| 27 | KINSOL picard (NO initials) | No | No | 12 | 45 | 26.7% | 0.000 |
| 28 | KINSOL fp/Anderson (NO initials) | No | No | 23 | 45 | 51.1% | 0.000 |

## Detailed Results: With Initials

| File | Nwt+TR+LM+BisectionND+Homotopy+Part | Nwt | TR | TR | LM | BisectionND | Homotopy | Part | Nwt+TR+LM+BisectionND+Homotopy+Part+Tear | Nwt+TR+LM+BisectionND+Homotopy+Part+EqScale | Try Harder | Kin(LS) | Kin(Pic) | Kin(FP) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| advanced_features.eescode | **OK** (0.48s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 |F|=3e+90 | **OK** (0.00s) |
| air_screw_compressor.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk13 |F|=0.1 | Other blk13 | **OK** (0.38s) | Max iterations blk13 |F|=2e+10 | **OK** (0.01s) | **OK** (0.00s) | **OK** (0.01s) | **OK** (0.01s) | Diverged blk13 |F|=inf | Diverged blk13 |F|=inf |
| air_screw_compressor_simple.eescode | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Max iterations blk13 |F|=0.4 | Other blk13 | **OK** (0.32s) | Max iterations blk13 |F|=6e+08 | **OK** (0.03s) | **OK** (0.01s) | **OK** (0.01s) | Other blk13 |F|=238148.1 | Diverged blk13 |F|=inf | Diverged blk13 |F|=inf |
| boiler_cpbar.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| boiler_cpbar2.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| building_rc_network.eescode | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS |
| chem_equil_dissociation.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk14 | **OK** (0.00s) | Max iterations blk14 |F|=1.0 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk14 |F|=7e+148 | **OK** (0.00s) |
| chemical_equilibrium_octane.eescode | **OK** (0.00s) | **OK** (0.00s) | Max iterations blk11 |F|=0.0 | Max iterations blk11 |F|=0.0 | Other blk11 |F|=0.0 | Other blk11 | **OK** (0.02s) | Max iterations blk11 |F|=2e+08 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk11 |F|=0.0 | Diverged blk11 |F|=inf | Diverged blk11 |
| compressor_refrigeration_simple.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| condenser_3zones.eescode | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.07s) | Other blk62 | **OK** (0.01s) | Max iterations blk62 |F|=3335.5 | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.03s) | Diverged blk62 |F|=inf | Diverged blk62 |F|=inf |
| condenser_wet.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 |F|=0.1 | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk2 |F|=inf | **OK** (0.00s) |
| cooling_coil.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk12 | **OK** (0.01s) | **OK** (0.00s) | **OK** (0.01s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| cooling_tower.eescode | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (3.25s) | Other blk11 | **OK** (0.03s) | Max iterations blk11 |F|=27486.9 | **OK** (0.02s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.02s) | Diverged blk11 | Diverged blk11 |
| cooling_tower2.eescode | **OK** (0.17s) | Singular Jacobian blk11 |F|=2e+07 | Max iterations blk11 |F|=2e+07 | Max iterations blk11 |F|=2e+07 | Singular Jacobian blk11 |F|=2e+07 | Other blk11 | Other blk11 |F|=2e+07 | **OK** (0.15s) | **OK** (0.18s) | **OK** (0.17s) | **OK** (0.06s) | Singular Jacobian blk11 |F|=2e+07 | Diverged blk11 | Diverged blk11 |
| cpbar.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk5 |F|=5e+08 | **OK** (0.00s) | Max iterations blk5 |F|=5e+08 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk5 |F|=inf | **OK** (0.00s) |
| engine_weibe_cycle.eescode | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS |
| evaporator.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk2 |F|=inf | **OK** (0.00s) |
| exchangers1.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| exchangers2.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk4 |F|=355.6 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Singular Jacobian blk4 |F|=0.0 | Diverged blk4 |F|=inf | **OK** (0.00s) |
| exchangers3.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk3 |F|=0.0 | Other blk3 |F|=123803.1 | **OK** (0.00s) | Other blk3 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk3 |F|=inf | **OK** (0.00s) |
| heat_pump_MSTh_SB_R10.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk39 |F|=0.0 | Other blk39 | **OK** (0.01s) | Max iterations blk39 |F|=2e+158 | **OK** (0.01s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk39 |F|=inf | Diverged blk39 |F|=inf |
| humidair1.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| humidair2.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.03s) | Other blk5 |F|=2.0 | **OK** (0.01s) | Max iterations blk5 |F|=1e+09 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk5 |F|=inf | **OK** (0.00s) |
| ice_storage_tank.eescode | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS |
| if_then_else_function.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 |F|=3e+88 | **OK** (0.00s) |
| include_functions.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk3 | **OK** (0.00s) | Other blk3 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk3 |F|=5e+94 | **OK** (0.00s) |
| include_functions_lib.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| integral_decay.eescode | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS |
| internal_combustion_engine.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| internal_combustion_engine_cpbar.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk9 | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| lookup_demo.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| orc_co2.eescode | **OK** (0.02s) | **OK** (0.00s) | **OK** (0.01s) | **OK** (0.00s) | **OK** (0.01s) | Other blk28 | **OK** (0.01s) | Max iterations blk28 |F|=148224.1 | **OK** (0.01s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.01s) | Diverged blk28 |F|=inf | Diverged blk28 |F|=inf |
| orc_extraction.eescode | **OK** (0.01s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk21 |F|=0.0 | Other blk21 | **OK** (0.01s) | Max iterations blk21 |F|=4e+33 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk21 |F|=inf | Diverged blk21 |F|=inf |
| orc_r245fa.eescode | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.56s) | Other blk8 |F|=904.1 | **OK** (0.01s) | Other blk2 | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Diverged blk8 |F|=inf | Other blk8 |F|=3e+102 |
| orc_simple.eescode | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Other blk7 |F|=0.0 | **OK** (0.01s) | Other blk2 | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Diverged blk7 | **OK** (0.01s) |
| piston_compressor.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| pressuredrop.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| rankine1.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| rankine2.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk4 |F|=8e+06 | **OK** (0.00s) | Max iterations blk4 |F|=1e+19 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk4 |F|=inf | **OK** (0.00s) |
| refrigeration1.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| refrigeration2.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| refrigeration3.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| refrigeration_compressor.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| scroll_compressor.eescode | **OK** (0.02s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Other blk34 |F|=0.0 | Other blk34 | **OK** (0.02s) | Max iterations blk34 |F|=inf | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Diverged blk34 |F|=inf | Diverged blk34 |
| simple_centrifugal_compressor.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| turbocompressor.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk9 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| turbocompressor_interpolate.eescode | Other blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Other blk1 | Other blk1 | Other blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 |
| water_libr.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk3 |F|=1.0 | **OK** (0.00s) | Other blk3 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk3 |F|=inf | **OK** (0.00s) |
| zorlu_heat_pump.eescode | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Other blk61 | **OK** (0.01s) | Max iterations blk61 |F|=0.0 | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Diverged blk61 |F|=inf | Diverged blk61 |F|=inf |

## Detailed Results: Without Initials

| File | Nwt+TR+LM+BisectionND+Homotopy+Part | Nwt | TR | TR | LM | BisectionND | Homotopy | Part | Nwt+TR+LM+BisectionND+Homotopy+Part+Tear | Nwt+TR+LM+BisectionND+Homotopy+Part+EqScale | Try Harder | Kin(LS) | Kin(Pic) | Kin(FP) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| advanced_features.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 |F|=3e+90 | **OK** (0.00s) |
| air_screw_compressor.eescode | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Max iterations blk13 |F|=0.5 | Other blk13 | Other blk13 |F|=423051.6 | Max iterations blk13 |F|=1e+12 | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.01s) | Other blk13 |F|=4079.8 | Diverged blk13 |F|=inf | Diverged blk13 |F|=inf |
| air_screw_compressor_simple.eescode | **OK** (0.01s) | **OK** (0.01s) | **OK** (0.00s) | **OK** (0.01s) | Max iterations blk13 |F|=0.4 | Other blk13 | **OK** (0.35s) | Max iterations blk13 |F|=6e+08 | **OK** (0.02s) | **OK** (0.01s) | **OK** (0.01s) | Other blk13 |F|=238148.1 | Diverged blk13 |F|=inf | Diverged blk13 |F|=inf |
| boiler_cpbar.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| boiler_cpbar2.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| building_rc_network.eescode | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS |
| chem_equil_dissociation.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk14 | **OK** (0.00s) | Max iterations blk14 |F|=1.0 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk14 |F|=7e+148 | **OK** (0.00s) |
| chemical_equilibrium_octane.eescode | **OK** (0.03s) | Max iterations blk11 |F|=106.7 | **OK** (0.00s) | **OK** (0.00s) | Other blk11 |F|=0.0 | Other blk11 | Other blk11 |F|=232.3 | Max iterations blk11 |F|=2e+08 | **OK** (0.03s) | **OK** (0.03s) | **OK** (0.03s) | Other blk11 |F|=106.4 | Diverged blk11 | Diverged blk11 |
| compressor_refrigeration_simple.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| condenser_3zones.eescode | **OK** (0.04s) | **OK** (0.04s) | Other blk62 |F|=19822.1 | Max iterations blk62 |F|=19795.3 | Max iterations blk62 |F|=948.1 | Other blk62 | **OK** (0.99s) | Max iterations blk62 |F|=1e+07 | **OK** (0.04s) | **OK** (1.06s) | **OK** (0.04s) | Singular Jacobian blk62 |F|=254477.7 | Diverged blk62 |F|=inf | Diverged blk62 |F|=inf |
| condenser_wet.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 |F|=0.1 | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk2 |F|=inf | **OK** (0.00s) |
| cooling_coil.eescode | Max iterations blk1 |F|=6e+14 | Line search failed blk12 |F|=723.3 | Max iterations blk12 |F|=0.8 | Max iterations blk12 |F|=1.7 | Max iterations blk12 |F|=56.4 | Other blk12 | CoolProp error blk1 |F|=6e+14 | Max iterations blk12 |F|=4e+08 | Max iterations blk1 |F|=6e+14 | Timeout blk12 |F|=469.1 | Line search failed blk1 |F|=6e+14 | Other blk12 |F|=413.8 | Diverged blk12 |F|=inf | Other blk12 |F|=6e+14 |
| cooling_tower.eescode | Max iterations blk11 |F|=8e+18 | Singular Jacobian blk11 |F|=2e+07 | Max iterations blk11 |F|=2e+07 | Max iterations blk11 |F|=2e+07 | Singular Jacobian blk11 |F|=2e+07 | Other blk11 | Other blk11 |F|=2e+07 | Max iterations blk11 |F|=8e+18 | Max iterations blk11 |F|=8e+18 | Max iterations blk11 |F|=8e+18 | **OK** (0.11s) | Singular Jacobian blk11 |F|=2e+07 | Diverged blk11 | Diverged blk11 |
| cooling_tower2.eescode | **OK** (0.17s) | Singular Jacobian blk11 |F|=2e+07 | Max iterations blk11 |F|=2e+07 | Max iterations blk11 |F|=2e+07 | Singular Jacobian blk11 |F|=2e+07 | Other blk11 | Other blk11 |F|=2e+07 | **OK** (0.15s) | **OK** (0.18s) | **OK** (0.18s) | **OK** (0.06s) | Singular Jacobian blk11 |F|=2e+07 | Diverged blk11 | Diverged blk11 |
| cpbar.eescode | **OK** (0.00s) | **OK** (0.00s) | Max iterations blk5 |F|=2e+08 | Max iterations blk5 |F|=2e+08 | **OK** (0.00s) | Other blk5 |F|=2e+08 | **OK** (0.00s) | Max iterations blk5 |F|=2e+08 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk5 |F|=4e+97 | **OK** (0.00s) |
| engine_weibe_cycle.eescode | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS |
| evaporator.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk2 |F|=inf | **OK** (0.00s) |
| exchangers1.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| exchangers2.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk4 |F|=4e+12 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.01s) | **OK** (0.00s) | Singular Jacobian blk4 |F|=272048.6 | Diverged blk4 |F|=inf | **OK** (0.00s) |
| exchangers3.eescode | **OK** (0.00s) | **OK** (0.00s) | Max iterations blk3 |F|=10003.6 | Max iterations blk3 |F|=5643.2 | Max iterations blk3 |F|=5968.2 | Other blk3 |F|=4e+09 | **OK** (0.00s) | Other blk3 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk3 |F|=inf | **OK** (0.00s) |
| heat_pump_MSTh_SB_R10.eescode | **OK** (8.21s) | Max iterations blk39 |F|=807929.5 | Max iterations blk39 |F|=48338.8 | Max iterations blk39 |F|=86339.5 | Max iterations blk39 |F|=1670.8 | Other blk39 | Other blk39 |F|=3e+06 | Max iterations blk39 |F|=3e+82 | **OK** (8.30s) | Max iterations blk39 |F|=1e+08 | **OK** (1.69s) | Other blk39 |F|=807900.5 | Diverged blk39 |F|=inf | Diverged blk39 |F|=inf |
| humidair1.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| humidair2.eescode | **OK** (0.00s) | **OK** (0.00s) | Max iterations blk5 |F|=487.4 | Max iterations blk5 |F|=0.0 | Max iterations blk5 |F|=0.0 | Other blk5 |F|=9930.0 | **OK** (0.02s) | Max iterations blk5 |F|=7e+09 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.05s) | **OK** (0.00s) | Diverged blk5 |F|=inf | Other blk5 |F|=11867.6 |
| ice_storage_tank.eescode | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS |
| if_then_else_function.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk2 |F|=3e+88 | **OK** (0.00s) |
| include_functions.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk3 | **OK** (0.00s) | Other blk3 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk3 |F|=5e+94 | **OK** (0.00s) |
| include_functions_lib.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| integral_decay.eescode | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS | ANALYSIS |
| internal_combustion_engine.eescode | **OK** (0.04s) | Singular Jacobian blk5 |F|=399999.0 | Max iterations blk5 |F|=399999.0 | Max iterations blk5 |F|=399999.0 | Singular Jacobian blk5 |F|=399999.0 | Other blk5 |F|=1130.1 | Other blk5 |F|=399999.0 | Other blk2 | **OK** (0.00s) | **OK** (0.04s) | **OK** (0.00s) | Singular Jacobian blk5 |F|=399999.0 | Diverged blk2 |F|=inf | Diverged blk5 |F|=inf |
| internal_combustion_engine_cpbar.eescode | Max iterations blk7 |F|=0.3 | Max iterations blk7 |F|=2083.4 | Max iterations blk7 |F|=2083.2 | Max iterations blk7 |F|=2083.2 | Other blk7 |F|=0.3 | Other blk7 |F|=2078.4 | Other blk7 |F|=780972.9 | Max iterations blk7 |F|=2e+08 | Max iterations blk7 |F|=0.3 | Max iterations blk7 |F|=2e+07 | Max iterations blk7 |F|=2083.4 | Other blk7 |F|=2083.4 | Diverged blk7 |F|=inf | Other blk7 |F|=0.0 |
| lookup_demo.eescode | Other blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Other blk1 | Other blk1 | Other blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 |
| orc_co2.eescode | Max iterations blk28 |F|=3e+16 | Singular Jacobian blk28 |F|=491599.2 | Max iterations blk28 |F|=491599.2 | Max iterations blk28 |F|=491599.2 | Singular Jacobian blk28 |F|=491599.2 | Other blk28 | Other blk28 |F|=491599.2 | Max iterations blk28 |F|=3e+16 | Max iterations blk28 |F|=3e+16 | Max iterations blk28 |F|=3e+16 | **OK** (2.11s) | Singular Jacobian blk28 |F|=491599.2 | Diverged blk28 | Diverged blk28 |
| orc_extraction.eescode | Line search failed blk21 |F|=1e+70 | Singular Jacobian blk21 |F|=inf | Max iterations blk21 |F|=inf | Max iterations blk21 |F|=inf | Singular Jacobian blk21 |F|=inf | Other blk21 | Other blk21 |F|=inf | Max iterations blk21 |F|=1e+100 | Line search failed blk21 |F|=1e+70 | Line search failed blk21 |F|=1e+70 | **OK** (0.36s) | Singular Jacobian blk21 |F|=inf | Diverged blk21 |F|=inf | Diverged blk21 |F|=inf |
| orc_r245fa.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.01s) | Max iterations blk12 |F|=63048.2 | Max iterations blk6 |F|=5.1 | Other blk8 |F|=1930.2 | **OK** (0.05s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk8 |F|=inf | Other blk6 |F|=177624.6 |
| orc_simple.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk6 |F|=1.8 | Other blk8 |F|=3417.9 | **OK** (0.39s) | Other blk2 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk8 | Other blk6 |F|=213.9 |
| piston_compressor.eescode | Max iterations blk4 |F|=0.6 | Line search failed blk4 |F|=0.3 | Other blk4 |F|=0.3 | Other blk4 |F|=0.3 | Max iterations blk4 |F|=0.3 | Other blk4 |F|=0.3 | **OK** (0.00s) | Max iterations blk4 |F|=0.6 | Max iterations blk4 |F|=0.6 | Max iterations blk4 |F|=0.6 | **OK** (0.00s) | Singular Jacobian blk4 |F|=0.9 | Other blk4 |F|=5e+92 | Other blk4 |F|=0.6 |
| pressuredrop.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| rankine1.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| rankine2.eescode | **OK** (0.00s) | **OK** (0.00s) | Max iterations blk4 |F|=6e+07 | Max iterations blk4 |F|=6e+07 | **OK** (0.00s) | Other blk4 |F|=6e+07 | **OK** (0.00s) | Max iterations blk4 |F|=7e+19 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk4 |F|=inf | **OK** (0.00s) |
| refrigeration1.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| refrigeration2.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| refrigeration3.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| refrigeration_compressor.eescode | Max iterations blk4 |F|=0.2 | Max iterations blk4 |F|=0.0 | Other blk4 |F|=0.0 | **OK** (0.00s) | Max iterations blk4 |F|=0.0 | Other blk2 |F|=310.0 | **OK** (0.00s) | Other blk2 | Max iterations blk4 |F|=0.2 | Max iterations blk4 |F|=0.2 | **OK** (0.00s) | Singular Jacobian blk4 |F|=0.9 | Diverged blk2 |F|=inf | Other blk4 |F|=0.2 |
| scroll_compressor.eescode | Max iterations blk34 |F|=1e+08 | Line search failed blk34 |F|=2e+06 | Max iterations blk34 |F|=353.1 | Max iterations blk34 |F|=303658.3 | Max iterations blk34 |F|=10221.4 | Other blk34 | Other blk34 |F|=4e+07 | Max iterations blk34 |F|=inf | Max iterations blk34 |F|=1e+08 | Max iterations blk34 |F|=613528.8 | **OK** (5.27s) | Singular Jacobian blk34 |F|=4e+07 | Diverged blk34 |F|=inf | Diverged blk34 |F|=inf |
| simple_centrifugal_compressor.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) |
| turbocompressor.eescode | **OK** (0.00s) | **OK** (0.00s) | Max iterations blk9 |F|=397808.5 | Other blk9 |F|=409656.9 | **OK** (0.03s) | Other blk9 | **OK** (0.25s) | Max iterations blk9 |F|=4e+06 | **OK** (0.01s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk9 |F|=inf | Diverged blk9 |F|=inf |
| turbocompressor_interpolate.eescode | Other blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Other blk1 | Other blk1 | Other blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 | Evaluation error blk1 |
| water_libr.eescode | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Other blk3 |F|=1.0 | **OK** (0.00s) | Other blk3 | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | **OK** (0.00s) | Diverged blk3 |F|=inf | **OK** (0.00s) |
| zorlu_heat_pump.eescode | **OK** (0.01s) | **OK** (0.01s) | Max iterations blk61 |F|=3e+06 | Max iterations blk61 |F|=3e+06 | Other blk61 |F|=249549.3 | Other blk61 | Other blk61 |F|=2e+07 | Max iterations blk61 |F|=2e+06 | **OK** (0.13s) | **OK** (0.01s) | **OK** (0.01s) | Other blk61 |F|=20343.2 | Diverged blk61 |F|=inf | Diverged blk61 |F|=inf |

## Model Difficulty Ranking

Models ranked by number of configurations that failed to solve them.

| File | Failures / Configs | Failed Configurations |
|---|---:|---|
| turbocompressor_interpolate.eescode | 28 / 28 | Default pipeline (with initials), Newton only (with initials), TrustRegion only (with initials), TrustRegion + Hybrd K=5 (with initials), LevenbergMarquardt only (with initials), BisectionND only (with initials), Homotopy only (with initials), Partitioned only (with initials), Default + Tearing (with initials), Default + EquationScaling (with initials), Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), Try Harder (with initials), Try Harder (NO initials), KINSOL linesearch (with initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| scroll_compressor.eescode | 18 / 28 | LevenbergMarquardt only (with initials), BisectionND only (with initials), Partitioned only (with initials), Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| orc_extraction.eescode | 18 / 28 | LevenbergMarquardt only (with initials), BisectionND only (with initials), Partitioned only (with initials), Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| cooling_tower2.eescode | 18 / 28 | Newton only (with initials), TrustRegion only (with initials), TrustRegion + Hybrd K=5 (with initials), LevenbergMarquardt only (with initials), BisectionND only (with initials), Homotopy only (with initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), KINSOL linesearch (with initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| orc_co2.eescode | 17 / 28 | BisectionND only (with initials), Partitioned only (with initials), Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| cooling_tower.eescode | 17 / 28 | BisectionND only (with initials), Partitioned only (with initials), Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| chemical_equilibrium_octane.eescode | 16 / 28 | TrustRegion only (with initials), TrustRegion + Hybrd K=5 (with initials), LevenbergMarquardt only (with initials), BisectionND only (with initials), Partitioned only (with initials), Newton only (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), KINSOL linesearch (with initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| internal_combustion_engine_cpbar.eescode | 16 / 28 | BisectionND only (with initials), Partitioned only (with initials), Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), Try Harder (NO initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| heat_pump_MSTh_SB_R10.eescode | 16 / 28 | LevenbergMarquardt only (with initials), BisectionND only (with initials), Partitioned only (with initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), Default + EquationScaling (NO initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| cooling_coil.eescode | 15 / 28 | BisectionND only (with initials), Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), Try Harder (NO initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| lookup_demo.eescode | 14 / 28 | Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), Try Harder (NO initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| zorlu_heat_pump.eescode | 13 / 28 | BisectionND only (with initials), Partitioned only (with initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| piston_compressor.eescode | 13 / 28 | Partitioned only (with initials), Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| air_screw_compressor.eescode | 12 / 28 | LevenbergMarquardt only (with initials), BisectionND only (with initials), Partitioned only (with initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| refrigeration_compressor.eescode | 12 / 28 | Partitioned only (with initials), Default pipeline (NO initials), Newton only (NO initials), TrustRegion only (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), Default + Tearing (NO initials), Default + EquationScaling (NO initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| air_screw_compressor_simple.eescode | 12 / 28 | LevenbergMarquardt only (with initials), BisectionND only (with initials), Partitioned only (with initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL linesearch (with initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| condenser_3zones.eescode | 12 / 28 | BisectionND only (with initials), Partitioned only (with initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| internal_combustion_engine.eescode | 11 / 28 | Partitioned only (with initials), Newton only (NO initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Homotopy only (NO initials), Partitioned only (NO initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| exchangers3.eescode | 10 / 28 | LevenbergMarquardt only (with initials), BisectionND only (with initials), Partitioned only (with initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |
| humidair2.eescode | 10 / 28 | BisectionND only (with initials), Partitioned only (with initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| orc_r245fa.eescode | 10 / 28 | BisectionND only (with initials), Partitioned only (with initials), TrustRegion + Hybrd K=5 (NO initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL fp/Anderson (with initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| cpbar.eescode | 8 / 28 | BisectionND only (with initials), Partitioned only (with initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |
| rankine2.eescode | 8 / 28 | BisectionND only (with initials), Partitioned only (with initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |
| orc_simple.eescode | 8 / 28 | BisectionND only (with initials), Partitioned only (with initials), LevenbergMarquardt only (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| turbocompressor.eescode | 7 / 28 | BisectionND only (with initials), TrustRegion only (NO initials), TrustRegion + Hybrd K=5 (NO initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (NO initials), KINSOL fp/Anderson (NO initials) |
| water_libr.eescode | 6 / 28 | BisectionND only (with initials), Partitioned only (with initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |
| exchangers2.eescode | 6 / 28 | BisectionND only (with initials), BisectionND only (NO initials), KINSOL linesearch (with initials), KINSOL picard (with initials), KINSOL linesearch (NO initials), KINSOL picard (NO initials) |
| include_functions.eescode | 6 / 28 | BisectionND only (with initials), Partitioned only (with initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |
| chem_equil_dissociation.eescode | 6 / 28 | BisectionND only (with initials), Partitioned only (with initials), BisectionND only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |
| condenser_wet.eescode | 6 / 28 | LevenbergMarquardt only (with initials), Partitioned only (with initials), LevenbergMarquardt only (NO initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |
| advanced_features.eescode | 4 / 28 | Partitioned only (with initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |
| evaporator.eescode | 4 / 28 | Partitioned only (with initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |
| if_then_else_function.eescode | 4 / 28 | Partitioned only (with initials), Partitioned only (NO initials), KINSOL picard (with initials), KINSOL picard (NO initials) |

## Error Category Breakdown

Across all configurations and models:

| Error Category | Count | Fraction |
|---|---:|---:|
| CoolProp error | 1 | 0.3% |
| Diverged | 70 | 18.4% |
| Evaluation error | 30 | 7.9% |
| Line search failed | 7 | 1.8% |
| Max iterations | 105 | 27.6% |
| Other | 143 | 37.5% |
| Singular Jacobian | 24 | 6.3% |
| Timeout | 1 | 0.3% |

## Solver Pipeline Results

Shows which solver(s) were tried and their outcome for each model/config combination.

### Default pipeline (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | Newton:Success |
| air_screw_compressor_simple.eescode | **OK** | Newton:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | **OK** | Newton:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | **OK** | Newton:Success |
| cooling_tower.eescode | **OK** | Newton:Success |
| cooling_tower2.eescode | **OK** | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:Success |
| cpbar.eescode | **OK** | Newton:Success |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Newton:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Newton:Success |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Newton:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | Newton:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | Newton:Success |
| orc_extraction.eescode | **OK** | Newton:Success |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | **OK** | Newton:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Newton:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Newton:Success |
| scroll_compressor.eescode | **OK** | Newton:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Newton:Success |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError→TR:EvaluationError→LM:EvaluationError→BisectionND:EvaluationError→Homotopy:EvaluationError→Part:MaxIterations |
| water_libr.eescode | **OK** | Newton:Success |
| zorlu_heat_pump.eescode | **OK** | Newton:Success |

### Newton only (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | Newton:Success |
| air_screw_compressor_simple.eescode | **OK** | Newton:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | **OK** | Newton:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | **OK** | Newton:Success |
| cooling_tower.eescode | **OK** | Newton:Success |
| cooling_tower2.eescode | FAIL | Newton:SingularJacobian |
| cpbar.eescode | **OK** | Newton:Success |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Newton:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Newton:Success |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Newton:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | Newton:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | Newton:Success |
| orc_extraction.eescode | **OK** | Newton:Success |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | **OK** | Newton:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Newton:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Newton:Success |
| scroll_compressor.eescode | **OK** | Newton:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Newton:Success |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError |
| water_libr.eescode | **OK** | Newton:Success |
| zorlu_heat_pump.eescode | **OK** | Newton:Success |

### TrustRegion only (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | TR:Success |
| air_screw_compressor.eescode | **OK** | TR:Success |
| air_screw_compressor_simple.eescode | **OK** | TR:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | TR:Success |
| chemical_equilibrium_octane.eescode | FAIL | TR:MaxIterations→TR:MaxIterations→TR:MaxIterations→TR:MaxIterations |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | TR:Success |
| condenser_wet.eescode | **OK** | TR:Success |
| cooling_coil.eescode | **OK** | TR:Success |
| cooling_tower.eescode | **OK** | TR:Success |
| cooling_tower2.eescode | FAIL | TR:MaxIterations |
| cpbar.eescode | **OK** | TR:Success |
| evaporator.eescode | **OK** | TR:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | TR:Success |
| exchangers3.eescode | **OK** | TR:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | TR:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | TR:Success |
| if_then_else_function.eescode | **OK** | TR:Success |
| include_functions.eescode | **OK** | TR:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | TR:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | TR:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | TR:Success |
| orc_extraction.eescode | **OK** | TR:Success |
| orc_r245fa.eescode | **OK** | TR:Success |
| orc_simple.eescode | **OK** | TR:Success |
| piston_compressor.eescode | **OK** | TR:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | TR:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | TR:Success |
| scroll_compressor.eescode | **OK** | TR:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | TR:Success |
| turbocompressor_interpolate.eescode | FAIL | TR:EvaluationError |
| water_libr.eescode | **OK** | TR:Success |
| zorlu_heat_pump.eescode | **OK** | TR:Success |

### TrustRegion + Hybrd K=5 (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | TR:Success |
| air_screw_compressor.eescode | **OK** | TR:Success |
| air_screw_compressor_simple.eescode | **OK** | TR:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | TR:Success |
| chemical_equilibrium_octane.eescode | FAIL | TR:MaxIterations→TR:MaxIterations |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | TR:Success |
| condenser_wet.eescode | **OK** | TR:Success |
| cooling_coil.eescode | **OK** | TR:Success |
| cooling_tower.eescode | **OK** | TR:Success |
| cooling_tower2.eescode | FAIL | TR:MaxIterations |
| cpbar.eescode | **OK** | TR:Success |
| evaporator.eescode | **OK** | TR:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | TR:Success |
| exchangers3.eescode | **OK** | TR:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | TR:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | TR:Success |
| if_then_else_function.eescode | **OK** | TR:Success |
| include_functions.eescode | **OK** | TR:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | TR:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | TR:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | TR:Success |
| orc_extraction.eescode | **OK** | TR:Success |
| orc_r245fa.eescode | **OK** | TR:Success |
| orc_simple.eescode | **OK** | TR:Success |
| piston_compressor.eescode | **OK** | TR:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | TR:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | TR:Success |
| scroll_compressor.eescode | **OK** | TR:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | TR:Success |
| turbocompressor_interpolate.eescode | FAIL | TR:EvaluationError |
| water_libr.eescode | **OK** | TR:Success |
| zorlu_heat_pump.eescode | **OK** | TR:Success |

### LevenbergMarquardt only (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | LM:Success |
| air_screw_compressor.eescode | FAIL | LM:LineSearchFailed→LM:LineSearchFailed |
| air_screw_compressor_simple.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | LM:Success |
| chemical_equilibrium_octane.eescode | FAIL | LM:MaxIterations→LM:LineSearchFailed→LM:LineSearchFailed |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | LM:Success |
| condenser_wet.eescode | FAIL | LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations |
| cooling_coil.eescode | **OK** | LM:Success |
| cooling_tower.eescode | **OK** | LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:Success |
| cooling_tower2.eescode | FAIL | LM:SingularJacobian |
| cpbar.eescode | **OK** | LM:Success |
| evaporator.eescode | **OK** | LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | LM:Success |
| exchangers3.eescode | FAIL | LM:LineSearchFailed→LM:LineSearchFailed |
| heat_pump_MSTh_SB_R10.eescode | FAIL | LM:MaxIterations→LM:LineSearchFailed |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | LM:Success |
| if_then_else_function.eescode | **OK** | LM:Success |
| include_functions.eescode | **OK** | LM:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | LM:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | LM:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | LM:Success |
| orc_extraction.eescode | FAIL | LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:LineSearchFailed |
| orc_r245fa.eescode | **OK** | LM:Success |
| orc_simple.eescode | **OK** | LM:Success |
| piston_compressor.eescode | **OK** | LM:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | LM:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | LM:Success |
| scroll_compressor.eescode | FAIL | LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | LM:Success |
| turbocompressor_interpolate.eescode | FAIL | LM:EvaluationError |
| water_libr.eescode | **OK** | LM:Success |
| zorlu_heat_pump.eescode | **OK** | LM:Success |

### BisectionND only (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | BisectionND:MaxIterations→BisectionND:Success |
| air_screw_compressor.eescode | FAIL | BisectionND:InvalidInput |
| air_screw_compressor_simple.eescode | FAIL | BisectionND:InvalidInput |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | FAIL | BisectionND:InvalidInput |
| chemical_equilibrium_octane.eescode | FAIL | BisectionND:InvalidInput |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | BisectionND:InvalidInput |
| condenser_wet.eescode | **OK** | BisectionND:MaxIterations→BisectionND:Success |
| cooling_coil.eescode | FAIL | BisectionND:InvalidInput |
| cooling_tower.eescode | FAIL | BisectionND:InvalidInput |
| cooling_tower2.eescode | FAIL | BisectionND:InvalidInput |
| cpbar.eescode | FAIL | BisectionND:MaxIterations |
| evaporator.eescode | **OK** | BisectionND:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | FAIL | BisectionND:MaxIterations |
| exchangers3.eescode | FAIL | BisectionND:MaxIterations→BisectionND:MaxIterations |
| heat_pump_MSTh_SB_R10.eescode | FAIL | BisectionND:InvalidInput |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | BisectionND:MaxIterations |
| if_then_else_function.eescode | **OK** | BisectionND:Success |
| include_functions.eescode | FAIL | BisectionND:MaxIterations |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | BisectionND:Success |
| internal_combustion_engine_cpbar.eescode | FAIL | BisectionND:InvalidInput |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | FAIL | BisectionND:InvalidInput |
| orc_extraction.eescode | FAIL | BisectionND:InvalidInput |
| orc_r245fa.eescode | FAIL | BisectionND:MaxIterations |
| orc_simple.eescode | FAIL | BisectionND:MaxIterations |
| piston_compressor.eescode | **OK** | BisectionND:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | FAIL | BisectionND:MaxIterations |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | BisectionND:Success |
| scroll_compressor.eescode | FAIL | BisectionND:InvalidInput |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | FAIL | BisectionND:InvalidInput |
| turbocompressor_interpolate.eescode | FAIL | BisectionND:EvaluationError |
| water_libr.eescode | FAIL | BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations |
| zorlu_heat_pump.eescode | FAIL | BisectionND:InvalidInput |

### Homotopy only (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Homotopy:Success |
| air_screw_compressor.eescode | **OK** | Homotopy:Success |
| air_screw_compressor_simple.eescode | **OK** | Homotopy:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Homotopy:Success |
| chemical_equilibrium_octane.eescode | **OK** | Homotopy:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Homotopy:Success |
| condenser_wet.eescode | **OK** | Homotopy:Success |
| cooling_coil.eescode | **OK** | Homotopy:Success |
| cooling_tower.eescode | **OK** | Homotopy:Success |
| cooling_tower2.eescode | FAIL | Homotopy:MaxIterations |
| cpbar.eescode | **OK** | Homotopy:Success |
| evaporator.eescode | **OK** | Homotopy:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Homotopy:Success |
| exchangers3.eescode | **OK** | Homotopy:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Homotopy:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Homotopy:Success |
| if_then_else_function.eescode | **OK** | Homotopy:Success |
| include_functions.eescode | **OK** | Homotopy:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Homotopy:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | Homotopy:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | Homotopy:Success |
| orc_extraction.eescode | **OK** | Homotopy:Success |
| orc_r245fa.eescode | **OK** | Homotopy:Success |
| orc_simple.eescode | **OK** | Homotopy:Success |
| piston_compressor.eescode | **OK** | Homotopy:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Homotopy:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Homotopy:Success |
| scroll_compressor.eescode | **OK** | Homotopy:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Homotopy:Success |
| turbocompressor_interpolate.eescode | FAIL | Homotopy:EvaluationError |
| water_libr.eescode | **OK** | Homotopy:Success |
| zorlu_heat_pump.eescode | **OK** | Homotopy:Success |

### Partitioned only (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | FAIL | Part:MaxIterations |
| air_screw_compressor.eescode | FAIL | Part:MaxIterations |
| air_screw_compressor_simple.eescode | FAIL | Part:MaxIterations |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | FAIL | Part:MaxIterations |
| chemical_equilibrium_octane.eescode | FAIL | Part:MaxIterations |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | Part:MaxIterations |
| condenser_wet.eescode | FAIL | Part:MaxIterations |
| cooling_coil.eescode | **OK** | Part:Success |
| cooling_tower.eescode | FAIL | Part:MaxIterations |
| cooling_tower2.eescode | **OK** | Part:Success |
| cpbar.eescode | FAIL | Part:MaxIterations |
| evaporator.eescode | FAIL | Part:MaxIterations |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Part:Success |
| exchangers3.eescode | FAIL | Part:MaxIterations |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Part:MaxIterations |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | Part:MaxIterations |
| if_then_else_function.eescode | FAIL | Part:MaxIterations |
| include_functions.eescode | FAIL | Part:MaxIterations |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | Part:MaxIterations |
| internal_combustion_engine_cpbar.eescode | FAIL | Part:MaxIterations |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | FAIL | Part:MaxIterations |
| orc_extraction.eescode | FAIL | Part:MaxIterations |
| orc_r245fa.eescode | FAIL | Part:MaxIterations |
| orc_simple.eescode | FAIL | Part:MaxIterations |
| piston_compressor.eescode | FAIL | Part:MaxIterations |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | FAIL | Part:MaxIterations |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | Part:MaxIterations |
| scroll_compressor.eescode | FAIL | Part:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Part:Success |
| turbocompressor_interpolate.eescode | FAIL | Part:MaxIterations |
| water_libr.eescode | FAIL | Part:MaxIterations |
| zorlu_heat_pump.eescode | FAIL | Part:MaxIterations |

### Default + Tearing (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | — |
| air_screw_compressor_simple.eescode | **OK** | — |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | **OK** | Newton:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | **OK** | — |
| cooling_tower.eescode | **OK** | — |
| cooling_tower2.eescode | **OK** | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:Success |
| cpbar.eescode | **OK** | — |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Newton:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | — |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Newton:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | Newton:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | — |
| orc_extraction.eescode | **OK** | — |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | **OK** | Newton:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | — |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Newton:Success |
| scroll_compressor.eescode | **OK** | Newton:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | — |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError→TR:EvaluationError→LM:EvaluationError→BisectionND:EvaluationError→Homotopy:EvaluationError→Part:MaxIterations |
| water_libr.eescode | **OK** | — |
| zorlu_heat_pump.eescode | **OK** | — |

### Default + EquationScaling (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | Newton:Success |
| air_screw_compressor_simple.eescode | **OK** | Newton:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | **OK** | Newton:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | **OK** | Newton:Success |
| cooling_tower.eescode | **OK** | Newton:Success |
| cooling_tower2.eescode | **OK** | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:Success |
| cpbar.eescode | **OK** | Newton:Success |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Newton:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Newton:Success |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Newton:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | Newton:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | Newton:Success |
| orc_extraction.eescode | **OK** | Newton:Success |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | **OK** | Newton:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Newton:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Newton:Success |
| scroll_compressor.eescode | **OK** | Newton:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Newton:Success |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError→TR:EvaluationError→LM:EvaluationError→BisectionND:EvaluationError→Homotopy:EvaluationError→Part:MaxIterations |
| water_libr.eescode | **OK** | Newton:Success |
| zorlu_heat_pump.eescode | **OK** | Newton:Success |

### Default pipeline (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | Newton:Success |
| air_screw_compressor_simple.eescode | **OK** | Newton:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | **OK** | Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | FAIL | Newton:LineSearchFailed→TR:LineSearchFailed→LM:MaxIterations→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations |
| cooling_tower.eescode | FAIL | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations |
| cooling_tower2.eescode | **OK** | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:Success |
| cpbar.eescode | **OK** | Newton:Success |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Newton:MaxIterations→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:MaxIterations→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations→Newton:LineSearchFailed→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations→Newton:LineSearchFailed→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Newton:Success |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:MaxIterations→Homotopy:Success |
| internal_combustion_engine_cpbar.eescode | FAIL | Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations |
| lookup_demo.eescode | FAIL | Newton:EvaluationError→TR:EvaluationError→LM:EvaluationError→BisectionND:EvaluationError→Homotopy:EvaluationError→Part:MaxIterations |
| orc_co2.eescode | FAIL | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations |
| orc_extraction.eescode | FAIL | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | FAIL | Newton:LineSearchFailed→TR:SingularJacobian→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:SingularJacobian→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Newton:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | Newton:MaxIterations→TR:SingularJacobian→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:MaxIterations→TR:SingularJacobian→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations |
| scroll_compressor.eescode | FAIL | Newton:LineSearchFailed→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:LineSearchFailed→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Newton:Success |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError→TR:EvaluationError→LM:EvaluationError→BisectionND:EvaluationError→Homotopy:EvaluationError→Part:MaxIterations |
| water_libr.eescode | **OK** | Newton:Success |
| zorlu_heat_pump.eescode | **OK** | Newton:Success |

### Newton only (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | Newton:Success |
| air_screw_compressor_simple.eescode | **OK** | Newton:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | FAIL | Newton:MaxIterations |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | FAIL | Newton:LineSearchFailed→Newton:LineSearchFailed |
| cooling_tower.eescode | FAIL | Newton:SingularJacobian |
| cooling_tower2.eescode | FAIL | Newton:SingularJacobian |
| cpbar.eescode | **OK** | Newton:Success |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Newton:MaxIterations |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Newton:Success |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | Newton:SingularJacobian |
| internal_combustion_engine_cpbar.eescode | FAIL | Newton:MaxIterations |
| lookup_demo.eescode | FAIL | Newton:EvaluationError |
| orc_co2.eescode | FAIL | Newton:SingularJacobian |
| orc_extraction.eescode | FAIL | Newton:SingularJacobian |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | FAIL | Newton:LineSearchFailed→Newton:LineSearchFailed |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Newton:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | Newton:MaxIterations→Newton:MaxIterations |
| scroll_compressor.eescode | FAIL | Newton:LineSearchFailed→Newton:LineSearchFailed→Newton:LineSearchFailed |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Newton:Success |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError |
| water_libr.eescode | **OK** | Newton:Success |
| zorlu_heat_pump.eescode | **OK** | Newton:Success |

### TrustRegion only (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | TR:Success |
| air_screw_compressor.eescode | **OK** | TR:Success |
| air_screw_compressor_simple.eescode | **OK** | TR:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | TR:Success |
| chemical_equilibrium_octane.eescode | **OK** | TR:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | TR:MaxIterations→TR:LineSearchFailed |
| condenser_wet.eescode | **OK** | TR:Success |
| cooling_coil.eescode | FAIL | TR:MaxIterations→TR:MaxIterations |
| cooling_tower.eescode | FAIL | TR:MaxIterations |
| cooling_tower2.eescode | FAIL | TR:MaxIterations |
| cpbar.eescode | FAIL | TR:MaxIterations |
| evaporator.eescode | **OK** | TR:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | TR:Success |
| exchangers3.eescode | FAIL | TR:MaxIterations→TR:MaxIterations→TR:MaxIterations |
| heat_pump_MSTh_SB_R10.eescode | FAIL | TR:MaxIterations→TR:MaxIterations→TR:MaxIterations |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | TR:MaxIterations→TR:MaxIterations |
| if_then_else_function.eescode | **OK** | TR:Success |
| include_functions.eescode | **OK** | TR:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | TR:MaxIterations |
| internal_combustion_engine_cpbar.eescode | FAIL | TR:MaxIterations |
| lookup_demo.eescode | FAIL | TR:EvaluationError |
| orc_co2.eescode | FAIL | TR:MaxIterations |
| orc_extraction.eescode | FAIL | TR:MaxIterations |
| orc_r245fa.eescode | **OK** | TR:Success |
| orc_simple.eescode | **OK** | TR:Success |
| piston_compressor.eescode | FAIL | TR:MaxIterations→TR:LineSearchFailed |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | FAIL | TR:MaxIterations |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | TR:MaxIterations→TR:LineSearchFailed |
| scroll_compressor.eescode | FAIL | TR:MaxIterations→TR:MaxIterations→TR:MaxIterations→TR:MaxIterations→TR:MaxIterations→TR:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | FAIL | TR:LineSearchFailed→TR:MaxIterations |
| turbocompressor_interpolate.eescode | FAIL | TR:EvaluationError |
| water_libr.eescode | **OK** | TR:Success |
| zorlu_heat_pump.eescode | FAIL | TR:MaxIterations |

### TrustRegion + Hybrd K=5 (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | TR:Success |
| air_screw_compressor.eescode | **OK** | TR:Success |
| air_screw_compressor_simple.eescode | **OK** | TR:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | TR:Success |
| chemical_equilibrium_octane.eescode | **OK** | TR:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | TR:MaxIterations→TR:LineSearchFailed→TR:MaxIterations |
| condenser_wet.eescode | **OK** | TR:Success |
| cooling_coil.eescode | FAIL | TR:LineSearchFailed→TR:MaxIterations |
| cooling_tower.eescode | FAIL | TR:MaxIterations |
| cooling_tower2.eescode | FAIL | TR:MaxIterations |
| cpbar.eescode | FAIL | TR:MaxIterations |
| evaporator.eescode | **OK** | TR:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | TR:Success |
| exchangers3.eescode | FAIL | TR:MaxIterations→TR:MaxIterations→TR:MaxIterations |
| heat_pump_MSTh_SB_R10.eescode | FAIL | TR:MaxIterations→TR:MaxIterations |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | TR:MaxIterations→TR:MaxIterations |
| if_then_else_function.eescode | **OK** | TR:Success |
| include_functions.eescode | **OK** | TR:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | TR:MaxIterations |
| internal_combustion_engine_cpbar.eescode | FAIL | TR:MaxIterations |
| lookup_demo.eescode | FAIL | TR:EvaluationError |
| orc_co2.eescode | FAIL | TR:MaxIterations |
| orc_extraction.eescode | FAIL | TR:MaxIterations |
| orc_r245fa.eescode | FAIL | TR:MaxIterations→TR:MaxIterations |
| orc_simple.eescode | **OK** | TR:Success |
| piston_compressor.eescode | FAIL | TR:MaxIterations→TR:LineSearchFailed |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | FAIL | TR:MaxIterations |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | TR:MaxIterations→TR:Success |
| scroll_compressor.eescode | FAIL | TR:MaxIterations→TR:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | FAIL | TR:LineSearchFailed |
| turbocompressor_interpolate.eescode | FAIL | TR:EvaluationError |
| water_libr.eescode | **OK** | TR:Success |
| zorlu_heat_pump.eescode | FAIL | TR:MaxIterations |

### LevenbergMarquardt only (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | LM:Success |
| air_screw_compressor.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| air_screw_compressor_simple.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | LM:Success |
| chemical_equilibrium_octane.eescode | FAIL | LM:LineSearchFailed→LM:LineSearchFailed |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| condenser_wet.eescode | FAIL | LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations |
| cooling_coil.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| cooling_tower.eescode | FAIL | LM:SingularJacobian |
| cooling_tower2.eescode | FAIL | LM:SingularJacobian |
| cpbar.eescode | **OK** | LM:Success |
| evaporator.eescode | **OK** | LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | LM:Success |
| exchangers3.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| heat_pump_MSTh_SB_R10.eescode | FAIL | LM:MaxIterations→LM:MaxIterations→LM:MaxIterations |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | LM:LineSearchFailed→LM:MaxIterations |
| if_then_else_function.eescode | **OK** | LM:Success |
| include_functions.eescode | **OK** | LM:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | LM:SingularJacobian |
| internal_combustion_engine_cpbar.eescode | FAIL | LM:MaxIterations→LM:LineSearchFailed |
| lookup_demo.eescode | FAIL | LM:EvaluationError |
| orc_co2.eescode | FAIL | LM:SingularJacobian |
| orc_extraction.eescode | FAIL | LM:SingularJacobian |
| orc_r245fa.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| orc_simple.eescode | FAIL | LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations→LM:MaxIterations |
| piston_compressor.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | LM:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| scroll_compressor.eescode | FAIL | LM:MaxIterations→LM:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | LM:LineSearchFailed→LM:Success |
| turbocompressor_interpolate.eescode | FAIL | LM:EvaluationError |
| water_libr.eescode | **OK** | LM:Success |
| zorlu_heat_pump.eescode | FAIL | LM:LineSearchFailed→LM:LineSearchFailed |

### BisectionND only (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | BisectionND:MaxIterations→BisectionND:Success |
| air_screw_compressor.eescode | FAIL | BisectionND:InvalidInput |
| air_screw_compressor_simple.eescode | FAIL | BisectionND:InvalidInput |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | FAIL | BisectionND:InvalidInput |
| chemical_equilibrium_octane.eescode | FAIL | BisectionND:InvalidInput |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | BisectionND:InvalidInput |
| condenser_wet.eescode | **OK** | BisectionND:MaxIterations→BisectionND:Success |
| cooling_coil.eescode | FAIL | BisectionND:InvalidInput |
| cooling_tower.eescode | FAIL | BisectionND:InvalidInput |
| cooling_tower2.eescode | FAIL | BisectionND:InvalidInput |
| cpbar.eescode | FAIL | BisectionND:MaxIterations |
| evaporator.eescode | **OK** | BisectionND:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | FAIL | BisectionND:MaxIterations |
| exchangers3.eescode | FAIL | BisectionND:MaxIterations |
| heat_pump_MSTh_SB_R10.eescode | FAIL | BisectionND:InvalidInput |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | BisectionND:MaxIterations→BisectionND:MaxIterations |
| if_then_else_function.eescode | **OK** | BisectionND:Success |
| include_functions.eescode | FAIL | BisectionND:MaxIterations |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations |
| internal_combustion_engine_cpbar.eescode | FAIL | BisectionND:MaxIterations |
| lookup_demo.eescode | FAIL | BisectionND:EvaluationError |
| orc_co2.eescode | FAIL | BisectionND:InvalidInput |
| orc_extraction.eescode | FAIL | BisectionND:InvalidInput |
| orc_r245fa.eescode | FAIL | BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations |
| orc_simple.eescode | FAIL | BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations |
| piston_compressor.eescode | FAIL | BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | FAIL | BisectionND:MaxIterations |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations |
| scroll_compressor.eescode | FAIL | BisectionND:InvalidInput |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | FAIL | BisectionND:InvalidInput |
| turbocompressor_interpolate.eescode | FAIL | BisectionND:EvaluationError |
| water_libr.eescode | FAIL | BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations→BisectionND:MaxIterations |
| zorlu_heat_pump.eescode | FAIL | BisectionND:InvalidInput |

### Homotopy only (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Homotopy:Success |
| air_screw_compressor.eescode | FAIL | Homotopy:MaxIterations |
| air_screw_compressor_simple.eescode | **OK** | Homotopy:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Homotopy:Success |
| chemical_equilibrium_octane.eescode | FAIL | Homotopy:MaxIterations |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Homotopy:Success |
| condenser_wet.eescode | **OK** | Homotopy:Success |
| cooling_coil.eescode | FAIL | Homotopy:MaxIterations |
| cooling_tower.eescode | FAIL | Homotopy:MaxIterations |
| cooling_tower2.eescode | FAIL | Homotopy:MaxIterations |
| cpbar.eescode | **OK** | Homotopy:Success |
| evaporator.eescode | **OK** | Homotopy:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Homotopy:Success |
| exchangers3.eescode | **OK** | Homotopy:Success |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Homotopy:MaxIterations |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Homotopy:Success |
| if_then_else_function.eescode | **OK** | Homotopy:Success |
| include_functions.eescode | **OK** | Homotopy:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | Homotopy:MaxIterations |
| internal_combustion_engine_cpbar.eescode | FAIL | Homotopy:MaxIterations |
| lookup_demo.eescode | FAIL | Homotopy:EvaluationError |
| orc_co2.eescode | FAIL | Homotopy:MaxIterations |
| orc_extraction.eescode | FAIL | Homotopy:MaxIterations |
| orc_r245fa.eescode | **OK** | Homotopy:Success |
| orc_simple.eescode | **OK** | Homotopy:Success |
| piston_compressor.eescode | **OK** | Homotopy:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Homotopy:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Homotopy:Success |
| scroll_compressor.eescode | FAIL | Homotopy:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Homotopy:Success |
| turbocompressor_interpolate.eescode | FAIL | Homotopy:EvaluationError |
| water_libr.eescode | **OK** | Homotopy:Success |
| zorlu_heat_pump.eescode | FAIL | Homotopy:MaxIterations→Homotopy:MaxIterations |

### Partitioned only (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | FAIL | Part:MaxIterations |
| air_screw_compressor.eescode | FAIL | Part:MaxIterations |
| air_screw_compressor_simple.eescode | FAIL | Part:MaxIterations |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | FAIL | Part:MaxIterations |
| chemical_equilibrium_octane.eescode | FAIL | Part:MaxIterations |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | Part:MaxIterations |
| condenser_wet.eescode | FAIL | Part:MaxIterations |
| cooling_coil.eescode | FAIL | Part:MaxIterations |
| cooling_tower.eescode | FAIL | Part:MaxIterations |
| cooling_tower2.eescode | **OK** | Part:Success |
| cpbar.eescode | FAIL | Part:MaxIterations |
| evaporator.eescode | FAIL | Part:MaxIterations |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Part:Success |
| exchangers3.eescode | FAIL | Part:MaxIterations |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Part:MaxIterations |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | Part:MaxIterations |
| if_then_else_function.eescode | FAIL | Part:MaxIterations |
| include_functions.eescode | FAIL | Part:MaxIterations |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | Part:MaxIterations |
| internal_combustion_engine_cpbar.eescode | FAIL | Part:MaxIterations |
| lookup_demo.eescode | FAIL | Part:MaxIterations |
| orc_co2.eescode | FAIL | Part:MaxIterations |
| orc_extraction.eescode | FAIL | Part:MaxIterations→Part:MaxIterations |
| orc_r245fa.eescode | FAIL | Part:MaxIterations |
| orc_simple.eescode | FAIL | Part:MaxIterations |
| piston_compressor.eescode | FAIL | Part:MaxIterations→Part:MaxIterations |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | FAIL | Part:MaxIterations |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | Part:MaxIterations |
| scroll_compressor.eescode | FAIL | Part:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | FAIL | Part:MaxIterations |
| turbocompressor_interpolate.eescode | FAIL | Part:MaxIterations |
| water_libr.eescode | FAIL | Part:MaxIterations |
| zorlu_heat_pump.eescode | FAIL | Part:MaxIterations→Part:MaxIterations |

### Default + Tearing (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | — |
| air_screw_compressor_simple.eescode | **OK** | — |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | **OK** | Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | FAIL | Newton:LineSearchFailed→TR:LineSearchFailed→LM:MaxIterations→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations |
| cooling_tower.eescode | FAIL | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations |
| cooling_tower2.eescode | **OK** | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:Success |
| cpbar.eescode | **OK** | — |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Newton:MaxIterations→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:MaxIterations→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations→Newton:LineSearchFailed→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations→Newton:LineSearchFailed→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Newton:Success |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Newton:Success |
| internal_combustion_engine_cpbar.eescode | FAIL | Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations |
| lookup_demo.eescode | FAIL | Newton:EvaluationError→TR:EvaluationError→LM:EvaluationError→BisectionND:EvaluationError→Homotopy:EvaluationError→Part:MaxIterations |
| orc_co2.eescode | FAIL | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations |
| orc_extraction.eescode | FAIL | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | FAIL | Newton:LineSearchFailed→TR:SingularJacobian→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:SingularJacobian→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | — |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | Newton:MaxIterations→TR:SingularJacobian→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:MaxIterations→TR:SingularJacobian→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations |
| scroll_compressor.eescode | FAIL | Newton:LineSearchFailed→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:LineSearchFailed→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Newton:Success |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError→TR:EvaluationError→LM:EvaluationError→BisectionND:EvaluationError→Homotopy:EvaluationError→Part:MaxIterations |
| water_libr.eescode | **OK** | — |
| zorlu_heat_pump.eescode | **OK** | Newton:Success |

### Default + EquationScaling (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | Newton:Success |
| air_screw_compressor_simple.eescode | **OK** | Newton:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | **OK** | Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:LineSearchFailed→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | FAIL | Newton:LineSearchFailed→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:MaxIterations→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:TimedOut |
| cooling_tower.eescode | FAIL | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations |
| cooling_tower2.eescode | **OK** | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:Success |
| cpbar.eescode | **OK** | Newton:Success |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:MaxIterations→LM:MaxIterations→BisectionND:InvalidInput→Homotopy:MaxIterations |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Newton:Success |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:MaxIterations→Homotopy:Success |
| internal_combustion_engine_cpbar.eescode | FAIL | Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations |
| lookup_demo.eescode | FAIL | Newton:EvaluationError→TR:EvaluationError→LM:EvaluationError→BisectionND:EvaluationError→Homotopy:EvaluationError→Part:MaxIterations |
| orc_co2.eescode | FAIL | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations |
| orc_extraction.eescode | FAIL | Newton:SingularJacobian→TR:MaxIterations→LM:SingularJacobian→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | FAIL | Newton:LineSearchFailed→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Newton:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | Newton:MaxIterations→TR:LineSearchFailed→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations→Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:MaxIterations→Homotopy:MaxIterations→Part:MaxIterations |
| scroll_compressor.eescode | FAIL | Newton:MaxIterations→TR:MaxIterations→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations→Part:MaxIterations→Newton:LineSearchFailed→TR:MaxIterations→LM:LineSearchFailed→BisectionND:InvalidInput→Homotopy:MaxIterations |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Newton:Success |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError→TR:EvaluationError→LM:EvaluationError→BisectionND:EvaluationError→Homotopy:EvaluationError→Part:MaxIterations |
| water_libr.eescode | **OK** | Newton:Success |
| zorlu_heat_pump.eescode | **OK** | Newton:Success |

### Try Harder (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | Newton:Success |
| air_screw_compressor_simple.eescode | **OK** | Newton:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | **OK** | Newton:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | **OK** | Newton:Success |
| cooling_tower.eescode | **OK** | Newton:Success |
| cooling_tower2.eescode | **OK** | Newton:Success |
| cpbar.eescode | **OK** | Newton:Success |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Newton:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Newton:Success |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Newton:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | Newton:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | Newton:Success |
| orc_extraction.eescode | **OK** | Newton:Success |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | **OK** | Newton:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Newton:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Newton:Success |
| scroll_compressor.eescode | **OK** | Newton:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Newton:Success |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError |
| water_libr.eescode | **OK** | Newton:Success |
| zorlu_heat_pump.eescode | **OK** | Newton:Success |

### Try Harder (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Newton:Success |
| air_screw_compressor.eescode | **OK** | Newton:Success |
| air_screw_compressor_simple.eescode | **OK** | Newton:Success |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Newton:Success |
| chemical_equilibrium_octane.eescode | **OK** | TR:Success |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Newton:Success |
| condenser_wet.eescode | **OK** | Newton:Success |
| cooling_coil.eescode | FAIL | Newton:LineSearchFailed |
| cooling_tower.eescode | **OK** | Newton:Success |
| cooling_tower2.eescode | **OK** | Newton:Success |
| cpbar.eescode | **OK** | Newton:Success |
| evaporator.eescode | **OK** | Newton:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Newton:Success |
| exchangers3.eescode | **OK** | Newton:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Newton:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Newton:Success |
| if_then_else_function.eescode | **OK** | Newton:Success |
| include_functions.eescode | **OK** | Newton:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Newton:Success |
| internal_combustion_engine_cpbar.eescode | FAIL | Newton:MaxIterations |
| lookup_demo.eescode | FAIL | Newton:EvaluationError |
| orc_co2.eescode | **OK** | Newton:LineSearchFailed→PseudoTransient:LineSearchFailed→TR:Success |
| orc_extraction.eescode | **OK** | PseudoTransient:LineSearchFailed→Newton:Success |
| orc_r245fa.eescode | **OK** | Newton:Success |
| orc_simple.eescode | **OK** | Newton:Success |
| piston_compressor.eescode | **OK** | Newton:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Newton:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Newton:Success |
| scroll_compressor.eescode | **OK** | Newton:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Newton:Success |
| turbocompressor_interpolate.eescode | FAIL | Newton:EvaluationError |
| water_libr.eescode | **OK** | Newton:Success |
| zorlu_heat_pump.eescode | **OK** | Newton:Success |

### KINSOL linesearch (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Kinsol:Success |
| air_screw_compressor.eescode | **OK** | Kinsol:Success |
| air_screw_compressor_simple.eescode | FAIL | Kinsol:LineSearchFailed→Kinsol:LineSearchFailed |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Kinsol:Success |
| chemical_equilibrium_octane.eescode | FAIL | Kinsol:MaxIterations→Kinsol:MaxIterations |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | **OK** | Kinsol:Success |
| condenser_wet.eescode | **OK** | Kinsol:Success |
| cooling_coil.eescode | **OK** | Kinsol:Success |
| cooling_tower.eescode | **OK** | Kinsol:Success |
| cooling_tower2.eescode | FAIL | Kinsol:SingularJacobian |
| cpbar.eescode | **OK** | Kinsol:Success |
| evaporator.eescode | **OK** | Kinsol:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | FAIL | Kinsol:SingularJacobian→Kinsol:SingularJacobian |
| exchangers3.eescode | **OK** | Kinsol:Success |
| heat_pump_MSTh_SB_R10.eescode | **OK** | Kinsol:Success |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Kinsol:Success |
| if_then_else_function.eescode | **OK** | Kinsol:Success |
| include_functions.eescode | **OK** | Kinsol:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Kinsol:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | Kinsol:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | **OK** | Kinsol:Success |
| orc_extraction.eescode | **OK** | Kinsol:Success |
| orc_r245fa.eescode | **OK** | Kinsol:Success |
| orc_simple.eescode | **OK** | Kinsol:Success |
| piston_compressor.eescode | **OK** | Kinsol:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Kinsol:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Kinsol:Success |
| scroll_compressor.eescode | **OK** | Kinsol:SingularJacobian→Kinsol:Success |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Kinsol:Success |
| turbocompressor_interpolate.eescode | FAIL | Kinsol:EvaluationError |
| water_libr.eescode | **OK** | Kinsol:Success |
| zorlu_heat_pump.eescode | **OK** | Kinsol:Success |

### KINSOL picard (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | FAIL | Kinsol:MaxIterations |
| air_screw_compressor.eescode | FAIL | Kinsol:Diverged |
| air_screw_compressor_simple.eescode | FAIL | Kinsol:Diverged |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | FAIL | Kinsol:MaxIterations |
| chemical_equilibrium_octane.eescode | FAIL | Kinsol:Diverged |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | Kinsol:Diverged |
| condenser_wet.eescode | FAIL | Kinsol:Diverged |
| cooling_coil.eescode | **OK** | Kinsol:Success |
| cooling_tower.eescode | FAIL | Kinsol:Diverged |
| cooling_tower2.eescode | FAIL | Kinsol:Diverged |
| cpbar.eescode | FAIL | Kinsol:Diverged |
| evaporator.eescode | FAIL | Kinsol:Diverged |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | FAIL | Kinsol:Diverged |
| exchangers3.eescode | FAIL | Kinsol:Diverged |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Kinsol:Diverged |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | Kinsol:Diverged |
| if_then_else_function.eescode | FAIL | Kinsol:MaxIterations |
| include_functions.eescode | FAIL | Kinsol:MaxIterations |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Kinsol:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | Kinsol:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | FAIL | Kinsol:Diverged |
| orc_extraction.eescode | FAIL | Kinsol:Diverged |
| orc_r245fa.eescode | FAIL | Kinsol:Diverged |
| orc_simple.eescode | FAIL | Kinsol:Diverged |
| piston_compressor.eescode | **OK** | Kinsol:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | FAIL | Kinsol:Diverged |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Kinsol:Success |
| scroll_compressor.eescode | FAIL | Kinsol:Diverged |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Kinsol:Success |
| turbocompressor_interpolate.eescode | FAIL | Kinsol:EvaluationError |
| water_libr.eescode | FAIL | Kinsol:Diverged |
| zorlu_heat_pump.eescode | FAIL | Kinsol:Diverged |

### KINSOL fp/Anderson (with initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Kinsol:Success |
| air_screw_compressor.eescode | FAIL | Kinsol:Diverged |
| air_screw_compressor_simple.eescode | FAIL | Kinsol:Diverged |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Kinsol:Success |
| chemical_equilibrium_octane.eescode | FAIL | Kinsol:Diverged |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | Kinsol:Diverged |
| condenser_wet.eescode | **OK** | Kinsol:Success |
| cooling_coil.eescode | **OK** | Kinsol:Success |
| cooling_tower.eescode | FAIL | Kinsol:Diverged |
| cooling_tower2.eescode | FAIL | Kinsol:Diverged |
| cpbar.eescode | **OK** | Kinsol:Success |
| evaporator.eescode | **OK** | Kinsol:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Kinsol:Success |
| exchangers3.eescode | **OK** | Kinsol:Success |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Kinsol:Diverged |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Kinsol:Success |
| if_then_else_function.eescode | **OK** | Kinsol:Success |
| include_functions.eescode | **OK** | Kinsol:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | **OK** | Kinsol:Success |
| internal_combustion_engine_cpbar.eescode | **OK** | Kinsol:Success |
| lookup_demo.eescode | **OK** | — |
| orc_co2.eescode | FAIL | Kinsol:Diverged |
| orc_extraction.eescode | FAIL | Kinsol:Diverged |
| orc_r245fa.eescode | FAIL | Kinsol:MaxIterations |
| orc_simple.eescode | **OK** | Kinsol:Success |
| piston_compressor.eescode | **OK** | Kinsol:Success |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Kinsol:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | **OK** | Kinsol:Success |
| scroll_compressor.eescode | FAIL | Kinsol:Diverged |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Kinsol:Success |
| turbocompressor_interpolate.eescode | FAIL | Kinsol:EvaluationError |
| water_libr.eescode | **OK** | Kinsol:Success |
| zorlu_heat_pump.eescode | FAIL | Kinsol:Diverged |

### KINSOL linesearch (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Kinsol:Success |
| air_screw_compressor.eescode | FAIL | Kinsol:LineSearchFailed→Kinsol:LineSearchFailed |
| air_screw_compressor_simple.eescode | FAIL | Kinsol:LineSearchFailed→Kinsol:LineSearchFailed |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Kinsol:Success |
| chemical_equilibrium_octane.eescode | FAIL | Kinsol:MaxIterations |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | Kinsol:SingularJacobian |
| condenser_wet.eescode | **OK** | Kinsol:Success |
| cooling_coil.eescode | FAIL | Kinsol:LineSearchFailed→Kinsol:LineSearchFailed |
| cooling_tower.eescode | FAIL | Kinsol:SingularJacobian |
| cooling_tower2.eescode | FAIL | Kinsol:SingularJacobian |
| cpbar.eescode | **OK** | Kinsol:Success |
| evaporator.eescode | **OK** | Kinsol:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | FAIL | Kinsol:SingularJacobian→Kinsol:SingularJacobian→Kinsol:SingularJacobian→Kinsol:SingularJacobian |
| exchangers3.eescode | **OK** | Kinsol:Success |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Kinsol:MaxIterations |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | **OK** | Kinsol:Success |
| if_then_else_function.eescode | **OK** | Kinsol:Success |
| include_functions.eescode | **OK** | Kinsol:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | Kinsol:SingularJacobian |
| internal_combustion_engine_cpbar.eescode | FAIL | Kinsol:MaxIterations |
| lookup_demo.eescode | FAIL | Kinsol:EvaluationError |
| orc_co2.eescode | FAIL | Kinsol:SingularJacobian |
| orc_extraction.eescode | FAIL | Kinsol:SingularJacobian |
| orc_r245fa.eescode | **OK** | Kinsol:Success |
| orc_simple.eescode | **OK** | Kinsol:Success |
| piston_compressor.eescode | FAIL | Kinsol:SingularJacobian→Kinsol:SingularJacobian |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Kinsol:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | Kinsol:SingularJacobian→Kinsol:SingularJacobian |
| scroll_compressor.eescode | FAIL | Kinsol:SingularJacobian |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | **OK** | Kinsol:Success |
| turbocompressor_interpolate.eescode | FAIL | Kinsol:EvaluationError |
| water_libr.eescode | **OK** | Kinsol:Success |
| zorlu_heat_pump.eescode | FAIL | Kinsol:SingularJacobian→Kinsol:LineSearchFailed |

### KINSOL picard (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | FAIL | Kinsol:MaxIterations |
| air_screw_compressor.eescode | FAIL | Kinsol:Diverged |
| air_screw_compressor_simple.eescode | FAIL | Kinsol:Diverged |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | FAIL | Kinsol:MaxIterations |
| chemical_equilibrium_octane.eescode | FAIL | Kinsol:Diverged |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | Kinsol:Diverged |
| condenser_wet.eescode | FAIL | Kinsol:Diverged |
| cooling_coil.eescode | FAIL | Kinsol:Diverged |
| cooling_tower.eescode | FAIL | Kinsol:Diverged |
| cooling_tower2.eescode | FAIL | Kinsol:Diverged |
| cpbar.eescode | FAIL | Kinsol:MaxIterations |
| evaporator.eescode | FAIL | Kinsol:Diverged |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | FAIL | Kinsol:Diverged |
| exchangers3.eescode | FAIL | Kinsol:Diverged |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Kinsol:Diverged |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | Kinsol:Diverged |
| if_then_else_function.eescode | FAIL | Kinsol:MaxIterations |
| include_functions.eescode | FAIL | Kinsol:MaxIterations |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | Kinsol:Diverged |
| internal_combustion_engine_cpbar.eescode | FAIL | Kinsol:Diverged |
| lookup_demo.eescode | FAIL | Kinsol:EvaluationError |
| orc_co2.eescode | FAIL | Kinsol:Diverged |
| orc_extraction.eescode | FAIL | Kinsol:Diverged |
| orc_r245fa.eescode | FAIL | Kinsol:Diverged |
| orc_simple.eescode | FAIL | Kinsol:Diverged |
| piston_compressor.eescode | FAIL | Kinsol:MaxIterations |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | FAIL | Kinsol:Diverged |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | Kinsol:Diverged |
| scroll_compressor.eescode | FAIL | Kinsol:Diverged |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | FAIL | Kinsol:Diverged |
| turbocompressor_interpolate.eescode | FAIL | Kinsol:EvaluationError |
| water_libr.eescode | FAIL | Kinsol:Diverged |
| zorlu_heat_pump.eescode | FAIL | Kinsol:Diverged |

### KINSOL fp/Anderson (NO initials)

| File | Status | Pipeline (solver:result) |
|---|:---:|---|
| advanced_features.eescode | **OK** | Kinsol:Success |
| air_screw_compressor.eescode | FAIL | Kinsol:Diverged |
| air_screw_compressor_simple.eescode | FAIL | Kinsol:Diverged |
| boiler_cpbar.eescode | **OK** | — |
| boiler_cpbar2.eescode | **OK** | — |
| chem_equil_dissociation.eescode | **OK** | Kinsol:Success |
| chemical_equilibrium_octane.eescode | FAIL | Kinsol:Diverged |
| compressor_refrigeration_simple.eescode | **OK** | — |
| condenser_3zones.eescode | FAIL | Kinsol:Diverged |
| condenser_wet.eescode | **OK** | Kinsol:Success |
| cooling_coil.eescode | FAIL | Kinsol:MaxIterations |
| cooling_tower.eescode | FAIL | Kinsol:Diverged |
| cooling_tower2.eescode | FAIL | Kinsol:Diverged |
| cpbar.eescode | **OK** | Kinsol:Success |
| evaporator.eescode | **OK** | Kinsol:Success |
| exchangers1.eescode | **OK** | — |
| exchangers2.eescode | **OK** | Kinsol:Success |
| exchangers3.eescode | **OK** | Kinsol:Success |
| heat_pump_MSTh_SB_R10.eescode | FAIL | Kinsol:Diverged |
| humidair1.eescode | **OK** | — |
| humidair2.eescode | FAIL | Kinsol:MaxIterations |
| if_then_else_function.eescode | **OK** | Kinsol:Success |
| include_functions.eescode | **OK** | Kinsol:Success |
| include_functions_lib.eescode | **OK** | — |
| internal_combustion_engine.eescode | FAIL | Kinsol:Diverged |
| internal_combustion_engine_cpbar.eescode | FAIL | Kinsol:LineSearchFailed |
| lookup_demo.eescode | FAIL | Kinsol:EvaluationError |
| orc_co2.eescode | FAIL | Kinsol:Diverged |
| orc_extraction.eescode | FAIL | Kinsol:Diverged |
| orc_r245fa.eescode | FAIL | Kinsol:MaxIterations |
| orc_simple.eescode | FAIL | Kinsol:LineSearchFailed→Kinsol:MaxIterations |
| piston_compressor.eescode | FAIL | Kinsol:LineSearchFailed→Kinsol:MaxIterations |
| pressuredrop.eescode | **OK** | — |
| rankine1.eescode | **OK** | — |
| rankine2.eescode | **OK** | Kinsol:Success |
| refrigeration1.eescode | **OK** | — |
| refrigeration2.eescode | **OK** | — |
| refrigeration3.eescode | **OK** | — |
| refrigeration_compressor.eescode | FAIL | Kinsol:LineSearchFailed→Kinsol:MaxIterations |
| scroll_compressor.eescode | FAIL | Kinsol:Diverged |
| simple_centrifugal_compressor.eescode | **OK** | — |
| turbocompressor.eescode | FAIL | Kinsol:Diverged |
| turbocompressor_interpolate.eescode | FAIL | Kinsol:EvaluationError |
| water_libr.eescode | **OK** | Kinsol:Success |
| zorlu_heat_pump.eescode | FAIL | Kinsol:Diverged |


## Detailed Error Messages

### Default pipeline (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| turbocompressor_interpolate.eescode | Other | 1 | — | Block 4 (size 1, vars: M_r) failed: MaxIterations - [Newton] INTERPOLATE(): lookup table 'lookup 1'  |

### Newton only (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| cooling_tower2.eescode | Singular Jacobian | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: SingularJacobian |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Newton] INTERPOLATE(): lookup table 'lookup 1 |

### TrustRegion only (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| chemical_equilibrium_octane.eescode | Max iterations | 11 | 0.03 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| cooling_tower2.eescode | Max iterations | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: MaxIterations - [TrustRegion] Trus |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [TrustRegion] INTERPOLATE(): lookup table 'loo |

### TrustRegion + Hybrd K=5 (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| chemical_equilibrium_octane.eescode | Max iterations | 11 | 0.00 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| cooling_tower2.eescode | Max iterations | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: MaxIterations - [TrustRegion] Trus |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [TrustRegion] INTERPOLATE(): lookup table 'loo |

### LevenbergMarquardt only (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| air_screw_compressor.eescode | Other | 13 | 0.10 | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: LineSearchFailed - [LevenbergMar |
| air_screw_compressor_simple.eescode | Max iterations | 13 | 0.41 | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: MaxIterations - [LevenbergMarqua |
| chemical_equilibrium_octane.eescode | Other | 11 | 0.02 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: LineSearchFailed - [LevenbergMarquardt] Leve |
| condenser_wet.eescode | Other | 2 | 0.10 | Block 19 (size 2, vars: M_dot_a, M_dot_cd) failed: MaxIterations -  Initial weighted residual //rho/ |
| cooling_tower2.eescode | Singular Jacobian | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: SingularJacobian |
| exchangers3.eescode | Other | 3 | 0.00 | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: LineSearchFailed - [LevenbergMarquardt] Levenb |
| heat_pump_MSTh_SB_R10.eescode | Other | 39 | 0.00 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: LineSearchFailed - [LevenbergMarq |
| orc_extraction.eescode | Other | 21 | 0.00 | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: LineSearchFailed - [Leve |
| scroll_compressor.eescode | Other | 34 | 0.00 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations -  Initial weighted res |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [LevenbergMarquardt] INTERPOLATE(): lookup tab |

### BisectionND only (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| air_screw_compressor.eescode | Other | 13 | — | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: InvalidInput - [BisectionND] Bis |
| air_screw_compressor_simple.eescode | Other | 13 | — | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: InvalidInput - [BisectionND] Bis |
| chem_equil_dissociation.eescode | Other | 14 | — | Block 9 (size 14, vars: x_OH, x_O2, x_O, ...) failed: InvalidInput - [BisectionND] BisectionND: bloc |
| chemical_equilibrium_octane.eescode | Other | 11 | — | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: InvalidInput - [BisectionND] BisectionND: bl |
| condenser_3zones.eescode | Other | 62 | — | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: InvalidInput - [ |
| cooling_coil.eescode | Other | 12 | — | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: InvalidInput - [BisectionND]  |
| cooling_tower.eescode | Other | 11 | — | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: InvalidInput - [BisectionND] Bisec |
| cooling_tower2.eescode | Other | 11 | — | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: InvalidInput - [BisectionND] Bisec |
| cpbar.eescode | Other | 5 | 4.9e+08 | Block 5 (size 5, vars: x, Q_4, e_min, ...) failed: MaxIterations - [BisectionND] BisectionND: max it |
| exchangers2.eescode | Other | 4 | 355.59 | Block 25 (size 4, vars: U, h_w, T_wall, ...) failed: MaxIterations - [BisectionND] BisectionND: max  |
| exchangers3.eescode | Other | 3 | 123803.12 | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: MaxIterations - [BisectionND] BisectionND: max |
| heat_pump_MSTh_SB_R10.eescode | Other | 39 | — | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: InvalidInput - [BisectionND] Bise |
| humidair2.eescode | Other | 5 | 1.97 | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: MaxIterations - [BisectionND] BisectionND: m |
| include_functions.eescode | Other | 3 | — | Block 8 (size 3, vars: T_h_out, T_c_out, Q_dot) failed: MaxIterations - [BisectionND] BisectionND: c |
| internal_combustion_engine_cpbar.eescode | Other | 9 | — | Block 42 (size 9, vars: t_8, c_p_g_78, Q_dot_gw, ...) failed: InvalidInput - [BisectionND] Bisection |
| orc_co2.eescode | Other | 28 | — | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: InvalidInput - [BisectionND] BisectionND: bl |
| orc_extraction.eescode | Other | 21 | — | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: InvalidInput - [Bisectio |
| orc_r245fa.eescode | Other | 8 | 904.08 | Block 51 (size 8, vars: DELTAp_vap_rec, p_ex_vap_rec, p_vap_rec, ...) failed: MaxIterations - [Bisec |
| orc_simple.eescode | Other | 7 | 0.00 | Block 75 (size 7, vars: h_hf_su_tp, T_hf_su_tp, h_hf_ex_tp, ...) failed: MaxIterations - [BisectionN |
| rankine2.eescode | Other | 4 | 8.1e+06 | Block 28 (size 4, vars: W_dot_t_2, W_dot_t_1, M_dot_steam, ...) failed: MaxIterations - [BisectionND |
| scroll_compressor.eescode | Other | 34 | — | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: InvalidInput - [BisectionND] Bisectio |
| turbocompressor.eescode | Other | 9 | — | Block 17 (size 9, vars: h_t_2, w, h_2s, ...) failed: InvalidInput - [BisectionND] BisectionND: block |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [BisectionND] BisectionND: no evaluable point  |
| water_libr.eescode | Other | 3 | 1.02 | Block 18 (size 3, vars: M_dot_libr, M_dot_weak, M_dot_rich) failed: MaxIterations - [BisectionND] Bi |
| zorlu_heat_pump.eescode | Other | 61 | — | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: InvalidInput - [BisectionND]  |

### Homotopy only (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| cooling_tower2.eescode | Other | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: MaxIterations - [Homotopy] Homotop |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Homotopy] INTERPOLATE(): lookup table 'lookup |

### Partitioned only (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| advanced_features.eescode | Other | 2 | — | Block 43 (size 2, vars: st_total, st_diff) failed: MaxIterations -  Initial weighted residual //rho/ |
| air_screw_compressor.eescode | Max iterations | 13 | 1.6e+10 | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: MaxIterations - [Partitioned] Pa |
| air_screw_compressor_simple.eescode | Max iterations | 13 | 5.6e+08 | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: MaxIterations - [Partitioned] Pa |
| chem_equil_dissociation.eescode | Max iterations | 14 | 1.00 | Block 9 (size 14, vars: x_OH, x_O2, x_O, ...) failed: MaxIterations - [Partitioned] Partitioned solv |
| chemical_equilibrium_octane.eescode | Max iterations | 11 | 1.6e+08 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: MaxIterations - [Partitioned] Partitioned so |
| condenser_3zones.eescode | Max iterations | 62 | 3335.53 | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: MaxIterations -  |
| condenser_wet.eescode | Other | 2 | — | Block 19 (size 2, vars: M_dot_a, M_dot_cd) failed: MaxIterations -  Initial weighted residual //rho/ |
| cooling_tower.eescode | Max iterations | 11 | 27486.88 | Block 15 (size 11, vars: t_wb_ex_r, h_a_ex_r, Q_dot_r, ...) failed: MaxIterations - [Partitioned] Pa |
| cpbar.eescode | Max iterations | 5 | 4.9e+08 | Block 5 (size 5, vars: x, Q_4, e_min, ...) failed: MaxIterations - [Partitioned] Partitioned solver: |
| evaporator.eescode | Other | 2 | — | Block 23 (size 2, vars: M_dot_a, M_dot_cd) failed: MaxIterations -  Initial weighted residual //rho/ |
| exchangers3.eescode | Other | 3 | — | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: MaxIterations -  Initial weighted residual //r |
| heat_pump_MSTh_SB_R10.eescode | Max iterations | 39 | 1.8e+158 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: MaxIterations - [Partitioned] Par |
| humidair2.eescode | Max iterations | 5 | 9.8e+08 | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: MaxIterations - [Partitioned] Partitioned so |
| if_then_else_function.eescode | Other | 2 | — | Block 2 (size 2, vars: flag_lam, f_lam) failed: MaxIterations -  Initial weighted residual //rho//_i |
| include_functions.eescode | Other | 3 | — | Block 8 (size 3, vars: T_h_out, T_c_out, Q_dot) failed: MaxIterations -  Initial weighted residual / |
| internal_combustion_engine.eescode | Other | 2 | — | Block 16 (size 2, vars: h_ex_2, h_su_2) failed: MaxIterations -  Initial weighted residual //rho//_i |
| internal_combustion_engine_cpbar.eescode | Other | 2 | — | Block 38 (size 2, vars: t_6, c_p_g_6) failed: MaxIterations -  Initial weighted residual //rho//_inf |
| orc_co2.eescode | Max iterations | 28 | 148224.13 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: MaxIterations - [Partitioned] Partitioned so |
| orc_extraction.eescode | Max iterations | 21 | 4.0e+33 | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: MaxIterations - [Partiti |
| orc_r245fa.eescode | Other | 2 | — | Block 55 (size 2, vars: p_cd_v, h_cd_v) failed: MaxIterations -  Initial weighted residual //rho//_i |
| orc_simple.eescode | Other | 2 | — | Block 53 (size 2, vars: p_cd_v, h_cd_v) failed: MaxIterations -  Initial weighted residual //rho//_i |
| piston_compressor.eescode | Other | 2 | — | Block 27 (size 2, vars: W_dot_loss_0, alpha) failed: MaxIterations -  Initial weighted residual //rh |
| rankine2.eescode | Max iterations | 4 | 1.0e+19 | Block 28 (size 4, vars: W_dot_t_2, W_dot_t_1, M_dot_steam, ...) failed: MaxIterations - [Partitioned |
| refrigeration_compressor.eescode | Other | 2 | — | Block 34 (size 2, vars: W_dot_loss_0, alpha) failed: MaxIterations -  Initial weighted residual //rh |
| scroll_compressor.eescode | Max iterations | 34 | inf | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations - [Partitioned] Partiti |
| turbocompressor_interpolate.eescode | Other | 1 | — | Block 4 (size 1, vars: M_r) failed: MaxIterations |
| water_libr.eescode | Other | 3 | — | Block 18 (size 3, vars: M_dot_libr, M_dot_weak, M_dot_rich) failed: MaxIterations -  Initial weighte |
| zorlu_heat_pump.eescode | Max iterations | 61 | 0.00 | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: MaxIterations - [Partitioned] |

### Default + Tearing (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| turbocompressor_interpolate.eescode | Other | 1 | — | Block 4 (size 1, vars: M_r) failed: MaxIterations - [Newton] INTERPOLATE(): lookup table 'lookup 1'  |

### Default + EquationScaling (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| turbocompressor_interpolate.eescode | Other | 1 | — | Block 4 (size 1, vars: M_r) failed: MaxIterations - [Newton] INTERPOLATE(): lookup table 'lookup 1'  |

### Default pipeline (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| cooling_coil.eescode | Max iterations | 1 | 5.6e+14 | Block 40 (size 1, vars: AU_wet_f) failed: MaxIterations - Newton1D: F changes sign across a jump, no |
| cooling_tower.eescode | Max iterations | 11 | 7.7e+18 | Block 15 (size 11, vars: t_wb_ex_r, h_a_ex_r, Q_dot_r, ...) failed: MaxIterations - [TrustRegion] Tr |
| internal_combustion_engine_cpbar.eescode | Max iterations | 7 | 0.34 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [Newton] Line search failed  |
| lookup_demo.eescode | Other | 1 | — | Block 1 (size 1, vars: h_interp) failed: MaxIterations - [Newton] INTERPOLATE(): lookup table 'data' |
| orc_co2.eescode | Max iterations | 28 | 2.8e+16 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| orc_extraction.eescode | Line search failed | 21 | 1.1e+70 | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: MaxIterations - [Newton] |
| piston_compressor.eescode | Max iterations | 4 | 0.61 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: MaxIterations - [Newton] Line sear |
| refrigeration_compressor.eescode | Max iterations | 4 | 0.16 | Block 43 (size 4, vars: C, epsilon_v_2, V_dot_s, ...) failed: MaxIterations - [Newton] Max iteration |
| scroll_compressor.eescode | Max iterations | 34 | 1.3e+08 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations - [Newton] Line search  |
| turbocompressor_interpolate.eescode | Other | 1 | — | Block 4 (size 1, vars: M_r) failed: MaxIterations - [Newton] INTERPOLATE(): lookup table 'lookup 1'  |

### Newton only (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| chemical_equilibrium_octane.eescode | Max iterations | 11 | 106.67 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: MaxIterations - [Newton] Max iterations (100 |
| cooling_coil.eescode | Line search failed | 12 | 723.28 | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: LineSearchFailed - [Newton] L |
| cooling_tower.eescode | Singular Jacobian | 11 | 2.2e+07 | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: SingularJacobian |
| cooling_tower2.eescode | Singular Jacobian | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: SingularJacobian |
| heat_pump_MSTh_SB_R10.eescode | Max iterations | 39 | 807929.52 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: MaxIterations - [Newton] Max iter |
| internal_combustion_engine.eescode | Singular Jacobian | 5 | 399999.00 | Block 35 (size 5, vars: T_thr_l, gamma_l, P_crit_l, ...) failed: SingularJacobian -  Initial weighte |
| internal_combustion_engine_cpbar.eescode | Max iterations | 7 | 2083.38 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [Newton] Max iterations (100 |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [Newton] INTERPOLATE(): lookup table 'dat |
| orc_co2.eescode | Singular Jacobian | 28 | 491599.19 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: SingularJacobian |
| orc_extraction.eescode | Singular Jacobian | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: SingularJacobian |
| piston_compressor.eescode | Line search failed | 4 | 0.26 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: LineSearchFailed - [Newton] Line s |
| refrigeration_compressor.eescode | Max iterations | 4 | 0.04 | Block 43 (size 4, vars: C, epsilon_v_2, V_dot_s, ...) failed: MaxIterations - [Newton] Max iteration |
| scroll_compressor.eescode | Line search failed | 34 | 2.2e+06 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: LineSearchFailed - [Newton] Line sear |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Newton] INTERPOLATE(): lookup table 'lookup 1 |

### TrustRegion only (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| condenser_3zones.eescode | Other | 62 | 19822.08 | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: LineSearchFailed |
| cooling_coil.eescode | Max iterations | 12 | 0.78 | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: MaxIterations - [TrustRegion] |
| cooling_tower.eescode | Max iterations | 11 | 2.2e+07 | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: MaxIterations - [TrustRegion] Trus |
| cooling_tower2.eescode | Max iterations | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: MaxIterations - [TrustRegion] Trus |
| cpbar.eescode | Max iterations | 5 | 1.5e+08 | Block 5 (size 5, vars: x, Q_4, e_min, ...) failed: MaxIterations - [TrustRegion] Trust region: Max i |
| exchangers3.eescode | Max iterations | 3 | 10003.56 | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: MaxIterations - [TrustRegion] Trust region: Ma |
| heat_pump_MSTh_SB_R10.eescode | Max iterations | 39 | 48338.79 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: MaxIterations - [TrustRegion] Tru |
| humidair2.eescode | Max iterations | 5 | 487.43 | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| internal_combustion_engine.eescode | Max iterations | 5 | 399999.00 | Block 35 (size 5, vars: T_thr_l, gamma_l, P_crit_l, ...) failed: MaxIterations - [TrustRegion] Trust |
| internal_combustion_engine_cpbar.eescode | Max iterations | 7 | 2083.17 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [TrustRegion] INTERPOLATE(): lookup table |
| orc_co2.eescode | Max iterations | 28 | 491599.19 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| orc_extraction.eescode | Max iterations | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: MaxIterations - [TrustRe |
| piston_compressor.eescode | Other | 4 | 0.26 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: LineSearchFailed - [TrustRegion] T |
| rankine2.eescode | Max iterations | 4 | 6.3e+07 | Block 28 (size 4, vars: W_dot_t_2, W_dot_t_1, M_dot_steam, ...) failed: MaxIterations - [TrustRegion |
| refrigeration_compressor.eescode | Other | 4 | 0.04 | Block 43 (size 4, vars: C, epsilon_v_2, V_dot_s, ...) failed: LineSearchFailed - [TrustRegion] Trust |
| scroll_compressor.eescode | Max iterations | 34 | 353.15 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations - [TrustRegion] Trust r |
| turbocompressor.eescode | Max iterations | 9 | 397808.55 | Block 17 (size 9, vars: h_t_2, w, h_2s, ...) failed: MaxIterations - [TrustRegion] Trust region: Max |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [TrustRegion] INTERPOLATE(): lookup table 'loo |
| zorlu_heat_pump.eescode | Max iterations | 61 | 2.7e+06 | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: MaxIterations - [TrustRegion] |

### TrustRegion + Hybrd K=5 (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| condenser_3zones.eescode | Max iterations | 62 | 19795.35 | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: MaxIterations -  |
| cooling_coil.eescode | Max iterations | 12 | 1.75 | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: MaxIterations - [TrustRegion] |
| cooling_tower.eescode | Max iterations | 11 | 2.2e+07 | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: MaxIterations - [TrustRegion] Trus |
| cooling_tower2.eescode | Max iterations | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: MaxIterations - [TrustRegion] Trus |
| cpbar.eescode | Max iterations | 5 | 1.5e+08 | Block 5 (size 5, vars: x, Q_4, e_min, ...) failed: MaxIterations - [TrustRegion] Trust region: Max i |
| exchangers3.eescode | Max iterations | 3 | 5643.17 | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: MaxIterations - [TrustRegion] Trust region: Ma |
| heat_pump_MSTh_SB_R10.eescode | Max iterations | 39 | 86339.54 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: MaxIterations - [TrustRegion] Tru |
| humidair2.eescode | Max iterations | 5 | 0.00 | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| internal_combustion_engine.eescode | Max iterations | 5 | 399999.00 | Block 35 (size 5, vars: T_thr_l, gamma_l, P_crit_l, ...) failed: MaxIterations - [TrustRegion] Trust |
| internal_combustion_engine_cpbar.eescode | Max iterations | 7 | 2083.23 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [TrustRegion] INTERPOLATE(): lookup table |
| orc_co2.eescode | Max iterations | 28 | 491599.19 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| orc_extraction.eescode | Max iterations | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: MaxIterations - [TrustRe |
| orc_r245fa.eescode | Max iterations | 12 | 63048.18 | Block 82 (size 12, vars: rho_hf_su_ev, nu_hf_su_ev, k_hf_su_ev, ...) failed: MaxIterations - [TrustR |
| piston_compressor.eescode | Other | 4 | 0.26 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: LineSearchFailed - [TrustRegion] T |
| rankine2.eescode | Max iterations | 4 | 6.3e+07 | Block 28 (size 4, vars: W_dot_t_2, W_dot_t_1, M_dot_steam, ...) failed: MaxIterations - [TrustRegion |
| scroll_compressor.eescode | Max iterations | 34 | 303658.33 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations - [TrustRegion] Trust r |
| turbocompressor.eescode | Other | 9 | 409656.94 | Block 17 (size 9, vars: h_t_2, w, h_2s, ...) failed: LineSearchFailed - [TrustRegion] Trust region:  |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [TrustRegion] INTERPOLATE(): lookup table 'loo |
| zorlu_heat_pump.eescode | Max iterations | 61 | 2.7e+06 | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: MaxIterations - [TrustRegion] |

### LevenbergMarquardt only (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| air_screw_compressor.eescode | Max iterations | 13 | 0.50 | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: MaxIterations - [LevenbergMarqua |
| air_screw_compressor_simple.eescode | Max iterations | 13 | 0.41 | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: MaxIterations - [LevenbergMarqua |
| chemical_equilibrium_octane.eescode | Other | 11 | 0.01 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: LineSearchFailed - [LevenbergMarquardt] Leve |
| condenser_3zones.eescode | Max iterations | 62 | 948.09 | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: MaxIterations -  |
| condenser_wet.eescode | Other | 2 | 0.10 | Block 19 (size 2, vars: M_dot_a, M_dot_cd) failed: MaxIterations -  Initial weighted residual //rho/ |
| cooling_coil.eescode | Max iterations | 12 | 56.36 | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: MaxIterations - [LevenbergMar |
| cooling_tower.eescode | Singular Jacobian | 11 | 2.2e+07 | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: SingularJacobian |
| cooling_tower2.eescode | Singular Jacobian | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: SingularJacobian |
| exchangers3.eescode | Max iterations | 3 | 5968.23 | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: MaxIterations - [LevenbergMarquardt] Levenberg |
| heat_pump_MSTh_SB_R10.eescode | Max iterations | 39 | 1670.76 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: MaxIterations - [LevenbergMarquar |
| humidair2.eescode | Max iterations | 5 | 0.01 | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: MaxIterations - [LevenbergMarquardt] Levenbe |
| internal_combustion_engine.eescode | Singular Jacobian | 5 | 399999.00 | Block 35 (size 5, vars: T_thr_l, gamma_l, P_crit_l, ...) failed: SingularJacobian -  Initial weighte |
| internal_combustion_engine_cpbar.eescode | Other | 7 | 0.33 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: LineSearchFailed - [LevenbergMarquardt] Leve |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [LevenbergMarquardt] INTERPOLATE(): looku |
| orc_co2.eescode | Singular Jacobian | 28 | 491599.19 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: SingularJacobian |
| orc_extraction.eescode | Singular Jacobian | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: SingularJacobian |
| orc_r245fa.eescode | Max iterations | 6 | 5.09 | Block 59 (size 6, vars: h_cf_ex_tp, T_cf_ex_tp, h_cf_ex_cd, ...) failed: MaxIterations - [LevenbergM |
| orc_simple.eescode | Other | 6 | 1.79 | Block 57 (size 6, vars: h_cf_ex_tp, T_cf_ex_tp, h_cf_ex_cd, ...) failed: MaxIterations -  Initial we |
| piston_compressor.eescode | Max iterations | 4 | 0.26 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: MaxIterations - [LevenbergMarquard |
| refrigeration_compressor.eescode | Max iterations | 4 | 0.04 | Block 43 (size 4, vars: C, epsilon_v_2, V_dot_s, ...) failed: MaxIterations - [LevenbergMarquardt] L |
| scroll_compressor.eescode | Max iterations | 34 | 10221.41 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations - [LevenbergMarquardt]  |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [LevenbergMarquardt] INTERPOLATE(): lookup tab |
| zorlu_heat_pump.eescode | Other | 61 | 249549.35 | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: LineSearchFailed - [Levenberg |

### BisectionND only (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| air_screw_compressor.eescode | Other | 13 | — | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: InvalidInput - [BisectionND] Bis |
| air_screw_compressor_simple.eescode | Other | 13 | — | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: InvalidInput - [BisectionND] Bis |
| chem_equil_dissociation.eescode | Other | 14 | — | Block 9 (size 14, vars: x_OH, x_O2, x_O, ...) failed: InvalidInput - [BisectionND] BisectionND: bloc |
| chemical_equilibrium_octane.eescode | Other | 11 | — | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: InvalidInput - [BisectionND] BisectionND: bl |
| condenser_3zones.eescode | Other | 62 | — | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: InvalidInput - [ |
| cooling_coil.eescode | Other | 12 | — | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: InvalidInput - [BisectionND]  |
| cooling_tower.eescode | Other | 11 | — | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: InvalidInput - [BisectionND] Bisec |
| cooling_tower2.eescode | Other | 11 | — | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: InvalidInput - [BisectionND] Bisec |
| cpbar.eescode | Other | 5 | 1.5e+08 | Block 5 (size 5, vars: x, Q_4, e_min, ...) failed: MaxIterations - [BisectionND] BisectionND: max it |
| exchangers2.eescode | Other | 4 | 4.4e+12 | Block 25 (size 4, vars: U, h_w, T_wall, ...) failed: MaxIterations - [BisectionND] BisectionND: max  |
| exchangers3.eescode | Other | 3 | 4.3e+09 | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: MaxIterations - [BisectionND] BisectionND: max |
| heat_pump_MSTh_SB_R10.eescode | Other | 39 | — | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: InvalidInput - [BisectionND] Bise |
| humidair2.eescode | Other | 5 | 9930.00 | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: MaxIterations - [BisectionND] BisectionND: m |
| include_functions.eescode | Other | 3 | — | Block 8 (size 3, vars: T_h_out, T_c_out, Q_dot) failed: MaxIterations - [BisectionND] BisectionND: c |
| internal_combustion_engine.eescode | Other | 5 | 1130.14 | Block 35 (size 5, vars: T_thr_l, gamma_l, P_crit_l, ...) failed: MaxIterations - [BisectionND] Bisec |
| internal_combustion_engine_cpbar.eescode | Other | 7 | 2078.40 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [BisectionND] BisectionND: m |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [BisectionND] BisectionND: no evaluable p |
| orc_co2.eescode | Other | 28 | — | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: InvalidInput - [BisectionND] BisectionND: bl |
| orc_extraction.eescode | Other | 21 | — | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: InvalidInput - [Bisectio |
| orc_r245fa.eescode | Other | 8 | 1930.21 | Block 51 (size 8, vars: DELTAp_vap_rec, p_ex_vap_rec, p_vap_rec, ...) failed: MaxIterations - [Bisec |
| orc_simple.eescode | Other | 8 | 3417.88 | Block 49 (size 8, vars: DELTAp_vap_rec, p_ex_vap_rec, p_vap_rec, ...) failed: MaxIterations - [Bisec |
| piston_compressor.eescode | Other | 4 | 0.27 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: MaxIterations - [BisectionND] Bise |
| rankine2.eescode | Other | 4 | 6.3e+07 | Block 28 (size 4, vars: W_dot_t_2, W_dot_t_1, M_dot_steam, ...) failed: MaxIterations - [BisectionND |
| refrigeration_compressor.eescode | Other | 2 | 310.04 | Block 34 (size 2, vars: W_dot_loss_0, alpha) failed: MaxIterations - [BisectionND] BisectionND: max  |
| scroll_compressor.eescode | Other | 34 | — | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: InvalidInput - [BisectionND] Bisectio |
| turbocompressor.eescode | Other | 9 | — | Block 17 (size 9, vars: h_t_2, w, h_2s, ...) failed: InvalidInput - [BisectionND] BisectionND: block |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [BisectionND] BisectionND: no evaluable point  |
| water_libr.eescode | Other | 3 | 1.02 | Block 18 (size 3, vars: M_dot_libr, M_dot_weak, M_dot_rich) failed: MaxIterations - [BisectionND] Bi |
| zorlu_heat_pump.eescode | Other | 61 | — | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: InvalidInput - [BisectionND]  |

### Homotopy only (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| air_screw_compressor.eescode | Other | 13 | 423051.58 | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: MaxIterations - [Homotopy] Homot |
| chemical_equilibrium_octane.eescode | Other | 11 | 232.29 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: MaxIterations - [Homotopy] Homotopy: did not |
| cooling_coil.eescode | CoolProp error | 1 | 5.6e+14 | Block 40 (size 1, vars: AU_wet_f) failed: MaxIterations - Newton1D: F changes sign across a jump, no |
| cooling_tower.eescode | Other | 11 | 2.2e+07 | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: MaxIterations - [Homotopy] Homotop |
| cooling_tower2.eescode | Other | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: MaxIterations - [Homotopy] Homotop |
| heat_pump_MSTh_SB_R10.eescode | Other | 39 | 3.4e+06 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: MaxIterations - [Homotopy] Homoto |
| internal_combustion_engine.eescode | Other | 5 | 399999.00 | Block 35 (size 5, vars: T_thr_l, gamma_l, P_crit_l, ...) failed: MaxIterations - [Homotopy] Homotopy |
| internal_combustion_engine_cpbar.eescode | Other | 7 | 780972.91 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [Homotopy] Homotopy: did not |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [Homotopy] INTERPOLATE(): lookup table 'd |
| orc_co2.eescode | Other | 28 | 491599.19 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: MaxIterations - [Homotopy] Homotopy: did not |
| orc_extraction.eescode | Other | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: MaxIterations - [Homotop |
| scroll_compressor.eescode | Other | 34 | 3.8e+07 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations - [Homotopy] Homotopy:  |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Homotopy] INTERPOLATE(): lookup table 'lookup |
| zorlu_heat_pump.eescode | Other | 61 | 2.0e+07 | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: MaxIterations - [Homotopy] Ho |

### Partitioned only (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| advanced_features.eescode | Other | 2 | — | Block 43 (size 2, vars: st_total, st_diff) failed: MaxIterations -  Initial weighted residual //rho/ |
| air_screw_compressor.eescode | Max iterations | 13 | 1.1e+12 | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: MaxIterations - [Partitioned] Pa |
| air_screw_compressor_simple.eescode | Max iterations | 13 | 5.6e+08 | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: MaxIterations - [Partitioned] Pa |
| chem_equil_dissociation.eescode | Max iterations | 14 | 1.00 | Block 9 (size 14, vars: x_OH, x_O2, x_O, ...) failed: MaxIterations - [Partitioned] Partitioned solv |
| chemical_equilibrium_octane.eescode | Max iterations | 11 | 1.6e+08 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: MaxIterations - [Partitioned] Partitioned so |
| condenser_3zones.eescode | Max iterations | 62 | 1.4e+07 | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: MaxIterations -  |
| condenser_wet.eescode | Other | 2 | — | Block 19 (size 2, vars: M_dot_a, M_dot_cd) failed: MaxIterations -  Initial weighted residual //rho/ |
| cooling_coil.eescode | Max iterations | 12 | 3.6e+08 | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: MaxIterations - [Partitioned] |
| cooling_tower.eescode | Max iterations | 11 | 7.7e+18 | Block 15 (size 11, vars: t_wb_ex_r, h_a_ex_r, Q_dot_r, ...) failed: MaxIterations - [Partitioned] Pa |
| cpbar.eescode | Max iterations | 5 | 1.5e+08 | Block 5 (size 5, vars: x, Q_4, e_min, ...) failed: MaxIterations - [Partitioned] Partitioned solver: |
| evaporator.eescode | Other | 2 | — | Block 23 (size 2, vars: M_dot_a, M_dot_cd) failed: MaxIterations -  Initial weighted residual //rho/ |
| exchangers3.eescode | Other | 3 | — | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: MaxIterations -  Initial weighted residual //r |
| heat_pump_MSTh_SB_R10.eescode | Max iterations | 39 | 3.1e+82 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: MaxIterations - [Partitioned] Par |
| humidair2.eescode | Max iterations | 5 | 6.7e+09 | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: MaxIterations - [Partitioned] Partitioned so |
| if_then_else_function.eescode | Other | 2 | — | Block 2 (size 2, vars: flag_lam, f_lam) failed: MaxIterations -  Initial weighted residual //rho//_i |
| include_functions.eescode | Other | 3 | — | Block 8 (size 3, vars: T_h_out, T_c_out, Q_dot) failed: MaxIterations -  Initial weighted residual / |
| internal_combustion_engine.eescode | Other | 2 | — | Block 16 (size 2, vars: h_ex_2, h_su_2) failed: MaxIterations -  Initial weighted residual //rho//_i |
| internal_combustion_engine_cpbar.eescode | Max iterations | 7 | 1.9e+08 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [Partitioned] Partitioned so |
| lookup_demo.eescode | Other | 1 | — | Block 1 (size 1, vars: h_interp) failed: MaxIterations |
| orc_co2.eescode | Max iterations | 28 | 2.8e+16 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: MaxIterations - [Partitioned] Partitioned so |
| orc_extraction.eescode | Max iterations | 21 | 1.0e+100 | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: MaxIterations - [Partiti |
| orc_r245fa.eescode | Other | 2 | — | Block 55 (size 2, vars: p_cd_v, h_cd_v) failed: MaxIterations -  Initial weighted residual //rho//_i |
| orc_simple.eescode | Other | 2 | — | Block 53 (size 2, vars: p_cd_v, h_cd_v) failed: MaxIterations -  Initial weighted residual //rho//_i |
| piston_compressor.eescode | Max iterations | 4 | 0.61 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: MaxIterations - [Partitioned] Part |
| rankine2.eescode | Max iterations | 4 | 6.6e+19 | Block 28 (size 4, vars: W_dot_t_2, W_dot_t_1, M_dot_steam, ...) failed: MaxIterations - [Partitioned |
| refrigeration_compressor.eescode | Other | 2 | — | Block 34 (size 2, vars: W_dot_loss_0, alpha) failed: MaxIterations -  Initial weighted residual //rh |
| scroll_compressor.eescode | Max iterations | 34 | inf | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations - [Partitioned] Partiti |
| turbocompressor.eescode | Max iterations | 9 | 4.0e+06 | Block 17 (size 9, vars: h_t_2, w, h_2s, ...) failed: MaxIterations - [Partitioned] Partitioned solve |
| turbocompressor_interpolate.eescode | Other | 1 | — | Block 4 (size 1, vars: M_r) failed: MaxIterations |
| water_libr.eescode | Other | 3 | — | Block 18 (size 3, vars: M_dot_libr, M_dot_weak, M_dot_rich) failed: MaxIterations -  Initial weighte |
| zorlu_heat_pump.eescode | Max iterations | 61 | 1.6e+06 | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: MaxIterations - [Partitioned] |

### Default + Tearing (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| cooling_coil.eescode | Max iterations | 1 | 5.6e+14 | Block 40 (size 1, vars: AU_wet_f) failed: MaxIterations - Newton1D: F changes sign across a jump, no |
| cooling_tower.eescode | Max iterations | 11 | 7.7e+18 | Block 15 (size 11, vars: t_wb_ex_r, h_a_ex_r, Q_dot_r, ...) failed: MaxIterations - Tearing: singula |
| internal_combustion_engine_cpbar.eescode | Max iterations | 7 | 0.34 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - Tearing: singular Schur comp |
| lookup_demo.eescode | Other | 1 | — | Block 1 (size 1, vars: h_interp) failed: MaxIterations - [Newton] INTERPOLATE(): lookup table 'data' |
| orc_co2.eescode | Max iterations | 28 | 2.8e+16 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: MaxIterations - Tearing: singular Schur comp |
| orc_extraction.eescode | Line search failed | 21 | 1.1e+70 | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: MaxIterations - Tearing: |
| piston_compressor.eescode | Max iterations | 4 | 0.61 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: MaxIterations - Tearing: singular  |
| refrigeration_compressor.eescode | Max iterations | 4 | 0.16 | Block 43 (size 4, vars: C, epsilon_v_2, V_dot_s, ...) failed: MaxIterations - Tearing: singular Schu |
| scroll_compressor.eescode | Max iterations | 34 | 1.3e+08 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations - Tearing: singular Sch |
| turbocompressor_interpolate.eescode | Other | 1 | — | Block 4 (size 1, vars: M_r) failed: MaxIterations - [Newton] INTERPOLATE(): lookup table 'lookup 1'  |

### Default + EquationScaling (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| cooling_coil.eescode | Timeout | 12 | 469.13 | Solve stopped: timeout, the time budget is used up (timeoutSeconds = 30) in block 35 |
| cooling_tower.eescode | Max iterations | 11 | 7.7e+18 | Block 15 (size 11, vars: t_wb_ex_r, h_a_ex_r, Q_dot_r, ...) failed: MaxIterations - [TrustRegion] Tr |
| heat_pump_MSTh_SB_R10.eescode | Max iterations | 39 | 1.4e+08 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: MaxIterations - [Newton] Line sea |
| internal_combustion_engine_cpbar.eescode | Max iterations | 7 | 1.7e+07 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [Newton] Line search failed  |
| lookup_demo.eescode | Other | 1 | — | Block 1 (size 1, vars: h_interp) failed: MaxIterations - [Newton] INTERPOLATE(): lookup table 'data' |
| orc_co2.eescode | Max iterations | 28 | 2.8e+16 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: MaxIterations - [TrustRegion] Trust region:  |
| orc_extraction.eescode | Line search failed | 21 | 1.1e+70 | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: MaxIterations - [Newton] |
| piston_compressor.eescode | Max iterations | 4 | 0.61 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: MaxIterations - [Newton] Max itera |
| refrigeration_compressor.eescode | Max iterations | 4 | 0.16 | Block 43 (size 4, vars: C, epsilon_v_2, V_dot_s, ...) failed: MaxIterations - [Newton] Max iteration |
| scroll_compressor.eescode | Max iterations | 34 | 613528.84 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: MaxIterations - [Newton] Line search  |
| turbocompressor_interpolate.eescode | Other | 1 | — | Block 4 (size 1, vars: M_r) failed: MaxIterations - [Newton] INTERPOLATE(): lookup table 'lookup 1'  |

### Try Harder (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Newton] INTERPOLATE(): lookup table 'lookup 1 |

### Try Harder (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| cooling_coil.eescode | Line search failed | 1 | 5.6e+14 | Block 40 (size 1, vars: AU_wet_f) failed: LineSearchFailed - [Newton] Line search failed at iteratio |
| internal_combustion_engine_cpbar.eescode | Max iterations | 7 | 2083.38 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [Newton] Max iterations (100 |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [Newton] INTERPOLATE(): lookup table 'dat |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Newton] INTERPOLATE(): lookup table 'lookup 1 |

### KINSOL linesearch (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| air_screw_compressor_simple.eescode | Other | 13 | 238148.11 | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: LineSearchFailed - [Kinsol] KINS |
| chemical_equilibrium_octane.eescode | Other | 11 | 0.04 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: MaxIterations - [Kinsol] KINSOL(LS): max ite |
| cooling_tower2.eescode | Singular Jacobian | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: SingularJacobian - [Kinsol] KINSOL |
| exchangers2.eescode | Singular Jacobian | 4 | 0.00 | Block 25 (size 4, vars: U, h_w, T_wall, ...) failed: SingularJacobian - [Kinsol] KINSOL(LS): singula |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Kinsol] KINSOL: INTERPOLATE(): lookup table ' |

### KINSOL picard (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| advanced_features.eescode | Other | 2 | 3.1e+90 | Block 43 (size 2, vars: st_total, st_diff) failed: MaxIterations - [Kinsol] KINSOL(Picard): max iter |
| air_screw_compressor.eescode | Diverged | 13 | inf | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: Diverged - [Kinsol] KINSOL(Picar |
| air_screw_compressor_simple.eescode | Diverged | 13 | inf | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: Diverged - [Kinsol] KINSOL(Picar |
| chem_equil_dissociation.eescode | Other | 14 | 7.3e+148 | Block 9 (size 14, vars: x_OH, x_O2, x_O, ...) failed: MaxIterations - [Kinsol] KINSOL(Picard): max i |
| chemical_equilibrium_octane.eescode | Diverged | 11 | inf | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual |
| condenser_3zones.eescode | Diverged | 62 | inf | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: Diverged - [Kins |
| condenser_wet.eescode | Diverged | 2 | inf | Block 19 (size 2, vars: M_dot_a, M_dot_cd) failed: Diverged - [Kinsol] KINSOL(Picard): residual beca |
| cooling_tower.eescode | Diverged | 11 | — | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: Diverged - [Kinsol] KINSOL(Picard) |
| cooling_tower2.eescode | Diverged | 11 | — | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: Diverged - [Kinsol] KINSOL(Picard) |
| cpbar.eescode | Diverged | 5 | inf | Block 5 (size 5, vars: x, Q_4, e_min, ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual beca |
| evaporator.eescode | Diverged | 2 | inf | Block 23 (size 2, vars: M_dot_a, M_dot_cd) failed: Diverged - [Kinsol] KINSOL(Picard): residual beca |
| exchangers2.eescode | Diverged | 4 | inf | Block 25 (size 4, vars: U, h_w, T_wall, ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual be |
| exchangers3.eescode | Diverged | 3 | inf | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: Diverged - [Kinsol] KINSOL(Picard): residual b |
| heat_pump_MSTh_SB_R10.eescode | Diverged | 39 | inf | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: Diverged - [Kinsol] KINSOL(Picard |
| humidair2.eescode | Diverged | 5 | inf | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual |
| if_then_else_function.eescode | Other | 2 | 3.3e+88 | Block 2 (size 2, vars: flag_lam, f_lam) failed: MaxIterations - [Kinsol] KINSOL(Picard): max iterati |
| include_functions.eescode | Other | 3 | 4.8e+94 | Block 8 (size 3, vars: T_h_out, T_c_out, Q_dot) failed: MaxIterations - [Kinsol] KINSOL(Picard): max |
| orc_co2.eescode | Diverged | 28 | inf | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual |
| orc_extraction.eescode | Diverged | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: Diverged - [Kinsol] KINS |
| orc_r245fa.eescode | Diverged | 8 | inf | Block 51 (size 8, vars: DELTAp_vap_rec, p_ex_vap_rec, p_vap_rec, ...) failed: Diverged - [Kinsol] KI |
| orc_simple.eescode | Diverged | 7 | — | Block 75 (size 7, vars: h_hf_su_tp, T_hf_su_tp, h_hf_ex_tp, ...) failed: Diverged - [Kinsol] KINSOL( |
| rankine2.eescode | Diverged | 4 | inf | Block 28 (size 4, vars: W_dot_t_2, W_dot_t_1, M_dot_steam, ...) failed: Diverged - [Kinsol] KINSOL(P |
| scroll_compressor.eescode | Diverged | 34 | inf | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: Diverged - [Kinsol] KINSOL(Picard): r |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Kinsol] KINSOL(Picard): INTERPOLATE(): lookup |
| water_libr.eescode | Diverged | 3 | inf | Block 18 (size 3, vars: M_dot_libr, M_dot_weak, M_dot_rich) failed: Diverged - [Kinsol] KINSOL(Picar |
| zorlu_heat_pump.eescode | Diverged | 61 | inf | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: Diverged - [Kinsol] KINSOL(Pi |

### KINSOL fp/Anderson (with initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| air_screw_compressor.eescode | Diverged | 13 | inf | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: Diverged - [Kinsol] KINSOL(FP):  |
| air_screw_compressor_simple.eescode | Diverged | 13 | inf | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: Diverged - [Kinsol] KINSOL(FP):  |
| chemical_equilibrium_octane.eescode | Diverged | 11 | — | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: Diverged - [Kinsol] KINSOL(FP): residual bec |
| condenser_3zones.eescode | Diverged | 62 | inf | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: Diverged - [Kins |
| cooling_tower.eescode | Diverged | 11 | — | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: Diverged - [Kinsol] KINSOL(FP): re |
| cooling_tower2.eescode | Diverged | 11 | — | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: Diverged - [Kinsol] KINSOL(FP): re |
| heat_pump_MSTh_SB_R10.eescode | Diverged | 39 | inf | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: Diverged - [Kinsol] KINSOL(FP): r |
| orc_co2.eescode | Diverged | 28 | inf | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: Diverged - [Kinsol] KINSOL(FP): residual bec |
| orc_extraction.eescode | Diverged | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: Diverged - [Kinsol] KINS |
| orc_r245fa.eescode | Other | 8 | 2.6e+102 | Block 51 (size 8, vars: DELTAp_vap_rec, p_ex_vap_rec, p_vap_rec, ...) failed: MaxIterations - [Kinso |
| scroll_compressor.eescode | Diverged | 34 | — | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: Diverged - [Kinsol] KINSOL(FP): resid |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Kinsol] KINSOL(FP): initial evaluation failed |
| zorlu_heat_pump.eescode | Diverged | 61 | inf | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: Diverged - [Kinsol] KINSOL(FP |

### KINSOL linesearch (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| air_screw_compressor.eescode | Other | 13 | 4079.83 | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: LineSearchFailed - [Kinsol] KINS |
| air_screw_compressor_simple.eescode | Other | 13 | 238148.11 | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: LineSearchFailed - [Kinsol] KINS |
| chemical_equilibrium_octane.eescode | Other | 11 | 106.44 | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: MaxIterations - [Kinsol] KINSOL(LS): max ite |
| condenser_3zones.eescode | Singular Jacobian | 62 | 254477.70 | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: SingularJacobian |
| cooling_coil.eescode | Other | 12 | 413.83 | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: LineSearchFailed - [Kinsol] K |
| cooling_tower.eescode | Singular Jacobian | 11 | 2.2e+07 | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: SingularJacobian - [Kinsol] KINSOL |
| cooling_tower2.eescode | Singular Jacobian | 11 | 2.2e+07 | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: SingularJacobian - [Kinsol] KINSOL |
| exchangers2.eescode | Singular Jacobian | 4 | 272048.58 | Block 25 (size 4, vars: U, h_w, T_wall, ...) failed: SingularJacobian - [Kinsol] KINSOL(LS): singula |
| heat_pump_MSTh_SB_R10.eescode | Other | 39 | 807900.50 | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: MaxIterations - [Kinsol] KINSOL(L |
| internal_combustion_engine.eescode | Singular Jacobian | 5 | 399999.00 | Block 35 (size 5, vars: T_thr_l, gamma_l, P_crit_l, ...) failed: SingularJacobian - [Kinsol] KINSOL( |
| internal_combustion_engine_cpbar.eescode | Other | 7 | 2083.36 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: MaxIterations - [Kinsol] KINSOL(LS): max ite |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [Kinsol] KINSOL: INTERPOLATE(): lookup ta |
| orc_co2.eescode | Singular Jacobian | 28 | 491599.19 | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: SingularJacobian - [Kinsol] KINSOL(LS): sing |
| orc_extraction.eescode | Singular Jacobian | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: SingularJacobian - [Kins |
| piston_compressor.eescode | Singular Jacobian | 4 | 0.94 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: SingularJacobian - [Kinsol] KINSOL |
| refrigeration_compressor.eescode | Singular Jacobian | 4 | 0.89 | Block 43 (size 4, vars: C, epsilon_v_2, V_dot_s, ...) failed: SingularJacobian - [Kinsol] KINSOL(LS) |
| scroll_compressor.eescode | Singular Jacobian | 34 | 3.9e+07 | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: SingularJacobian - [Kinsol] KINSOL(LS |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Kinsol] KINSOL: INTERPOLATE(): lookup table ' |
| zorlu_heat_pump.eescode | Other | 61 | 20343.15 | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: LineSearchFailed - [Kinsol] K |

### KINSOL picard (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| advanced_features.eescode | Other | 2 | 3.1e+90 | Block 43 (size 2, vars: st_total, st_diff) failed: MaxIterations - [Kinsol] KINSOL(Picard): max iter |
| air_screw_compressor.eescode | Diverged | 13 | inf | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: Diverged - [Kinsol] KINSOL(Picar |
| air_screw_compressor_simple.eescode | Diverged | 13 | inf | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: Diverged - [Kinsol] KINSOL(Picar |
| chem_equil_dissociation.eescode | Other | 14 | 7.3e+148 | Block 9 (size 14, vars: x_OH, x_O2, x_O, ...) failed: MaxIterations - [Kinsol] KINSOL(Picard): max i |
| chemical_equilibrium_octane.eescode | Diverged | 11 | — | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual |
| condenser_3zones.eescode | Diverged | 62 | inf | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: Diverged - [Kins |
| condenser_wet.eescode | Diverged | 2 | inf | Block 19 (size 2, vars: M_dot_a, M_dot_cd) failed: Diverged - [Kinsol] KINSOL(Picard): residual beca |
| cooling_coil.eescode | Diverged | 12 | inf | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: Diverged - [Kinsol] KINSOL(Pi |
| cooling_tower.eescode | Diverged | 11 | — | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: Diverged - [Kinsol] KINSOL(Picard) |
| cooling_tower2.eescode | Diverged | 11 | — | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: Diverged - [Kinsol] KINSOL(Picard) |
| cpbar.eescode | Other | 5 | 3.9e+97 | Block 5 (size 5, vars: x, Q_4, e_min, ...) failed: MaxIterations - [Kinsol] KINSOL(Picard): max iter |
| evaporator.eescode | Diverged | 2 | inf | Block 23 (size 2, vars: M_dot_a, M_dot_cd) failed: Diverged - [Kinsol] KINSOL(Picard): residual beca |
| exchangers2.eescode | Diverged | 4 | inf | Block 25 (size 4, vars: U, h_w, T_wall, ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual be |
| exchangers3.eescode | Diverged | 3 | inf | Block 7 (size 3, vars: T_w_ex, T_w_bar, cp_w) failed: Diverged - [Kinsol] KINSOL(Picard): residual b |
| heat_pump_MSTh_SB_R10.eescode | Diverged | 39 | inf | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: Diverged - [Kinsol] KINSOL(Picard |
| humidair2.eescode | Diverged | 5 | inf | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual |
| if_then_else_function.eescode | Other | 2 | 3.3e+88 | Block 2 (size 2, vars: flag_lam, f_lam) failed: MaxIterations - [Kinsol] KINSOL(Picard): max iterati |
| include_functions.eescode | Other | 3 | 4.8e+94 | Block 8 (size 3, vars: T_h_out, T_c_out, Q_dot) failed: MaxIterations - [Kinsol] KINSOL(Picard): max |
| internal_combustion_engine.eescode | Diverged | 2 | inf | Block 16 (size 2, vars: h_ex_2, h_su_2) failed: Diverged - [Kinsol] KINSOL(Picard): residual became  |
| internal_combustion_engine_cpbar.eescode | Diverged | 7 | inf | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [Kinsol] KINSOL(Picard): INTERPOLATE(): l |
| orc_co2.eescode | Diverged | 28 | — | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual |
| orc_extraction.eescode | Diverged | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: Diverged - [Kinsol] KINS |
| orc_r245fa.eescode | Diverged | 8 | inf | Block 51 (size 8, vars: DELTAp_vap_rec, p_ex_vap_rec, p_vap_rec, ...) failed: Diverged - [Kinsol] KI |
| orc_simple.eescode | Diverged | 8 | — | Block 49 (size 8, vars: DELTAp_vap_rec, p_ex_vap_rec, p_vap_rec, ...) failed: Diverged - [Kinsol] KI |
| piston_compressor.eescode | Other | 4 | 5.0e+92 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: MaxIterations - [Kinsol] KINSOL(Pi |
| rankine2.eescode | Diverged | 4 | inf | Block 28 (size 4, vars: W_dot_t_2, W_dot_t_1, M_dot_steam, ...) failed: Diverged - [Kinsol] KINSOL(P |
| refrigeration_compressor.eescode | Diverged | 2 | inf | Block 34 (size 2, vars: W_dot_loss_0, alpha) failed: Diverged - [Kinsol] KINSOL(Picard): residual be |
| scroll_compressor.eescode | Diverged | 34 | inf | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: Diverged - [Kinsol] KINSOL(Picard): r |
| turbocompressor.eescode | Diverged | 9 | inf | Block 17 (size 9, vars: h_t_2, w, h_2s, ...) failed: Diverged - [Kinsol] KINSOL(Picard): residual be |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Kinsol] KINSOL(Picard): INTERPOLATE(): lookup |
| water_libr.eescode | Diverged | 3 | inf | Block 18 (size 3, vars: M_dot_libr, M_dot_weak, M_dot_rich) failed: Diverged - [Kinsol] KINSOL(Picar |
| zorlu_heat_pump.eescode | Diverged | 61 | inf | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: Diverged - [Kinsol] KINSOL(Pi |

### KINSOL fp/Anderson (NO initials)

| File | Category | Block | Residual | Error (truncated) |
|---|---|---:|---:|---|
| air_screw_compressor.eescode | Diverged | 13 | inf | Block 13 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: Diverged - [Kinsol] KINSOL(FP):  |
| air_screw_compressor_simple.eescode | Diverged | 13 | inf | Block 14 (size 13, vars: v_thr_leak, s_ex, h_thr_leak, ...) failed: Diverged - [Kinsol] KINSOL(FP):  |
| chemical_equilibrium_octane.eescode | Diverged | 11 | — | Block 17 (size 11, vars: y_NO, y_N2, y_O2, ...) failed: Diverged - [Kinsol] KINSOL(FP): residual bec |
| condenser_3zones.eescode | Diverged | 62 | inf | Block 38 (size 62, vars: t_r_ex_cd_sh, M_dot_cf_cd_sh, H_dot_cf_cd_sh, ...) failed: Diverged - [Kins |
| cooling_coil.eescode | Other | 12 | 6.2e+14 | Block 35 (size 12, vars: T_cd, M_dot_cd, C_dot_min_wet_f, ...) failed: MaxIterations - [Kinsol] KINS |
| cooling_tower.eescode | Diverged | 11 | — | Block 14 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: Diverged - [Kinsol] KINSOL(FP): re |
| cooling_tower2.eescode | Diverged | 11 | — | Block 12 (size 11, vars: C_dot_max_f, omega_f, AU_f, ...) failed: Diverged - [Kinsol] KINSOL(FP): re |
| heat_pump_MSTh_SB_R10.eescode | Diverged | 39 | inf | Block 13 (size 39, vars: Q_dot_rech, P_ex_cp, v_ex_1, ...) failed: Diverged - [Kinsol] KINSOL(FP): r |
| humidair2.eescode | Other | 5 | 11867.60 | Block 8 (size 5, vars: w_su, v_a_su, T_su, ...) failed: MaxIterations - [Kinsol] KINSOL(FP): max ite |
| internal_combustion_engine.eescode | Diverged | 5 | inf | Block 35 (size 5, vars: T_thr_l, gamma_l, P_crit_l, ...) failed: Diverged - [Kinsol] KINSOL(FP): res |
| internal_combustion_engine_cpbar.eescode | Other | 7 | 0.00 | Block 22 (size 7, vars: v_4, p_4, W_dot_p, ...) failed: LineSearchFailed - [Kinsol] the block conver |
| lookup_demo.eescode | Evaluation error | 1 | — | Block 1 (size 1, vars: h_interp) failed: EvaluationError - [Kinsol] KINSOL(FP): initial evaluation f |
| orc_co2.eescode | Diverged | 28 | — | Block 77 (size 28, vars: T[5], T[4], T[3], ...) failed: Diverged - [Kinsol] KINSOL(FP): residual bec |
| orc_extraction.eescode | Diverged | 21 | inf | Block 40 (size 21, vars: P_f_in3_exp, w_in_4_exp, v_f_in3_exp, ...) failed: Diverged - [Kinsol] KINS |
| orc_r245fa.eescode | Other | 6 | 177624.64 | Block 59 (size 6, vars: h_cf_ex_tp, T_cf_ex_tp, h_cf_ex_cd, ...) failed: MaxIterations - [Kinsol] KI |
| orc_simple.eescode | Other | 6 | 213.94 | Block 57 (size 6, vars: h_cf_ex_tp, T_cf_ex_tp, h_cf_ex_cd, ...) failed: MaxIterations - [Kinsol] KI |
| piston_compressor.eescode | Other | 4 | 0.61 | Block 19 (size 4, vars: epsilon_v_1, C, epsilon_v_2, ...) failed: MaxIterations - [Kinsol] KINSOL(FP |
| refrigeration_compressor.eescode | Other | 4 | 0.16 | Block 43 (size 4, vars: C, epsilon_v_2, V_dot_s, ...) failed: MaxIterations - [Kinsol] KINSOL(FP): m |
| scroll_compressor.eescode | Diverged | 34 | inf | Block 33 (size 34, vars: W_dot_loss, w_nad, w_ad, ...) failed: Diverged - [Kinsol] KINSOL(FP): resid |
| turbocompressor.eescode | Diverged | 9 | inf | Block 17 (size 9, vars: h_t_2, w, h_2s, ...) failed: Diverged - [Kinsol] KINSOL(FP): residual became |
| turbocompressor_interpolate.eescode | Evaluation error | 1 | — | Block 4 (size 1, vars: M_r) failed: EvaluationError - [Kinsol] KINSOL(FP): initial evaluation failed |
| zorlu_heat_pump.eescode | Diverged | 61 | inf | Block 44 (size 61, vars: T_su_ev, T_sf_x1_ev, T_sf_x0_ev, ...) failed: Diverged - [Kinsol] KINSOL(FP |


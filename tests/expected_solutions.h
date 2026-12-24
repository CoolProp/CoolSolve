#pragma once
/**
 * The example models (`examples/`) as the tests see them: the list of the files, the ones that are known not to solve, and
 * one reference value per model. Used by `[examples-comprehensive]` (test_examples.cpp), `[policy-benchmark]`
 * (test_policy_benchmark.cpp) and `[solver-robustness]` (test_solver_robustness.cpp).
 */

#include <algorithm>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

/// Every .eescode file of a folder, sorted by name.
inline std::vector<std::filesystem::path> modelFiles(const std::filesystem::path& directory) {
    std::vector<std::filesystem::path> files;
    if (!std::filesystem::exists(directory)) return files;
    for (const auto& entry : std::filesystem::directory_iterator(directory))
        if (entry.is_regular_file() && entry.path().extension() == ".eescode") files.push_back(entry.path());
    std::sort(files.begin(), files.end());
    return files;
}

inline const char* const kNeedsModule = "MODULE is not supported";

/// The examples that Solve does not solve with their guess values, and why.
inline const std::map<std::string, std::string> KNOWN_FAILURES = {
    {"orc_complex.eescode", kNeedsModule},
    {"orc_solar_complex.eescode", kNeedsModule},
    {"expander_module.eescode", kNeedsModule},
    {"turbocompressor_interpolate.eescode", "its table is not distributed"},
    {"cooling_tower2.eescode", "it has no guess values and needs Try Harder"},
};

// Expected solutions for validation (variable name, expected value, tolerance)
struct ExpectedSolution {
    std::string variableName;
    double expectedValue;
    double tolerancePercent = 1.0;  // Default 1% tolerance
};

inline const std::map<std::string, ExpectedSolution> EXPECTED_SOLUTIONS = {
    // Original models
    {"condenser_3zones.eescode",  {"epsilon_cd_tp", 0.952}},
    {"cooling_coil.eescode",      {"epsilon_c", 0.8111}},
    // EES reference (CSL-0005, EES 7.966): 1090.60 (0.24 % ideal-gas table difference)
    {"cpbar.eescode",             {"c_bar_p", 1093.2}},
    {"exchangers1.eescode",       {"Q_dot", 134349}},
    {"exchangers2.eescode",       {"A", 7.378}},
    {"exchangers3.eescode",       {"DELTAT_w", 15.94}},
    {"expander_module.eescode",   {"W_dot_sh_exp", 2202}},
    {"humidair1.eescode",         {"DELTAw", 0.002933}},
    {"include_functions.eescode", {"Q_dot", 94425.6}},     // routines of include_functions_lib.eescode ($INCLUDE)
    {"include_functions_lib.eescode", {"e_demo", 0.7746}}, // the included file is a model of its own too
    {"humidair2.eescode",         {"M_dot_w_cond", 0.0001046}},
    {"orc_co2.eescode",           {"W_dot_t", 117440}},
    {"orc_complex.eescode",       {"eta_I", 0.108}},
    {"orc_extraction.eescode",    {"eta", 0.1172}},
    {"orc_r245fa.eescode",        {"eta_cycle", 0.1574}},
    {"orc_simple.eescode",        {"eta_cycle", 0.1411}},
    {"orc_solar_complex.eescode", {"eta_overall", 0.05895}},
    {"pressuredrop.eescode",      {"DELTAP", 236849}},
    {"rankine1.eescode",          {"eta", 0.284}},
    // EES reference (EES_ok/rankine2.EES, EES 7.210, stored solution, 25 bar extraction): eta = 0.29853
    // (CoolSolve 0.29847) (CS-BUG-EX-RANKINE2)
    {"rankine2.eescode",          {"eta", 0.2985}},
    {"refrigeration1.eescode",    {"COP", 4.818}},
    {"refrigeration2.eescode",    {"COP", 4.472}},
    {"refrigeration3.eescode",    {"COP", 3.481}},
    {"scroll_compressor.eescode", {"epsilon_s_cp", 0.2424}},
    // Equation-based dynamic (INTEGRAL) model: y(4) = e^{-4} ~= 0.01832.
    {"integral_decay.eescode",    {"y", 0.01832}},
    // INTEGRAL examples (final integrated state at t = tf)
    // ice_storage_tank: closed form of the two phases (melting at the constant power eps*C*5 = 1.31367 MW for 30 418.7 s,
    // then the liquid warming towards 5 C with the time constant M*c_liq/(eps*C) = 1912.4 s): 4.247211e10 J.
    {"ice_storage_tank.eescode",  {"E_discharged", 4.247211e10}},
    {"engine_weibe_cycle.eescode", {"p", 89221.7}},
    // INTERPOLATE (weather table) during INTEGRAL, T_in at tau = 604800 s (CS-GAP-INTEGRAL-LOOKUP).
    // No EES stored solution: the reference is an independent RK4 integration (h = 15 s) of the same
    // equations with a piecewise-linear reading of the same table, 30.6825 degC (library model CSL-0042:
    // 30.68 degC, same method).
    {"building_rc_network.eescode", {"T_in", 30.6825}},
    {"internal_combustion_engine.eescode",      {"W_dot", 190817}},
    // EES reference (MSTH051114 Exercice 4, EES X7.458, stored solution): t_6 = t_7 = 1963.0985 degC, the
    // block of W_dot_sh = 0 where cpbar(T_6, T_7) is 0/0 (CoolSolve 1961.444, 0.08 % ideal-gas table
    // difference; the 0/0 guard of PROCEDURE cpbar evaluates its limit). Not M_dot_a: it does not depend on t_6.
    {"internal_combustion_engine_cpbar.eescode", {"t_6", 1963.0985, 0.2}},
    {"piston_compressor.eescode",               {"C", 0.04694}},
    {"turbocompressor.eescode",                 {"M_dot", 0.6660}},
    // Models from solving/
    {"air_screw_compressor.eescode",            {"epsilon_s", 0.4896}},
    {"air_screw_compressor_simple.eescode",     {"epsilon_s", 0.5918}},
    // Klein's ChemEq example of EES (X8.868): y_NO 0.001861939532 (y_CO 0.0001996774977 is checked in test_library_gaps.cpp);
    // the species NO is a NASA-Glenn ideal gas (CS-GAP-FLUIDS-NASA-SPECIES)
    {"chemical_equilibrium_octane.eescode",     {"y_NO", 0.001861939532}},
    // EES's CHEM_EQUIL at 3000 K and 10000 kPa (Ex_2_T_P_effects_on_dissociation): x_CO2 0.08724803022 (CoolSolve: 0.087195, -0.06 %)
    {"chem_equil_dissociation.eescode",         {"x_CO2", 0.08724803022}},
    {"boiler_cpbar.eescode",                    {"eta", 0.8853}},
    {"boiler_cpbar2.eescode",                   {"eta", 0.8838}},
    {"compressor_refrigeration_simple.eescode", {"COP_1", 3.934}},
    {"condenser_wet.eescode",                   {"AU_f", 1767.5}},
    {"cooling_tower.eescode",                   {"Q_dot", 1977305}},
    {"cooling_tower2.eescode",                  {"Q_dot", 1977305}},
    {"evaporator.eescode",                      {"epsilon_ev_f", 0.7153}},
    {"heat_pump_MSTh_SB_R10.eescode",           {"COP", 3.311}},
    // EES reference (MSTh-SB-R1-Ex2.EES, TM-0016, stored solution): epsilon_v_1 = 0.8880 (CoolSolve 0.88717).
    // The SB variant MSTh-SB-R1-Ex2_2.EES (TM-0017) has the typo V_dot_su_2 = M_dot_1*v_1_2 and stores 0.4729
    // (CS-BUG-EX-REFRIGERATION-COMPRESSOR)
    {"refrigeration_compressor.eescode",        {"epsilon_v_1", 0.8872}},
    // EES reference (MSTH_041012_exercice_6.EES, TM-0057, EES 7.210, solved from the default guesses): A = 0.01566
    // (CoolSolve 0.015657); the size-1 block phi = V_dot_su/(U*A) is hyperbolic in A (CS-BUG-NEWTON1D-DIVERGE)
    {"simple_centrifugal_compressor.eescode",   {"A", 0.01566}},
    {"zorlu_heat_pump.eescode",                 {"COP_HP", 6.4167}},
    // EES reference (CSL-0043 / TM-0167, MSTH-SB-R11-EX2.EES, EES 7.458, stored solution): COP = 0.74670 (CoolSolve
    // 0.74665; the X_LIBR of CoolSolve is the exact ASHRAE root, 6.7e-5 above that of EES) (CS-GAP-FLUIDS-ABS)
    {"water_libr.eescode",                      {"COP", 0.74670}},
    // Advanced features showcase (exercises all CoolSolve features)
    {"advanced_features.eescode",               {"verification", 2083.5}},
    // Lookup table demo (lookup_demo-data.csv + lookup_demo-watercp.csv loaded as companion tables)
    // Tests non-integer row interpolation: P midway between rows 2 and 3 = (198480+361300)/2
    {"lookup_demo.eescode",                     {"P_row2_5", 279890.0}},
    // IF-THEN-ELSE in FUNCTION/PROCEDURE bodies: Blasius turbulent friction factor 0.316*Re^-0.25 at Re = 1e5
    {"if_then_else_function.eescode",           {"f_turb", 0.017770}},
};

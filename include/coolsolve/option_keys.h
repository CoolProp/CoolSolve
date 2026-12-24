/**
 * @file option_keys.h
 * @brief The keys of `coolsolve.conf`, in one table: loadSolverOptionsFromFile (solver.h) reads a file with it, and
 *        tests/test_config.cpp compares it with the two texts that describe the keys to users, `examples/coolsolve.conf`
 *        and the configuration editor of the GUI.
 */
#pragma once

#include "coolsolve/solver.h"
#include <variant>

namespace coolsolve {

/// Who needs a key (docs/solver_roadmap.md §11).
enum class OptionTier {
    User,      ///< the editor of the GUI, the main part of the example file
    Expert,    ///< the same, in a collapsed group and a second part
    Developer  ///< the tuning of one method, and the checks: an appendix of the example file only
};

struct OptionKey {
    const char* name;
    OptionTier tier;
    std::variant<bool SolverOptions::*, int SolverOptions::*, double SolverOptions::*, std::string SolverOptions::*,
                 std::vector<SolverStrategy> SolverOptions::*, SolverPipelineMode SolverOptions::*,
                 MultiStartMode SolverOptions::*, KinsolGlobalStrategy SolverOptions::*,
                 bool CoolPropConfig::*, std::string CoolPropConfig::*> member;
    bool (*valid)(const std::string&) = nullptr;   ///< the values accepted; all those of the type when null
};

/// The keys in use. The retired ones, accepted with a warning and ignored, are not among them.
const std::vector<OptionKey>& optionKeys();

/// The option that a key sets.
template <class T>
T& optionValue(SolverOptions& options, T SolverOptions::*member) { return options.*member; }
template <class T>
T& optionValue(SolverOptions& options, T CoolPropConfig::*member) { return options.coolpropConfig.*member; }

}  // namespace coolsolve

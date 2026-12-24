#pragma once
/**
 * @file run_model.h
 * @brief A model given as text, run by CoolSolveRunner in a folder of its own, as the command line does.
 */
#include "coolsolve/runner.h"
#include <catch2/catch_test_macros.hpp>
#include <filesystem>
#include <fstream>
#include <functional>
#include <memory>
#include <random>
#include <string>

struct RunOfModel {
    std::unique_ptr<coolsolve::CoolSolveRunner> runner;
    bool success = false;

    const coolsolve::SolveResult& result() const { return runner->getSolveResult(); }
    double operator[](const std::string& name) const { return result().variables.at(name); }
    /// The message of the first diagnostic of code \p code; empty when there is none.
    std::string diagnostic(const std::string& code) const {
        for (const auto& d : runner->getDiagnostics().items())
            if (d.code == code) return d.message;
        return {};
    }
};

/// Run \p code (with \p initials as its `.initials`, when not empty) after \p configure has changed the default options;
/// \p trace keeps the iterations of each block.
inline RunOfModel runText(const std::string& code, const std::function<void(coolsolve::SolverOptions&)>& configure = {},
                          const std::string& initials = "", bool trace = false) {
    namespace fs = std::filesystem;
    const fs::path folder = fs::temp_directory_path() / ("coolsolve_run_model_" + std::to_string(std::random_device{}()));
    REQUIRE(fs::create_directories(folder));
    std::ofstream(folder / "model.eescode") << code;
    if (!initials.empty()) std::ofstream(folder / "model.initials") << initials;
    coolsolve::SolverOptions options;
    if (configure) configure(options);
    RunOfModel run;
    run.runner = std::make_unique<coolsolve::CoolSolveRunner>((folder / "model.eescode").string());
    run.success = run.runner->run(options, trace);
    fs::remove_all(folder);
    return run;
}

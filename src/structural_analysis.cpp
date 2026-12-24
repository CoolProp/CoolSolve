#include "coolsolve/structural_analysis.h"
#include "coolsolve/constants.h"
#include <nlohmann/json.hpp>
#include <fstream>
#include <sstream>
#include <algorithm>
#include <queue>
#include <stack>
#include <limits>

namespace coolsolve {

// ============================================================================
// Hopcroft-Karp Algorithm for Maximum Bipartite Matching
// ============================================================================

std::vector<int> StructuralAnalyzer::hopcroftKarp(
    int numEquations,
    int numVariables,
    const std::vector<std::set<std::string, CaseInsensitiveLess>>& incidenceMatrix,
    const std::map<std::string, int, CaseInsensitiveLess>& varNameToIndex)
{
    // pairU[eq] = variable matched to equation eq, -1 if unmatched
    // pairV[var] = equation matched to variable var, -1 if unmatched
    std::vector<int> pairU(numEquations, -1);
    std::vector<int> pairV(numVariables, -1);
    std::vector<int> dist(numEquations + 1);
    
    const int NIL = numEquations;  // Dummy node
    const int INF = std::numeric_limits<int>::max();
    
    // Build adjacency list
    std::vector<std::vector<int>> adj(numEquations);
    for (int eq = 0; eq < numEquations; ++eq) {
        for (const auto& varName : incidenceMatrix[eq]) {
            auto it = varNameToIndex.find(varName);
            if (it != varNameToIndex.end()) {
                adj[eq].push_back(it->second);
            }
        }
    }
    
    // BFS to build layers
    auto bfs = [&]() -> bool {
        std::queue<int> Q;
        for (int eq = 0; eq < numEquations; ++eq) {
            if (pairU[eq] == -1) {
                dist[eq] = 0;
                Q.push(eq);
            } else {
                dist[eq] = INF;
            }
        }
        dist[NIL] = INF;
        
        while (!Q.empty()) {
            int u = Q.front();
            Q.pop();
            
            if (dist[u] < dist[NIL]) {
                for (int v : adj[u]) {
                    int next = (pairV[v] == -1) ? NIL : pairV[v];
                    if (dist[next] == INF) {
                        dist[next] = dist[u] + 1;
                        if (next != NIL) {
                            Q.push(next);
                        }
                    }
                }
            }
        }
        return dist[NIL] != INF;
    };
    
    // DFS to find augmenting paths
    std::function<bool(int)> dfs = [&](int u) -> bool {
        if (u == NIL) return true;
        
        for (int v : adj[u]) {
            int next = (pairV[v] == -1) ? NIL : pairV[v];
            if (dist[next] == dist[u] + 1 && dfs(next)) {
                pairV[v] = u;
                pairU[u] = v;
                return true;
            }
        }
        dist[u] = INF;
        return false;
    };
    
    // Main Hopcroft-Karp loop
    while (bfs()) {
        for (int eq = 0; eq < numEquations; ++eq) {
            if (pairU[eq] == -1) {
                dfs(eq);
            }
        }
    }
    
    return pairU;  // Returns matching: eq -> var index
}

// ============================================================================
// Tarjan's Algorithm for Strongly Connected Components
// ============================================================================

std::vector<std::vector<int>> StructuralAnalyzer::tarjanSCC(
    int numNodes,
    const std::vector<std::vector<int>>& adjacencyList)
{
    std::vector<int> index(numNodes, -1);
    std::vector<int> lowlink(numNodes);
    std::vector<bool> onStack(numNodes, false);
    std::stack<int> S;
    std::vector<std::vector<int>> SCCs;
    int currentIndex = 0;
    
    std::function<void(int)> strongconnect = [&](int v) {
        index[v] = currentIndex;
        lowlink[v] = currentIndex;
        currentIndex++;
        S.push(v);
        onStack[v] = true;
        
        for (int w : adjacencyList[v]) {
            if (index[w] == -1) {
                strongconnect(w);
                lowlink[v] = std::min(lowlink[v], lowlink[w]);
            } else if (onStack[w]) {
                lowlink[v] = std::min(lowlink[v], index[w]);
            }
        }
        
        if (lowlink[v] == index[v]) {
            std::vector<int> scc;
            int w;
            do {
                w = S.top();
                S.pop();
                onStack[w] = false;
                scc.push_back(w);
            } while (w != v);
            SCCs.push_back(scc);
        }
    };
    
    for (int v = 0; v < numNodes; ++v) {
        if (index[v] == -1) {
            strongconnect(v);
        }
    }
    
    // Note: With our dependency graph definition (adj[eq] = equations that eq depends on),
    // Tarjan outputs SCCs in correct topological order (dependencies first).
    // No reversal needed.
    return SCCs;
}

// ============================================================================
// Build Dependency Graph
// ============================================================================

std::vector<std::vector<int>> StructuralAnalyzer::buildDependencyGraph(
    const IR& ir,
    const std::vector<int>& matching)
{
    const auto& equations = ir.getEquations();
    int numEq = static_cast<int>(equations.size());
    
    // Create reverse mapping: variable name -> equation that determines it
    std::map<std::string, int, CaseInsensitiveLess> varToEq;
    const auto& vars = ir.getVariables();
    
    // IMPORTANT: Build indexToVar excluding constants, matching how Hopcroft-Karp
    // builds its allVars list. The matching indices are into this filtered list.
    std::vector<std::string> indexToVar;
    indexToVar.reserve(vars.size());
    for (const auto& [name, info] : vars) {
        if (!Constants::isConstant(name)) {
            indexToVar.push_back(name);
        }
    }
    
    for (int eq = 0; eq < numEq; ++eq) {
        if (matching[eq] >= 0 && matching[eq] < static_cast<int>(indexToVar.size())) {
            varToEq[indexToVar[matching[eq]]] = eq;
        }
    }
    
    // Build adjacency list: eq -> list of equations it depends on
    std::vector<std::vector<int>> adj(numEq);
    
    for (int eq = 0; eq < numEq; ++eq) {
        // Get variables used by this equation (except its output variable)
        for (const auto& varName : equations[eq].variables) {
            auto it = varToEq.find(varName);
            if (it != varToEq.end() && it->second != eq) {
                // This equation depends on the equation that determines varName
                adj[eq].push_back(it->second);
            }
        }
    }
    
    return adj;
}

// ============================================================================
// Tear Set Computation (Greedy Feedback Vertex Set)
// ============================================================================

namespace {

// Build equation dependency graph for a single block (local indices 0..n-1).
// eq i depends on eq j if the output variable of eq j appears in eq i.
std::vector<std::vector<int>> buildBlockDependencyGraph(
    const Block& block,
    const IR& ir)
{
    const auto& equations = ir.getEquations();
    const size_t n = block.equationIds.size();
    std::vector<std::vector<int>> adj(n);

    for (size_t i = 0; i < n; ++i) {
        const int globalEqId = block.equationIds[i];
        if (globalEqId < 0 || globalEqId >= static_cast<int>(equations.size())) continue;
        const auto& varsInEq = equations[static_cast<size_t>(globalEqId)].variables;
        for (size_t j = 0; j < n; ++j) {
            if (i == j) continue;
            if (varsInEq.count(block.variables[j])) {
                adj[i].push_back(static_cast<int>(j));
            }
        }
    }
    return adj;
}

// Find any cycle in the graph (only among nodes where removed[i] is false).
std::vector<int> findAnyCycle(const std::vector<std::vector<int>>& adj,
                              const std::vector<bool>& removed) {
    const int n = static_cast<int>(adj.size());
    std::vector<int> color(n, 0);
    std::vector<int> parent(n, -1);
    std::vector<int> cycleNodes;

    std::function<bool(int)> dfs = [&](int v) -> bool {
        if (removed[v]) return false;
        color[v] = 1;
        for (int w : adj[v]) {
            if (removed[w]) continue;
            if (color[w] == 0) {
                parent[w] = v;
                if (dfs(w)) return true;
            } else if (color[w] == 1) {
                cycleNodes.push_back(w);
                for (int u = v; u != w; u = parent[u]) {
                    cycleNodes.push_back(u);
                }
                return true;
            }
        }
        color[v] = 2;
        return false;
    };

    for (int i = 0; i < n; ++i) {
        if (removed[i] || color[i] != 0) continue;
        if (dfs(i)) {
            return cycleNodes;
        }
    }
    return cycleNodes;
}

// Topological sort of non-removed nodes. adj[i] = equations i depends on (j in adj[i] => j before i).
// inDegree[i] = count of (non-removed) deps of i. When we add v, decrement inDegree for i such that v in adj[i].
void topologicalSort(
    const std::vector<std::vector<int>>& adj,
    const std::vector<bool>& removed,
    std::vector<int>& order)
{
    const int n = static_cast<int>(adj.size());
    std::vector<int> inDegree(n, 0);
    std::vector<std::vector<int>> revAdj(n);
    for (int i = 0; i < n; ++i) {
        if (removed[i]) continue;
        for (int j : adj[i]) {
            if (!removed[j]) {
                inDegree[i]++;
                revAdj[j].push_back(i);
            }
        }
    }
    std::queue<int> q;
    for (int i = 0; i < n; ++i) {
        if (!removed[i] && inDegree[i] == 0) q.push(i);
    }
    order.clear();
    while (!q.empty()) {
        int v = q.front();
        q.pop();
        order.push_back(v);
        for (int i : revAdj[v]) {
            if (removed[i]) continue;
            inDegree[i]--;
            if (inDegree[i] == 0) q.push(i);
        }
    }
}

}  // namespace

BlockTearSetResult computeBlockTearSet(const Block& block, const IR& ir) {
    BlockTearSetResult result;
    if (block.size() < 2) {
        return result;
    }

    std::vector<std::vector<int>> adj = buildBlockDependencyGraph(block, ir);
    const int n = static_cast<int>(adj.size());
    std::vector<bool> removed(n, false);

    // Greedy feedback vertex set: repeatedly find a cycle and remove the node with max out-degree in that cycle
    while (true) {
        std::vector<int> cycle = findAnyCycle(adj, removed);
        if (cycle.empty()) break;
        // Build active adjacency (excluding removed)
        std::vector<std::vector<int>> activeAdj(n);
        for (int i = 0; i < n; ++i) {
            if (removed[i]) continue;
            for (int j : adj[i]) {
                if (!removed[j]) activeAdj[i].push_back(j);
            }
        }
        std::vector<int> activeCycle;
        for (int v : cycle) {
            if (!removed[v]) activeCycle.push_back(v);
        }
        if (activeCycle.empty()) break;
        int best = activeCycle[0];
        int bestOut = static_cast<int>(activeAdj[best].size());
        for (size_t i = 1; i < activeCycle.size(); ++i) {
            int v = activeCycle[i];
            int out = static_cast<int>(activeAdj[v].size());
            if (out > bestOut) {
                bestOut = out;
                best = v;
            }
        }
        removed[best] = true;
    }

    // Tear equations = removed nodes. Tear vars = their output variables.
    for (int i = 0; i < n; ++i) {
        if (removed[i]) {
            result.tearEquationIds.push_back(block.equationIds[i]);
            result.tearVarNames.push_back(block.variables[i]);
        }
    }

    // Topological order of non-tear equations (global equation IDs)
    std::vector<int> order;
    topologicalSort(adj, removed, order);
    for (int localIdx : order) {
        result.topoOrderNonTearEqIds.push_back(block.equationIds[localIdx]);
    }

    return result;
}

namespace {

/// Sentence naming the string variables of `ir` that no equation sets (not the left side of an equation,
/// not the output of a CALL), the likely reason why a model is not square: `g$ = f$` with no value for
/// `f$` (CS-BUG-STRING-ALIAS). Empty when there is none.
std::string stringsWithoutValue(const IR& ir) {
    std::set<std::string, CaseInsensitiveLess> defined;
    for (const auto& eq : ir.getEquations()) {
        if (eq.procedureCall) {
            for (const auto& out : eq.procedureCall->outputVars) defined.insert(out.flattenedName());
        } else if (eq.lhs && eq.lhs->is<Variable>()) {
            defined.insert(eq.lhs->as<Variable>().flattenedName());
        }
    }
    std::string names;
    for (const auto& [name, info] : ir.getVariables())
        if (info.type == VariableType::String && !defined.count(name)) names += (names.empty() ? "" : ", ") + name;
    if (names.empty()) return "";
    return ". String variable(s) with no value: " + names + " (a string gets its value from X$ = 'text', from "
           "another string variable or a string function, or from a CALL output)";
}

/**
 * Why a system with as many equations as unknowns has no unique solution, from its matching (the coarse decomposition of
 * Dulmage and Mendelsohn). The variables left without enough equations are those of the alternating paths from a variable
 * without equation; the message names those that no equation gives (TO of `T = TO + 5`, not T). The equations that share too few
 * unknowns are those of the paths from an equation without unknown.
 */
std::string singularityMessage(const IR& ir, const std::vector<std::string>& allVars,
                               const std::map<std::string, int, CaseInsensitiveLess>& varNameToIndex,
                               const std::vector<int>& matching, const std::vector<int>& unmatchedEquations) {
    const auto& equations = ir.getEquations();
    std::vector<int> equationOf(allVars.size(), -1);
    std::vector<std::vector<int>> variablesOf(equations.size()), equationsWith(allVars.size());
    for (size_t e = 0; e < equations.size(); ++e) {
        if (matching[e] >= 0) equationOf[static_cast<size_t>(matching[e])] = static_cast<int>(e);
        for (const auto& name : equations[e].variables)
            if (const auto v = varNameToIndex.find(name); v != varNameToIndex.end()) {
                variablesOf[e].push_back(v->second);
                equationsWith[static_cast<size_t>(v->second)].push_back(static_cast<int>(e));
            }
    }

    std::set<int> looseVariables, tightEquations;
    std::vector<int> open;
    for (size_t v = 0; v < allVars.size(); ++v)
        if (equationOf[v] < 0) open.push_back(static_cast<int>(v));
    while (!open.empty()) {
        const int v = open.back();
        open.pop_back();
        if (!looseVariables.insert(v).second) continue;
        for (const int e : equationsWith[static_cast<size_t>(v)])
            if (matching[static_cast<size_t>(e)] >= 0) open.push_back(matching[static_cast<size_t>(e)]);
    }
    open = unmatchedEquations;
    while (!open.empty()) {
        const int e = open.back();
        open.pop_back();
        if (!tightEquations.insert(e).second) continue;
        for (const int v : variablesOf[static_cast<size_t>(e)])
            if (equationOf[static_cast<size_t>(v)] >= 0) open.push_back(equationOf[static_cast<size_t>(v)]);
    }

    std::set<std::string, CaseInsensitiveLess> given;   // on the left side of an equation, or by a CALL
    for (const auto& equation : equations) {
        if (equation.procedureCall)
            for (const auto& out : equation.procedureCall->outputVars) given.insert(out.flattenedName());
        else if (equation.lhs && equation.lhs->is<Variable>())
            given.insert(equation.lhs->as<Variable>().flattenedName());
    }
    std::vector<std::string> loose, tight;
    for (const bool all : {false, true})
        for (const int v : looseVariables)
            if (const std::string& name = allVars[static_cast<size_t>(v)]; loose.empty() || !all)
                if (all || !given.count(name)) loose.push_back(name);
    for (const bool data : {false, true})   // the data of the model (P = 1E5) after the relations
        for (const int e : tightEquations) {
            const EquationInfo& equation = equations[static_cast<size_t>(e)];
            if ((equation.variables.size() < 2) == data && equation.sourceLine > 0)   // no line: added for an INTEGRAL
                tight.push_back("\n  " + equation.originalText + " (line " + std::to_string(equation.sourceLine) + ")");
        }

    constexpr size_t kListed = 10;
    const auto list = [&](const std::vector<std::string>& items, const char* separator, const char* more) {
        std::string text;
        for (size_t i = 0; i < std::min(items.size(), kListed); ++i) text += (i ? separator : "") + items[i];
        return text + (items.size() > kListed ? more : "");
    };
    const size_t missing = unmatchedEquations.size();
    std::ostringstream message;
    message << "There are as many equations as unknowns, but no equation determines " << list(loose, ", ", ", ...")
            << (loose.size() > missing ? " (" + std::to_string(missing) + (missing == 1 ? " equation" : " equations") + " missing)" : "")
            << ": a name misspelt, or never given a value? And " << missing << (missing == 1 ? " equation is" : " equations are")
            << " too many among:" << list(tight, "", "\n  ...");
    return message.str();
}

}  // namespace

// ============================================================================
// Main Analysis Function
// ============================================================================

StructuralAnalysisResult StructuralAnalyzer::analyze(IR& ir) {
    StructuralAnalysisResult result;
    result.success = true;
    
    const auto& equations = ir.getEquations();
    const auto& variables = ir.getVariables();
    const auto& incidenceMatrix = ir.getIncidenceMatrix();
    
    int numEq = static_cast<int>(equations.size());
    
    // We match against ALL variables (including strings)
    std::vector<std::string> allVars;
    std::map<std::string, int, CaseInsensitiveLess> varNameToIndex;
    for (const auto& [name, info] : variables) {
        // Exclude constants from matching
        if (!Constants::isConstant(name)) {
            varNameToIndex[name] = static_cast<int>(allVars.size());
            allVars.push_back(name);
        }
    }
    
    int numVar = static_cast<int>(allVars.size());
    
    result.totalEquations = numEq;
    result.totalVariables = numVar;
    
    // Check if system is square
    if (numEq != numVar) {
        result.success = false;
        result.errorMessage = "There are " + std::to_string(numEq) + 
                             " equations and " + std::to_string(numVar) + 
                             " unknowns. The system is not square and cannot be solved";
        result.errorMessage += stringsWithoutValue(ir);
        // Return early - cannot proceed with non-square system
        return result;
    }
    
    // Run Hopcroft-Karp matching
    std::vector<int> matchingIndices = hopcroftKarp(numEq, numVar, incidenceMatrix, varNameToIndex);
    
    // Convert matching to variable names and check for unmatched equations
    result.matching.resize(numEq);
    std::vector<int> unmatchedEquations;
    for (int eq = 0; eq < numEq; ++eq) {
        if (matchingIndices[eq] >= 0 && matchingIndices[eq] < numVar) {
            result.matching[eq] = allVars[matchingIndices[eq]];
        } else {
            // This equation could not be matched to any variable
            unmatchedEquations.push_back(eq);
        }
    }
    
    // As many equations as unknowns, but an equation without an unknown of its own leaves a variable that no equation
    // determines: it would keep its guess value in a "solution" that meets every equation.
    if (!unmatchedEquations.empty()) {
        result.success = false;
        const std::string strings = stringsWithoutValue(ir);
        result.errorMessage = singularityMessage(ir, allVars, varNameToIndex, matchingIndices, unmatchedEquations) +
                              (strings.empty() ? "" : "\n" + strings.substr(2));
        return result;
    }

    // Update IR with matching information
    auto& eqsMutable = const_cast<std::vector<EquationInfo>&>(ir.getEquations());
    for (int eq = 0; eq < numEq; ++eq) {
        eqsMutable[eq].outputVariable = result.matching[eq];
    }
    
    // Build dependency graph
    auto dependencyGraph = buildDependencyGraph(ir, matchingIndices);
    
    // Run Tarjan's SCC algorithm
    auto sccs = tarjanSCC(numEq, dependencyGraph);
    
    // Create blocks from SCCs
    int blockId = 0;
    for (const auto& scc : sccs) {
        Block block;
        block.id = blockId++;
        block.equationIds = scc;
        
        for (int eqId : scc) {
            if (eqId < numEq && !result.matching[eqId].empty()) {
                block.variables.push_back(result.matching[eqId]);
            }
            
            // Update equation's block ID in IR
            if (eqId < numEq) {
                eqsMutable[eqId].blockId = block.id;
            }
        }
        
        result.blocks.push_back(block);
        
        if (block.size() > static_cast<size_t>(result.largestBlockSize)) {
            result.largestBlockSize = static_cast<int>(block.size());
        }
        
        if (block.isExplicit()) {
            result.explicitEquationCount++;
        }
    }
    
    result.totalBlocks = blockId;
    
    return result;
}

// ============================================================================
// Output Generation
// ============================================================================

std::string generateAnalysisJSON(const IR& ir, const StructuralAnalysisResult& result) {
    nlohmann::json j;
    
    // Statistics
    j["stats"]["totalEquations"] = result.totalEquations;
    j["stats"]["totalVariables"] = result.totalVariables;
    j["stats"]["totalBlocks"] = result.totalBlocks;
    j["stats"]["largestBlockSize"] = result.largestBlockSize;
    j["stats"]["explicitEquationCount"] = result.explicitEquationCount;
    j["stats"]["success"] = result.success;
    
    if (!result.errorMessage.empty()) {
        j["error"] = result.errorMessage;
    }
    
    // Blocks
    nlohmann::json blocksJson = nlohmann::json::array();
    for (const auto& block : result.blocks) {
        nlohmann::json blockJson;
        blockJson["id"] = block.id;
        blockJson["size"] = block.size();
        blockJson["isExplicit"] = block.isExplicit();
        blockJson["equationIds"] = block.equationIds;
        blockJson["variables"] = block.variables;
        blocksJson.push_back(blockJson);
    }
    j["blocks"] = blocksJson;
    
    // Matching
    nlohmann::json matchingJson = nlohmann::json::array();
    const auto& equations = ir.getEquations();
    for (size_t i = 0; i < result.matching.size(); ++i) {
        nlohmann::json m;
        m["equationId"] = static_cast<int>(i);
        m["equationText"] = (i < equations.size()) ? equations[i].originalText : "";
        m["outputVariable"] = result.matching[i];
        m["blockId"] = (i < equations.size()) ? equations[i].blockId : -1;
        matchingJson.push_back(m);
    }
    j["matching"] = matchingJson;
    
    return j.dump(2);
}

}  // namespace coolsolve

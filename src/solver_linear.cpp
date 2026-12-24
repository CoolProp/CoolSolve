/**
 * @file solver_linear.cpp
 * @brief The linear systems of large blocks (docs/solver_roadmap.md §10, P1).
 */
#include "coolsolve/solver_common.h"
#include <Eigen/SparseLU>

namespace coolsolve {

namespace {
constexpr Eigen::Index kSparseMinSize = 200;   ///< measured: a sparse factorisation costs less from about 200 unknowns on,
constexpr double kSparseMaxDensity = 0.05;     ///< with some 10 entries per row or fewer
constexpr double kMaxBackwardError = 1e-10;    ///< ||A x - b|| / (||A|| ||x|| + ||b||) from which the pivoted QR takes over
constexpr double kRankTolerance = 1e-9;        ///< a pivot below this part of the largest is a rank loss: a solution is that accurate
constexpr Eigen::Index kRankMaxSize = 1000;    ///< of a dense factorisation made for the diagnostic alone
constexpr double kMaxGrowth = 1e12;            ///< ||x|| / ||b|| of the equilibrated system: near rank loss, the QR cuts these directions
}  // namespace

bool solveSparse(const Eigen::MatrixXd& J, const Eigen::VectorXd& rhs, Eigen::VectorXd& x) {
    const Eigen::Index n = J.rows();
    if (n < kSparseMinSize || J.cols() != n) return false;
    const auto maxEntries = static_cast<size_t>(kSparseMaxDensity * static_cast<double>(n) * static_cast<double>(n));
    std::vector<Eigen::Triplet<double>> entries;
    Eigen::VectorXd r = Eigen::VectorXd::Zero(n), c = Eigen::VectorXd::Zero(n);   // the largest entries, then the scaling factors
    for (Eigen::Index j = 0; j < n; ++j)
        for (Eigen::Index i = 0; i < n; ++i) {
            const double value = J(i, j);
            if (value == 0.0) continue;
            if (!std::isfinite(value) || entries.size() == maxEntries) return false;
            entries.emplace_back(i, j, value);
            r(i) = std::max(r(i), std::abs(value));
        }
    r = r.unaryExpr(&inversePowerOfTwo);
    for (const auto& e : entries) c(e.col()) = std::max(c(e.col()), std::abs(e.value()) * r(e.row()));
    c = c.unaryExpr(&inversePowerOfTwo);
    for (auto& e : entries) e = {e.row(), e.col(), e.value() * r(e.row()) * c(e.col())};
    Eigen::SparseMatrix<double> A(n, n);
    A.setFromTriplets(entries.begin(), entries.end());

    Eigen::SparseLU<Eigen::SparseMatrix<double>> lu(A);
    if (lu.info() != Eigen::Success) return false;
    const Eigen::VectorXd b = r.cwiseProduct(rhs);
    Eigen::VectorXd y = lu.solve(b);
    y += lu.solve(b - A * y);   // one step of refinement: partial pivoting on a sparse pattern is less careful than a QR
    const double size = y.lpNorm<Eigen::Infinity>(), given = b.lpNorm<Eigen::Infinity>();
    if (!std::isfinite(size) || size > kMaxGrowth * given) return false;
    if ((b - A * y).lpNorm<Eigen::Infinity>() > kMaxBackwardError * (size + given)) return false;
    x = c.cwiseProduct(y);
    return x.allFinite();
}

RankLoss findRankLoss(const Eigen::MatrixXd& J, const Eigen::VectorXd& x) {
    const Eigen::Index n = J.rows();
    RankLoss loss;
    if (n < 2 || J.cols() != n || !J.allFinite()) return loss;
    // Relative changes of the variables; then the largest entry of every row, and of every column, is made 1
    Eigen::MatrixXd A = J * x.unaryExpr([](double v) { return v == 0.0 ? 1.0 : std::abs(v); }).asDiagonal();
    const auto inverse = [](double largest) { return largest > 0.0 ? 1.0 / largest : 1.0; };
    const Eigen::VectorXd row = A.cwiseAbs().rowwise().maxCoeff().unaryExpr(inverse);
    A = (row.asDiagonal() * A).eval();
    const Eigen::VectorXd column = A.cwiseAbs().colwise().maxCoeff().transpose().unaryExpr(inverse);
    A = (A * column.asDiagonal()).eval();
    if (Eigen::VectorXd y; solveSparse(A, Eigen::VectorXd::Ones(n), y) && y.lpNorm<Eigen::Infinity>() * kRankTolerance < 1.0) return loss;
    if (n > kRankMaxSize) return loss;

    // The null vectors of a matrix, by its pivoted QR: which entries they contain, relative to the largest
    const auto inNullSpace = [n](const Eigen::MatrixXd& M, const Eigen::VectorXd& unit) {
        std::vector<Eigen::Index> found;
        Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr;
        qr.setThreshold(kRankTolerance);
        qr.compute(M);
        const Eigen::Index rank = qr.rank();
        if (rank == n) return found;
        Eigen::MatrixXd null = Eigen::MatrixXd::Identity(n, n).rightCols(n - rank);
        const Eigen::MatrixXd R = qr.matrixR();
        null.topRows(rank) = -R.topLeftCorner(rank, rank).triangularView<Eigen::Upper>().solve(R.topRightCorner(rank, n - rank));
        null = unit.asDiagonal() * (qr.colsPermutation() * null);
        for (Eigen::Index j = 0; j < null.cols(); ++j) null.col(j) /= null.col(j).cwiseAbs().maxCoeff();
        for (Eigen::Index i = 0; i < n; ++i)
            if (null.row(i).cwiseAbs().maxCoeff() > 1e-3) found.push_back(i);
        return found;
    };
    loss.variables = inNullSpace(A, column);
    if (!loss.variables.empty()) loss.equations = inNullSpace(A.transpose(), Eigen::VectorXd::Ones(n));
    return loss;
}

}  // namespace coolsolve

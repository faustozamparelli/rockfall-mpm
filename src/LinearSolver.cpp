#include "LinearSolver.h"
#include "utils.h"
#include <Eigen/UmfPackSupport>
#include <Eigen/CholmodSupport>
#include <iomanip>  // For std::setprecision, std::scientific
#include <fstream>  // For file operations
#include <sstream>
#include <chrono>
#include <cctype>
#include <filesystem>

namespace {
std::string sanitize_prob_name(std::string text) {
    for (char& ch : text) {
        if (!(std::isalnum(static_cast<unsigned char>(ch)) || ch == '_')) {
            ch = '_';
        }
    }
    return text;
}
}

// Constructor
LinearSolver::LinearSolver() {
}

void LinearSolver::set_strategy(Strategy strategy) {
    strategy_ = strategy;
}

bool LinearSolver::try_cholesky(const Eigen::SparseMatrix<double>& K,
                                const Eigen::VectorXd& f,
                                Eigen::VectorXd& x,
                                std::string& reason) {
    const double K_norm = K.norm();

    // CHOLMOD reads only one triangle, so an asymmetric K would be solved silently wrong
    const Eigen::SparseMatrix<double> Kt = K.transpose();
    const double asym = (K - Kt).norm();
    if (asym > symmetry_rel_tol_ * K_norm) {
        std::ostringstream msg;
        msg << "not symmetric (|K-K^T|/|K| = " << std::scientific << std::setprecision(3)
            << asym / K_norm << ")";
        reason = msg.str();
        return false;
    }

    Eigen::CholmodSupernodalLLT<Eigen::SparseMatrix<double>> llt;
    llt.compute(K);
    if (llt.info() != Eigen::Success) {
        reason = "factorization failed (not positive definite)";
        return false;
    }

    Eigen::VectorXd sol = llt.solve(f);
    if (llt.info() != Eigen::Success || !sol.allFinite()) {
        reason = "solve failed or non-finite solution";
        return false;
    }

    // Normwise backward error: independent of the scaling of K and f
    const double backward_err = (K * sol - f).norm()
        / (K_norm * sol.norm() + f.norm() + backward_err_denom_floor_);
    if (backward_err > cholesky_backward_err_tol_) {
        std::ostringstream msg;
        msg << "backward error too large (" << std::scientific << std::setprecision(3)
            << backward_err << ")";
        reason = msg.str();
        return false;
    }

    x = std::move(sol);
    return true;
}

Eigen::VectorXd LinearSolver::solve(const Eigen::SparseMatrix<double>& K,
    const Eigen::SparseMatrix<double>& Kpenalty,
    const Eigen::VectorXd& f,
    const std::string& prob_name,
    int time_step,
    const std::string& output_dir) {
    Eigen::SparseMatrix<double> K_local = K;
    K_local.makeCompressed();

    Eigen::UmfPackLU<Eigen::SparseMatrix<double>> umfpack_solver;
    Eigen::SparseLU<Eigen::SparseMatrix<double>> sparse_lu_solver;
    std::string solver_name;

    using clock = std::chrono::steady_clock;
    using sec = std::chrono::duration<double>;

    const auto t0 = clock::now();

    Eigen::VectorXd solution;

    auto skipped = cholesky_skipped_at_step_.find(prob_name);
    const bool skip_cholesky = (skipped != cholesky_skipped_at_step_.end() && skipped->second == time_step);
    if (!skip_cholesky) {
        std::string reason;
        if (try_cholesky(K_local, f, solution, reason)) {
            const auto t_chol = clock::now();
            std::cout << "      " << prob_name << " linear system solved successfully"
                      << " | solver=CholmodSupernodalLLT"
                      << " | n=" << K_local.rows()
                      << " | nnz=" << K_local.nonZeros()
                      << " | total=" << std::fixed << std::setprecision(3) << sec(t_chol - t0).count() << " s"
                      << std::endl;
            return solution;
        }
        cholesky_skipped_at_step_[prob_name] = time_step;
        std::cerr << "    WARNING: " << prob_name << " Cholesky not applicable: " << reason
                  << "; falling back to LU for the rest of step " << time_step << std::endl;
    }

    const auto t0_lu = clock::now();
    umfpack_solver.compute(K_local);
    const bool factor_ok = (umfpack_solver.info() == Eigen::Success);
    if (factor_ok) {
        solver_name = "UmfPackLU";
    }

    const auto t1 = clock::now();

    if (factor_ok) {
        solution = umfpack_solver.solve(f);
    } else {
        solver_name = "SparseLU(fallback)";
        sparse_lu_solver.compute(K_local);
        if (sparse_lu_solver.info() != Eigen::Success) {
            std::cerr << "    ERROR: " << prob_name << " matrix decomposition failed for UMFPACK and SparseLU!" << std::endl;
            return Eigen::VectorXd::Zero(f.size());
        }
        solution = sparse_lu_solver.solve(f);
    }

    const auto t2 = clock::now();

    const bool used_umfpack = (solver_name == "UmfPackLU");
    const bool solve_ok = used_umfpack
        ? (umfpack_solver.info() == Eigen::Success)
        : (sparse_lu_solver.info() == Eigen::Success);

    if (!solve_ok) {
        std::cerr << "    ERROR: " << prob_name << " solve failed!" << std::endl;
        return Eigen::VectorXd::Zero(f.size());
    }

    const auto t_factor_ms = sec(t1 - t0_lu).count();
    const auto t_solve_ms = sec(t2 - t1).count();
    const auto t_total_ms = sec(t2 - t0).count();

    std::cout << "      " << prob_name << " linear system solved successfully"
              << " | solver=" << solver_name
              << " | n=" << K_local.rows()
              << " | nnz=" << K_local.nonZeros()
              << " | factor=" << std::fixed << std::setprecision(3) << t_factor_ms << " s"
              << " | solve=" << t_solve_ms << " s"
              << " | total=" << t_total_ms << " s"
              << (skip_cholesky ? "" : " (incl. failed Cholesky attempt)")
              << std::endl;

    /*const std::string safe_name = sanitize_prob_name(prob_name);
    const std::string base = safe_name + "_step_" + std::to_string(time_step);
    const auto out_path = std::filesystem::path(output_dir);
    std::filesystem::create_directories(out_path);
    exportEigenToCSV(K_local, (out_path / (base + "_K.csv")).string());
    exportEigenToCSV(Kpenalty, (out_path / (base + "_Kpenalty.csv")).string());
    exportEigenToCSV(f, (out_path / (base + "_rhs.csv")).string());
    exportEigenToCSV(solution, (out_path / (base + "_sol.csv")).string());*/

    return solution;
        
}

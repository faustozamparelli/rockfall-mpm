#include "LinearSolver.h"
#include "utils.h"
#include <Eigen/UmfPackSupport>
#include <iomanip>  // For std::setprecision, std::scientific
#include <fstream>  // For file operations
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
    
    const auto t_factor_ms = sec(t1 - t0).count();
    const auto t_solve_ms = sec(t2 - t1).count();
    const auto t_total_ms = sec(t2 - t0).count();

    std::cout << "      " << prob_name << " linear system solved successfully"
              << " | solver=" << solver_name
              << " | n=" << K_local.rows()
              << " | nnz=" << K_local.nonZeros()
              << " | factor=" << std::fixed << std::setprecision(3) << t_factor_ms << " s"
              << " | solve=" << t_solve_ms << " s"
              << " | total=" << t_total_ms << " s"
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

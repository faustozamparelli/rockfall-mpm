#include "LinearSolver.h"
#include <iomanip>  // For std::setprecision, std::scientific
#include <fstream>  // For file operations
#include <chrono>

// Constructor
LinearSolver::LinearSolver() {
}

Eigen::VectorXd LinearSolver::solve(const Eigen::SparseMatrix<double>& K,
     const Eigen::VectorXd& f,
    const std::string& prob_name) {
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ldlt_solver;
    Eigen::SparseLU<Eigen::SparseMatrix<double>> lu_solver;
    std::string solver_name = "SimplicialLDLT";

    using clock = std::chrono::steady_clock;
    using sec = std::chrono::duration<double>;

    const auto t0 = clock::now();
    
    // Compute LDLT decomposition first
    ldlt_solver.compute(K);
    const auto t1 = clock::now();

    Eigen::VectorXd solution;
    if (ldlt_solver.info() == Eigen::Success) {
        solution = ldlt_solver.solve(f);
    } else {
        // Fallback to SparseLU if LDLT decomposition fails
        solver_name = "SparseLU(fallback)";
        lu_solver.compute(K);
        if (lu_solver.info() != Eigen::Success) {
            std::cerr << "    ERROR: " << prob_name << " matrix decomposition failed for both SimplicialLDLT and SparseLU!" << std::endl;
            return Eigen::VectorXd::Zero(f.size());
        }
        solution = lu_solver.solve(f);
    }

    const auto t2 = clock::now();

    const bool solve_ok = (solver_name == "SimplicialLDLT")
        ? (ldlt_solver.info() == Eigen::Success)
        : (lu_solver.info() == Eigen::Success);

    if (!solve_ok) {
        std::cerr << "    ERROR: " << prob_name << " solve failed!" << std::endl;
        return Eigen::VectorXd::Zero(f.size());
    }
    
    const auto t_factor_ms = sec(t1 - t0).count();
    const auto t_solve_ms = sec(t2 - t1).count();
    const auto t_total_ms = sec(t2 - t0).count();

    std::cout << "      " << prob_name << " linear system solved successfully"
              << " | solver=" << solver_name
              << " | n=" << K.rows()
              << " | nnz=" << K.nonZeros()
              << " | factor=" << std::fixed << std::setprecision(3) << t_factor_ms << " s"
              << " | solve=" << t_solve_ms << " s"
              << " | total=" << t_total_ms << " s"
              << std::endl;
    return solution;
        
}

#pragma once

#include <Eigen/Sparse>
#include <string>

// Shared sparse linear solver that can be used by both
 // PhaseFieldSolver and ElasticitySolver classes.
class LinearSolverUtils {
public:
    // Solves sparse linear system K*x = b using SparseLU
    
    static Eigen::VectorXd solve_sparse_system(
        const Eigen::SparseMatrix<double>& K_matrix,
        const Eigen::VectorXd& b_vector,
        const std::string& solver_name = "Generic");
};

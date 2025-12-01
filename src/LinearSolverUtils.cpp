#include "LinearSolverUtils.h"
#include <iostream>

Eigen::VectorXd LinearSolverUtils::solve_sparse_system(
    const Eigen::SparseMatrix<double>& K_matrix,
    const Eigen::VectorXd& b_vector,
    const std::string& solver_name) {
    
    // Use SparseLU solver for direct solution
    Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
    
    // Compute LU decomposition of the matrix (factorization step)
    solver.compute(K_matrix);
    
    // Check if the decomposition succeeded
    if (solver.info() != Eigen::Success) {
        std::cerr << "ERROR: " << solver_name << " matrix decomposition failed!" << std::endl;
        
        // Return zero vector if decomposition fails
        return Eigen::VectorXd::Zero(b_vector.size());
    }
    
    // Solve the linear system using the computed decomposition
    Eigen::VectorXd solution = solver.solve(b_vector);
    
    if (solver.info() != Eigen::Success) {
        std::cerr << "ERROR: " << solver_name << " solve failed!" << std::endl;
        return Eigen::VectorXd::Zero(b_vector.size());
    }
    
    std::cout << solver_name << " linear system solved successfully" << std::endl;
    return solution;
}

#include "LinearSolver.h"
#include <iomanip>  // For std::setprecision, std::scientific
#include <fstream>  // For file operations

// Constructor
LinearSolver::LinearSolver() {
}

Eigen::VectorXd LinearSolver::solve(const Eigen::SparseMatrix<double>& K,
     const Eigen::VectorXd& f,
    const std::string& prob_name) {
     // Use SparseLU solver for direct solution
    Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
    
    // Compute LU decomposition of the matrix (factorization step)
    solver.compute(K);
    
    // Check if the decomposition succeeded
    if (solver.info() != Eigen::Success) {
        std::cerr << "ERROR: " << prob_name << " matrix decomposition failed!" << std::endl;
        
        // Return zero vector if decomposition fails
        return Eigen::VectorXd::Zero(f.size());
    }
    
    // Solve the linear system using the computed decomposition
    Eigen::VectorXd solution = solver.solve(f);
    
    if (solver.info() != Eigen::Success) {
        std::cerr << "ERROR: " << prob_name << " solve failed!" << std::endl;
        return Eigen::VectorXd::Zero(f.size());
    }
    
    std::cout << prob_name << " linear system solved successfully" << std::endl;
    return solution;
        
}

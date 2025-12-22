#include "LinearSolver.h"
#include <fstream>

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

void LinearSolver::matlab_export(const Eigen::SparseMatrix<double>& K, const Eigen::VectorXd& f, const std::string& dataDir, const std::string& suffix) {
    // Export f (vector) as text file
    std::string f_filename = dataDir + "res_u_" + suffix + ".txt";
    std::ofstream f_out(f_filename);
    for (int i = 0; i < f.size(); ++i) {
        f_out << f[i] << "\n";
    }
    f_out.close();

    // Export K (sparse matrix) as triplet format (row col value)
    std::string K_filename = dataDir + "K_global_" + suffix + ".txt";
    std::ofstream K_out(K_filename);
    for (int k = 0; k < K.outerSize(); ++k) {
        for (Eigen::SparseMatrix<double>::InnerIterator it(K, k); it; ++it) {
            K_out << (it.row()+1) << " " << (it.col()+1) << " " << it.value() << "\n"; // 1-based indexing for MATLAB
        }
    }
    K_out.close();
}

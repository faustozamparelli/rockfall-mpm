#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>
#include <iostream>
#include <fstream>

class LinearSolver {
public:
    // Constructor
    LinearSolver();
    
    // Destructor
    ~LinearSolver() = default;
    
    // Solve sparse linear system K * u = f using SparseLU factorization
    Eigen::VectorXd solve(const Eigen::SparseMatrix<double>& K, const Eigen::VectorXd& f, const std::string& prob_name);

    // Export K and f to text files for MATLAB import
    static void matlab_export(const Eigen::SparseMatrix<double>& K, const Eigen::VectorXd& f, const std::string& dataDir, const std::string& suffix);
};

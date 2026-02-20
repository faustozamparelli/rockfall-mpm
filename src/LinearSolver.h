#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseLU>
#include <iostream>
#include <fstream>

class LinearSolver {
public:
    // Constructor
    LinearSolver();
    
    // Destructor
    ~LinearSolver() = default;
    
    // Solve sparse linear system K * u = f using SimplicialLDLT (fallback to SparseLU)
    Eigen::VectorXd solve(const Eigen::SparseMatrix<double>& K, const Eigen::VectorXd& f, const std::string& prob_name);
};

#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseLU>
#include <iostream>
#include <fstream>

class LinearSolver {
public:
    enum class Strategy {
        LDLT_FIRST,
        LLT_FIRST
    };

    // Constructor
    LinearSolver();
    
    // Destructor
    ~LinearSolver() = default;
    
    // Select factorization strategy for the sparse solver chain
    void set_strategy(Strategy strategy);

    // Solve sparse linear system K * u = f with selected strategy and fallbacks
    Eigen::VectorXd solve(const Eigen::SparseMatrix<double>& K,
                          const Eigen::SparseMatrix<double>& Kpenalty,
                          const Eigen::VectorXd& f,
                          const std::string& prob_name,
                          int time_step,
                          const std::string& output_dir);

private:
    Strategy strategy_ = Strategy::LDLT_FIRST;
};

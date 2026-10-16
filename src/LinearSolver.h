#pragma once

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <Eigen/SparseLU>
#include <iostream>
#include <fstream>
#include <map>
#include <string>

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

    // Solve sparse linear system K * u = f: CHOLMOD Cholesky first, UMFPACK LU (then SparseLU)
    // as fallback. If Cholesky fails for a problem, it is skipped for that problem for the
    // rest of the time step.
    Eigen::VectorXd solve(const Eigen::SparseMatrix<double>& K,
                          const Eigen::SparseMatrix<double>& Kpenalty,
                          const Eigen::VectorXd& f,
                          const std::string& prob_name,
                          int time_step,
                          const std::string& output_dir);

private:
    // Returns false (and leaves x untouched) if K is not symmetric, not positive definite,
    // or the solution fails the backward-error check.
    bool try_cholesky(const Eigen::SparseMatrix<double>& K,
                      const Eigen::VectorXd& f,
                      Eigen::VectorXd& x,
                      std::string& reason);

    Strategy strategy_ = Strategy::LDLT_FIRST;
    std::map<std::string, int> cholesky_skipped_at_step_;
};

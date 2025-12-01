#pragma once

#include <Eigen/Dense>     
#include <Eigen/Sparse>     
#include <particles.h>     
#include "mpm_data.h"      
#include <vector>           
#include <map>              

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

class PhaseFieldSolver {
public:
    // Constructor
    PhaseFieldSolver();
    
    // Destructor
    ~PhaseFieldSolver() = default;
    
    // Assembles: K^φ_{IJ} = Σ_p [F_p N_J(x_p)N_I(x_p) + 4ℓ₀²∇N_J(x_p)⋅∇N_I(x_p)]Ω_p
    // It also identifies active nodes
    std::pair<Eigen::SparseMatrix<double>, std::vector<idx_t>> 
    assemble_matrix(const particles_t& p, const quadgrid_t<std::vector<double>>& grid);
    
    //Solves sparse linear system K*x = b using direct solver
    // Uses Eigen's SparseLU for robust direct solution of phase field system
    Eigen::VectorXd solve(const Eigen::SparseMatrix<double>& K_matrix, 
                                       const Eigen::VectorXd& b_vector);
};

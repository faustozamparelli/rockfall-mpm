#pragma once

#include <Eigen/Dense>     
#include <Eigen/Sparse>     
#include <particles.h>     
#include "mpm_data.h"      
#include <vector>           
#include <map>
#include <tuple>

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

struct BMatrix{
    Eigen::Matrix<double, 3, 2> B;  // Single 3x2 matrix per particle
    
    BMatrix() {
        B.setZero();
    }
};

class ElasticitySolver_new {
private:
    

public:
    // Constructor
    ElasticitySolver_new();
    
    // Destructor
    ~ElasticitySolver_new() = default;
    
    // Precomputes strain-displacement B-matrices for all particles
    void compute_B_matrices(particles_t& p, 
                                             const std::map<std::string, std::vector<double>>& grid_vars,
                                            const double Nnodes);
    
    };
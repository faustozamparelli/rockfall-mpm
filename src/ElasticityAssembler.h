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

class ElasticityAssembler {
private:
    

public:
    // Constructor
    ElasticityAssembler();
    
    // Destructor
    ~ElasticityAssembler() = default;
    
    // Precomputes strain-displacement B-matrices for all particles
    std::vector<std::vector<BMatrix>> compute_B_matrices(particles_t& p, 
                                             const std::map<std::string, std::vector<double>>& grid_vars,
                                            const double Nnodes);
    
    // Computes the DOF mapping for blocked ordering [active_x, active_y, dirichlet_x, dirichlet_y, inactive_x, inactive_y]
    std::tuple<std::vector<idx_t>, std::vector<idx_t>, idx_t> 
    compute_dof_mapping(particles_t& p, const std::map<std::string, std::vector<int>>& node_info);
    
    // Assembles global external force vector in blocked DOF ordering
    Eigen::VectorXd assemble_global_force_vector(
        particles_t& p,
        std::map<std::string, std::vector<double>>& grid_vars,
        const std::vector<idx_t>& node_to_dof_x,
        const std::vector<idx_t>& node_to_dof_y,
        idx_t num_active);

    // Computes constitutive matrices for all particles
    std::vector<Eigen::Matrix3d> compute_constitutive_matrices(particles_t& p, 
                                                               bool is_plane_stress = true);

    // Assembles the global stiffness matrix using DOF mapping
    Eigen::SparseMatrix<double> 
    assemble_global_stiffness_matrix(
        particles_t& p,
        const std::vector<std::vector<BMatrix>>& B_matrices,
        const std::vector<Eigen::Matrix3d>& D_matrices,
        const std::vector<idx_t>& node_to_dof_x,
        const std::vector<idx_t>& node_to_dof_y,
        idx_t num_active);

    // Computes strain increments at particles from displacement increments
    std::vector<Eigen::Vector3d> compute_strain_increments(
        particles_t& p,
        const std::vector<std::vector<BMatrix>>& B_matrices,
        const Eigen::VectorXd& du,
        const std::vector<idx_t>& node_to_dof_x,
        const std::vector<idx_t>& node_to_dof_y);

    // Computes internal forces from particle stresses
    Eigen::VectorXd compute_internal_forces(
        particles_t& p,
        const std::vector<std::vector<BMatrix>>& B_matrices,
        const std::vector<Eigen::Vector3d>& sigma_p,
        const std::vector<Eigen::Vector3d>& sigma_p0,
        const std::vector<idx_t>& node_to_dof_x,
        const std::vector<idx_t>& node_to_dof_y);
};
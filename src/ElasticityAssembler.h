#pragma once

#include <Eigen/Dense>     
#include <Eigen/Sparse>     
#include <particles.h>     
#include "mpm_data.h"      
#include "DofMapping.h"
#include <vector>           
#include <map>
#include <tuple>
#include <array>

using idx_t = dof::idx_t;
using ElasticityDOFCounts = dof::VectorDOFCounts;
using ElasticityPivotArrays = dof::VectorPivotArrays;
using ElasticityDOFMapping = dof::VectorDOFMapping;

struct ParticleNodeBMatrix {
    idx_t node;
    Eigen::Matrix<double, 3, 2> matrix;

    ParticleNodeBMatrix() {
        matrix.setZero();
    }
};

using ParticleLocalBMatrixSet = std::array<ParticleNodeBMatrix, 4>;
using particle_Bmatrices = std::vector<ParticleLocalBMatrixSet>;

class ElasticityAssembler {
private:
    

public:
    // Constructor
    ElasticityAssembler();
    
    // Destructor
    ~ElasticityAssembler() = default;

    // Function to map a grid variable to a dof-ordered Eigen vector
    Eigen::VectorXd map_gridvar_to_dof_vec(const std::map<std::string, 
                                            std::vector<double>>& grid_vars,
                                            std::string var_name,
                                            idx_t component,
                                            const ElasticityDOFMapping& dof_map);

    void map_dof_vec_to_gridvar(const Eigen::VectorXd& var_dof,
                                std::map<std::string, std::vector<double>>& grid_vars,
                                std::string var_name,
                                idx_t component,
                                const ElasticityDOFMapping& dof_map);
    
    // Precomputes strain-displacement B-matrices for all particles
    particle_Bmatrices compute_B_matrices(particles_t& p);
    
    // Computes the DOF mapping
    ElasticityDOFMapping compute_elasticity_dof_mapping(particles_t& p, const std::map<std::string, std::vector<int>>& node_info);
    
    // Maps from grid node and component to global DOF index
    idx_t grid_to_dof_mapping(
        idx_t node_id, 
        int component, 
        const ElasticityDOFMapping& dof_map) const;
    
    // Maps from global DOF index to grid node and component  
    std::pair<idx_t, int> dof_to_grid_mapping(
        idx_t dof_index,
        const ElasticityDOFMapping& dof_map) const;
    
    // Assembles global external force vector in blocked DOF ordering
    Eigen::VectorXd assemble_global_force_vector(
        particles_t& p,
        std::map<std::string, std::vector<double>>& grid_vars,
        const ElasticityDOFMapping& dof_map);

    // Computes constitutive matrices for all particles
    std::vector<Eigen::Matrix3d> compute_constitutive_matrices(particles_t& p, 
                                                               bool is_plane_stress = true);

    // Assembles the global stiffness matrix using DOF mapping
    Eigen::SparseMatrix<double> assemble_global_stiffness_matrix(
        particles_t& p,
        const particle_Bmatrices& particle_Bmatrices,
        const std::vector<Eigen::Matrix3d>& D_matrices,
        const ElasticityDOFMapping& dof_map);

    // Increments displacement and stores it in grid_vars, returns updated displacement vector
    Eigen::VectorXd increment_displacement(
        const Eigen::VectorXd& du,
        Eigen::VectorXd& u,
        std::map<std::string, std::vector<double>>& grid_vars,
        const ElasticityDOFMapping& dof_map);

    // Computes strains from displacement and updates particle properties
    void compute_strain(
        const std::map<std::string, std::vector<double>>& grid_vars,
        particles_t& p,
        const particle_Bmatrices& particle_Bmatrices);

    // Computes stress from strain and updates particle stress properties
    void compute_stress(
        particles_t& p,
        const std::vector<Eigen::Matrix3d>& D_matrices);

    // Computes internal force increment from particle stresses in ptcls.dprops
    Eigen::VectorXd compute_internal_forces(
        particles_t& p,
        const particle_Bmatrices& particle_Bmatrices,
        std::map<std::string, std::vector<double>>& grid_vars,
        const ElasticityDOFMapping& dof_map);
        
    // Computes history field H for all particles
    void compute_History_Field(
        particles_t& p,
        bool is_plane_stress);

        // Assembles penalty terms for weak Dirichlet boundary conditions
    std::tuple<Eigen::VectorXd, Eigen::VectorXd, Eigen::SparseMatrix<double>> assemble_penalty_terms(
        particles_t& p,
        Eigen::VectorXd& displacement,
        const ElasticityDOFMapping& dof_map);

};
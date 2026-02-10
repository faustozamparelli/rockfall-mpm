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

// Structure to hold DOF counts
struct DOFCounts {
    idx_t x;  // Number of x-direction DOFs
    idx_t y;  // Number of y-direction DOFs
    
    DOFCounts() : x(0), y(0) {}
    DOFCounts(idx_t x_count, idx_t y_count) : x(x_count), y(y_count) {}
};

// Structure to hold pivot arrays for both directions
struct PivotArrays {
    std::vector<idx_t> x;  // Pivot array for x-direction DOFs
    std::vector<idx_t> y;  // Pivot array for y-direction DOFs
    
    PivotArrays() = default;
    PivotArrays(size_t size) : x(size, 0), y(size, 0) {}
};

// Structure to hold DOF mapping information
struct DOFMapping {
    PivotArrays pivot;      // Pivot arrays for both directions
    DOFCounts ndofs;        // Number of active DOFs
    DOFCounts ndir;         // Number of Dirichlet DOFs
    idx_t total_size;       // Total size of global system
    
    DOFMapping() : total_size(0) {}
};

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
                                            const DOFMapping& dof_map);

    void map_dof_vec_to_gridvar(const Eigen::VectorXd& var_dof,
                                std::map<std::string, std::vector<double>>& grid_vars,
                                std::string var_name,
                                idx_t component,
                                const DOFMapping& dof_map);
    
    // Precomputes strain-displacement B-matrices for all particles
    std::vector<std::vector<BMatrix>> compute_B_matrices(particles_t& p, 
                                             const std::map<std::string, std::vector<double>>& grid_vars,
                                            const double Nnodes);
    
    // Computes the DOF mapping
    DOFMapping compute_dof_mapping(particles_t& p, const std::map<std::string, std::vector<int>>& node_info);
    
    // Maps from grid node and component to global DOF index
    idx_t grid_to_dof_mapping(
        idx_t node_id, 
        int component, 
        const DOFMapping& dof_map) const;
    
    // Maps from global DOF index to grid node and component  
    std::pair<idx_t, int> dof_to_grid_mapping(
        idx_t dof_index,
        const DOFMapping& dof_map) const;
    
    // Assembles global external force vector in blocked DOF ordering
    Eigen::VectorXd assemble_global_force_vector(
        particles_t& p,
        std::map<std::string, std::vector<double>>& grid_vars,
        const DOFMapping& dof_map);

    // Computes constitutive matrices for all particles
    std::vector<Eigen::Matrix3d> compute_constitutive_matrices(particles_t& p, 
                                                               bool is_plane_stress = true);

    // Assembles the global stiffness matrix using DOF mapping
    Eigen::SparseMatrix<double> assemble_global_stiffness_matrix(
        particles_t& p,
        const std::vector<std::vector<BMatrix>>& B_matrices,
        const std::vector<Eigen::Matrix3d>& D_matrices,
        const DOFMapping& dof_map);

    // Increments displacement and stores it in grid_vars, returns updated displacement vector
    Eigen::VectorXd increment_displacement(
        const Eigen::VectorXd& du,
        Eigen::VectorXd& u,
        std::map<std::string, std::vector<double>>& grid_vars,
        const DOFMapping& dof_map);

    // Computes strains from displacement and updates particle properties
    void increment_strain(
        const std::map<std::string, std::vector<double>>& grid_vars,
        particles_t& p,
        const std::vector<std::vector<BMatrix>>& B_matrices);

    // Computes stress from strain and updates particle stress properties
    void compute_stress(
        particles_t& p,
        const std::vector<Eigen::Matrix3d>& D_matrices);

    // Computes internal force increment from particle stresses in ptcls.dprops
    Eigen::VectorXd compute_internal_forces(
        particles_t& p,
        const std::vector<std::vector<BMatrix>>& B_matrices,
        std::map<std::string, std::vector<double>>& grid_vars,
        const DOFMapping& dof_map);
        
    // Computes history field H for all particles
    void compute_History_Field(
        particles_t& p,
        bool is_plane_stress);

};
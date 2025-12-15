#include "ElasticitySolver_new.h"
#include <iostream>
#include <cmath>


// ElasticitySolver constructor
ElasticitySolver_new::ElasticitySolver_new(){
}

// Function to precompute B-matrices for all particles
std::vector<std::vector<BMatrix>> ElasticitySolver_new::compute_B_matrices(
    particles_t& p, 
    const std::map<std::string, std::vector<double>>& grid_vars, const double Nnodes) {

    // initialize B-matrices
    std::vector<std::vector<BMatrix>> B_matrices(p.num_particles, std::vector<BMatrix>(Nnodes));
    for (idx_t ip=0; ip<p.num_particles;++ip){

        double x_p = p.x[ip];
        double y_p = p.y[ip];

        // get the cell in which the particle lies
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        
        // Compute B-matrix for this particle
        for (int inode = 0; inode < 4; ++inode) {
             idx_t global_node = icell.gt(inode);

            // Shape function gradients at particle location
            double dNI_dx = icell.shg(x_p, y_p, 0, inode);  
            double dNI_dy = icell.shg(x_p, y_p, 1, inode);  

            //x-column
            B_matrices[ip][global_node].B(0,0) = dNI_dx;  
            B_matrices[ip][global_node].B(2,0) = dNI_dy;  

             //y-column
            B_matrices[ip][global_node].B(1,1) = dNI_dy;  
            B_matrices[ip][global_node].B(2,1) = dNI_dx;  
        }
    }
    return B_matrices;
}

// Function to assemble global external force vector in blocked DOF ordering
Eigen::VectorXd ElasticitySolver_new::assemble_global_force_vector(
    particles_t& p,
    std::map<std::string, std::vector<double>>& grid_vars,
    const std::vector<idx_t>& node_to_dof_x,
    const std::vector<idx_t>& node_to_dof_y) {
    
    // Step 1: Compute external forces at particle level
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        // Get particle properties
        double b_x = p.dprops["b_x_p"][ip];  // Body force x-component
        double b_y = p.dprops["b_y_p"][ip];  // Body force y-component
        double t_x = p.dprops["t_x_p"][ip];  // Traction force x-component
        double t_y = p.dprops["t_y_p"][ip];  // Traction force y-component
        
        // Get particle volume 
        double V_p = p.dprops["V_p"][ip];
        
        // Compute volumetric body forces
        double f_ext_x = b_x * V_p;
        double f_ext_y = b_y * V_p;
        
        // Store external forces in particle properties
        p.dprops["f_ext_x_p"][ip] = f_ext_x;
        p.dprops["f_ext_y_p"][ip] = f_ext_y;

        // TODO: still need to handle the traction boundary forces
    }
    
    // Step 2: Use p2g kernel to map particle external forces to grid nodes
    p.p2g(grid_vars, {"f_ext_x_p", "f_ext_y_p"}, {"f_ext_x_g", "f_ext_y_g"});
    
    // Step 3: Initialize external force vector with correct DOF ordering
    idx_t num_nodes = p.grid.num_global_nodes();
    idx_t matrix_size = 2 * num_nodes;  // 2D problem: 2 DOFs per node
    Eigen::VectorXd f_ext(matrix_size);
    f_ext.setZero();
    
    // Step 4: Map grid forces to global DOF ordering
    const auto& f_ext_x_g = grid_vars["f_ext_x_g"];
    const auto& f_ext_y_g = grid_vars["f_ext_y_g"];
    
    for (idx_t inode = 0; inode < num_nodes; ++inode) {
        idx_t dof_x = node_to_dof_x[inode];
        idx_t dof_y = node_to_dof_y[inode];
        
        f_ext[dof_x] = f_ext_x_g[inode];
        f_ext[dof_y] = f_ext_y_g[inode];
    }
    
    return f_ext;
}

// Function to compute constitutive matrices for all particles
std::vector<Eigen::Matrix3d> ElasticitySolver_new::compute_constitutive_matrices(
    particles_t& p, 
    bool is_plane_stress) {
    
    std::vector<Eigen::Matrix3d> D_matrices(p.num_particles);
    
    // Compute constitutive matrix for each particle
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        double E = p.dprops["Young_p"][ip];   // Young's modulus
        double nu = p.dprops["Poisson_p"][ip]; // Poisson's ratio
        
        // Compute Lamé parameters
        double lambda, mu;
        
        lambda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        mu = E / (2.0 * (1.0 + nu));
        
        // Initialize constitutive matrix
        Eigen::Matrix3d D;
        D.setZero();
        
        if (is_plane_stress) {
            // modify lambda for plane stress condition
            lambda = 2.0 * lambda * mu / (lambda + 2.0 * mu);  
        }

        D(0,0) = lambda + 2.0 * mu;  
        D(1,1) = lambda + 2.0 * mu;  
        D(0,1) = lambda;             
        D(1,0) = lambda;             
        D(2,2) = mu;                 
        
        
        // Store constitutive matrix for this particle
        D_matrices[ip] = D;
    }
        
    return D_matrices;
}

// Function to compute DOF mapping for blocked ordering
std::tuple<std::vector<idx_t>, std::vector<idx_t>, idx_t> 
ElasticitySolver_new::compute_dof_mapping(particles_t& p) {
    
    idx_t num_nodes = p.grid.num_global_nodes();
    
    // Step 1: Identify active nodes
    std::vector<char> is_active(num_nodes, 0);
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        for (int inode = 0; inode < 4; ++inode) {
            is_active[icell.gt(inode)] = 1;
        }
    }
    
    // Step 2: Count active nodes
    idx_t num_active = 0;
    for (idx_t inode = 0; inode < num_nodes; ++inode) {
        if (is_active[inode]) {
            num_active++;
        }
    }
    
    idx_t num_inactive = num_nodes - num_active;
    
    // Step 3: Create mapping from global node ID to DOF index in single loop
    std::vector<idx_t> node_to_dof_x(num_nodes), node_to_dof_y(num_nodes);
    idx_t active_idx = 0, inactive_idx = 0;
    
    for (idx_t inode = 0; inode < num_nodes; ++inode) {
        if (is_active[inode]) {
            // Active nodes: [0...num_active-1] for x, [num_active...2*num_active-1] for y
            node_to_dof_x[inode] = active_idx;
            node_to_dof_y[inode] = active_idx + num_active;
            active_idx++;
        } else {
            // Inactive nodes: [2*num_active...] for x, [2*num_active+num_inactive...] for y  
            node_to_dof_x[inode] = 2 * num_active + inactive_idx;
            node_to_dof_y[inode] = 2 * num_active + num_inactive + inactive_idx;
            inactive_idx++;
        }
    }
    
    std::cout << "DOF ordering: [active_x(" << num_active << "), active_y(" << num_active 
              << "), inactive_x(" << num_inactive << "), inactive_y(" << num_inactive << ")]" << std::endl;
    
    return std::make_tuple(node_to_dof_x, node_to_dof_y, num_active);
}

// Function to assemble global stiffness matrix
Eigen::SparseMatrix<double> 
ElasticitySolver_new::assemble_global_stiffness_matrix(
    particles_t& p,
    const std::vector<std::vector<BMatrix>>& B_matrices,
    const std::vector<Eigen::Matrix3d>& D_matrices,
    const std::vector<idx_t>& node_to_dof_x,
    const std::vector<idx_t>& node_to_dof_y,
    idx_t num_active) {
    
    idx_t num_nodes = p.grid.num_global_nodes();
    idx_t num_inactive = num_nodes - num_active;
    idx_t matrix_size = 2 * num_nodes;  // 2D problem: 2 DOFs per node
    
    std::vector<Eigen::Triplet<double>> triplets;
    triplets.reserve(2 * num_inactive + p.num_particles * 16); 
    
    // Step 3: Add stiffness contributions for active nodes only
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        double volume_p = p.dprops["V_p"][ip];
        
        // Compute element stiffness matrix contributions
        for (int i = 0; i < 4; ++i) {
            idx_t inode = icell.gt(i);
            for (int j = 0; j < 4; ++j) {
                idx_t jnode = icell.gt(j);
                
                // Compute local 2x2 stiffness matrix block K_ij = B_i^T * D * B_j * V_p
                Eigen::Matrix2d K_ij;
                
                // K_xx: 
                K_ij(0,0) = B_matrices[ip][inode].B.col(0).transpose() * 
                           D_matrices[ip] * 
                           B_matrices[ip][jnode].B.col(0);
                           
                // K_xy: 
                K_ij(0,1) = B_matrices[ip][inode].B.col(0).transpose() * 
                           D_matrices[ip] * 
                           B_matrices[ip][jnode].B.col(1);
                           
                // K_yx: 
                K_ij(1,0) = B_matrices[ip][inode].B.col(1).transpose() * 
                           D_matrices[ip] * 
                           B_matrices[ip][jnode].B.col(0);
                           
                // K_yy:
                K_ij(1,1) = B_matrices[ip][inode].B.col(1).transpose() * 
                           D_matrices[ip] * 
                           B_matrices[ip][jnode].B.col(1);
                
                // Scale by particle volume
                K_ij *= volume_p;
                
                // Add stiffness contributions using the new DOF mapping
                idx_t global_i_x = node_to_dof_x[inode];  
                idx_t global_i_y = node_to_dof_y[inode];  
                idx_t global_j_x = node_to_dof_x[jnode];  
                idx_t global_j_y = node_to_dof_y[jnode];  
                
                triplets.emplace_back(global_i_x, global_j_x, K_ij(0,0)); // K_xx
                triplets.emplace_back(global_i_x, global_j_y, K_ij(0,1)); // K_xy
                triplets.emplace_back(global_i_y, global_j_x, K_ij(1,0)); // K_yx
                triplets.emplace_back(global_i_y, global_j_y, K_ij(1,1)); // K_yy
            }
        }
    }
    
    // Step 4: Add identity for inactive nodes only
    for (idx_t inode = 0; inode < num_nodes; ++inode) {
        if (node_to_dof_x[inode] >= 2 * num_active) {  // This is an inactive node
            idx_t dof_x = node_to_dof_x[inode];  // Inactive x DOF
            idx_t dof_y = node_to_dof_y[inode];  // Inactive y DOF
            
            triplets.emplace_back(dof_x, dof_x, 1.0); // Identity for u_x = 0
            triplets.emplace_back(dof_y, dof_y, 1.0); // Identity for u_y = 0
        }
    }
    
    // Create sparse matrix
    Eigen::SparseMatrix<double> K_global(matrix_size, matrix_size);
    K_global.setFromTriplets(triplets.begin(), triplets.end());
    
    return K_global;
}



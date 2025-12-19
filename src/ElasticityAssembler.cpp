#include "ElasticityAssembler.h"
#include <iostream>
#include <cmath>
#include <vector>
#include <map>
#include <tuple>


// ElasticityAssembler constructor
ElasticityAssembler::ElasticityAssembler(){
}

// Function to precompute B-matrices for all particles
std::vector<std::vector<BMatrix>> ElasticityAssembler::compute_B_matrices(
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
Eigen::VectorXd ElasticityAssembler::assemble_global_force_vector(
    particles_t& p,
    std::map<std::string, std::vector<double>>& grid_vars,
    const std::vector<idx_t>& node_to_dof_x,
    const std::vector<idx_t>& node_to_dof_y,
    idx_t num_active) {
    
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
    idx_t matrix_size = 2 * num_nodes;  
    Eigen::VectorXd f_ext(matrix_size);
    f_ext.setZero();
    
    // Step 4: Map grid forces to global DOF ordering
    const auto& f_ext_x_g = grid_vars["f_ext_x_g"];
    const auto& f_ext_y_g = grid_vars["f_ext_y_g"];
    
    for (idx_t inode = 0; inode < num_nodes; ++inode) {
        idx_t dof_x = node_to_dof_x[inode];
        idx_t dof_y = node_to_dof_y[inode];
        
        // Apply forces for active DOFs, zero forces for Dirichlet/inactive DOFs
        if (dof_x < num_active) {
            f_ext[dof_x] = f_ext_x_g[inode];  // Active DOF
        } else {
            f_ext[dof_x] = 0.0;  // Dirichlet/inactive DOF: prescribed value = 0
        }
        
        if (dof_y < num_active) {
            f_ext[dof_y] = f_ext_y_g[inode];  // Active DOF  
        } else {
            f_ext[dof_y] = 0.0;  // Dirichlet/inactive DOF: prescribed value = 0
        }
    }
 
    /*for (int i = 0; i < f_ext.size(); ++i) {
       std::cout << "f_ext[" << i << "] = " << f_ext[i] << std::endl;
    }*/
    
    return f_ext;
}

// Function to compute constitutive matrices for all particles
std::vector<Eigen::Matrix3d> ElasticityAssembler::compute_constitutive_matrices(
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

std::tuple<std::vector<idx_t>, std::vector<idx_t>, idx_t> 
ElasticityAssembler::compute_dof_mapping(
    particles_t& p, 
    const std::map<std::string, std::vector<int>>& node_info)
{
    idx_t num_nodes = p.grid.num_global_nodes();


    Eigen::ArrayXi is_dirichlet_x(num_nodes);
    Eigen::ArrayXi is_dirichlet_y(num_nodes);
    Eigen::ArrayXi is_active(num_nodes);

    is_dirichlet_x.setZero();
    is_dirichlet_y.setZero();
    is_active.setZero();

    const auto& bc_x = node_info.at("bc_x");
    const auto& bc_y = node_info.at("bc_y");

    for (idx_t i = 0; i < num_nodes; ++i) {
        is_dirichlet_x(i) = bc_x[i];
        is_dirichlet_y(i) = bc_y[i];
    }

   // Identify active nodes
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        for (int inode = 0; inode < 4; ++inode) {
            idx_t gnode = icell.gt(inode);
            is_active(gnode) = 1;
        }
    }

   // Logical masks
    Eigen::ArrayXi active_x = ((is_active == 1) && (is_dirichlet_x == 0)).cast<int>();
    Eigen::ArrayXi active_y = ((is_active == 1) && (is_dirichlet_y == 0)).cast<int>();
    Eigen::ArrayXi dirichlet_x =  ((is_active == 1) && (is_dirichlet_x == 1)).cast<int>();
    Eigen::ArrayXi dirichlet_y =  ((is_active == 1) && (is_dirichlet_y == 1)).cast<int>();
    Eigen::ArrayXi inactive = ((is_active == 0)).cast<int>();


    // Count DOFs 
    idx_t num_active_x    = active_x.count();
    idx_t num_active_y    = active_y.count();
    idx_t num_dirichlet_x = dirichlet_x.count();
    idx_t num_dirichlet_y = dirichlet_y.count();
    idx_t num_inactive    = inactive.count();
    idx_t num_active = num_active_x + num_active_y;

    idx_t start_active_x    = 0;
    idx_t start_active_y    = start_active_x    + num_active_x;
    idx_t start_dirichlet_x = start_active_y    + num_active_y;
    idx_t start_dirichlet_y = start_dirichlet_x + num_dirichlet_x;
    idx_t start_inactive  = start_dirichlet_y + num_dirichlet_y;

    // Build DOF mapping
    std::vector<idx_t> node_to_dof_x(num_nodes);
    std::vector<idx_t> node_to_dof_y(num_nodes);

    idx_t a_idx = start_active_x;
    idx_t a_idy = start_active_y;
    idx_t d_idx = start_dirichlet_x;
    idx_t d_idy = start_dirichlet_y;
    idx_t i_id = start_inactive;

    for (idx_t i = 0; i < num_nodes; ++i) {
        // x DOF
        if (active_x(i))
            node_to_dof_x[i] = a_idx++;
        else if (dirichlet_x(i))
            node_to_dof_x[i] = d_idx++;
        else
            node_to_dof_x[i] = i_id++;

        // y DOF
        if (active_y(i))
            node_to_dof_y[i] = a_idy++;
        else if (dirichlet_y(i))
            node_to_dof_y[i] = d_idy++;
        else
            node_to_dof_y[i] = i_id++;
    }

    return std::make_tuple(node_to_dof_x, node_to_dof_y, num_active);
}


// Function to assemble global stiffness matrix
Eigen::SparseMatrix<double> 
ElasticityAssembler::assemble_global_stiffness_matrix(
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
    
    // Step 4: Add identity equations for Dirichlet and inactive DOFs
    for (idx_t inode = 0; inode < num_nodes; ++inode) {
        idx_t dof_x = node_to_dof_x[inode];
        idx_t dof_y = node_to_dof_y[inode];
        
        // Apply identity equations for Dirichlet and inactive DOFs
        if (dof_x >= num_active) {
            // This is a Dirichlet or inactive DOF - apply identity equation
            triplets.emplace_back(dof_x, dof_x, 1.0); // Identity: u_x = 0
        }
        if (dof_y >= num_active) {
            // This is a Dirichlet or inactive DOF - apply identity equation  
            triplets.emplace_back(dof_y, dof_y, 1.0); // Identity: u_y = 0
        }
    }
    
    // Create sparse matrix
    Eigen::SparseMatrix<double> K_global(matrix_size, matrix_size);
    K_global.setFromTriplets(triplets.begin(), triplets.end());
    
    return K_global;
}

// Function to compute strain increments at particles from displacement increments on grid
std::vector<Eigen::Vector3d> ElasticityAssembler::compute_strain_increments(
    particles_t& p,
    const std::vector<std::vector<BMatrix>>& B_matrices,
    const Eigen::VectorXd& du,
    const std::vector<idx_t>& node_to_dof_x,
    const std::vector<idx_t>& node_to_dof_y) {
    
    std::vector<Eigen::Vector3d> d_eps_p(p.num_particles);
    
    // Loop over all particles
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        Eigen::Vector3d strain_increment = Eigen::Vector3d::Zero();
        
        // Get the cell for this particle
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        
        // Sum contributions from all nodes in the cell (4 nodes for quadrilateral)
        for (int inode = 0; inode < 4; ++inode) {
            idx_t global_node = icell.gt(inode);
            
            // Extract displacement increments for this node
            Eigen::Vector2d u_node;
            u_node(0) = du(node_to_dof_x[global_node]); // x-displacement
            u_node(1) = du(node_to_dof_y[global_node]); // y-displacement
            
            // Compute strain contribution: B * u_node
            strain_increment += B_matrices[ip][global_node].B * u_node;
        }
        
        d_eps_p[ip] = strain_increment;
    }
    
    return d_eps_p;
}

// Function to compute internal forces from particle stresses
Eigen::VectorXd ElasticityAssembler::compute_internal_forces(
    particles_t& p,
    const std::vector<std::vector<BMatrix>>& B_matrices,
    const std::vector<Eigen::Vector3d>& sigma_p,
    const std::vector<Eigen::Vector3d>& sigma_p0,
    const std::vector<idx_t>& node_to_dof_x,
    const std::vector<idx_t>& node_to_dof_y) {
    
    // Initialize internal force vector
    Eigen::VectorXd f_int = Eigen::VectorXd::Zero(node_to_dof_x.size() + node_to_dof_y.size());
    
    // Loop over all particles
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        // Get particle area (or volume in 3D)
        double A_p = p.dprops.at("V_p")[ip];  // Particle volume (area for 2d)

        // Get the cell for this particle
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        
        // Loop over nodes in the cell (4 nodes for quadrilateral)
        for (int inode = 0; inode < 4; ++inode) {
            idx_t global_node = icell.gt(inode);
            
            // Get B-matrix for this particle-node combination
            const auto& B_ip = B_matrices[ip][global_node].B;
            
            // Compute force contributions: f = B^T * sigma * A_p
            Eigen::Vector2d f_node = B_ip.transpose() * (sigma_p[ip]-sigma_p0[ip]) * A_p;
            
            // Add contributions to global internal force vector
            f_int(node_to_dof_x[global_node]) += f_node(0);  // x-component
            f_int(node_to_dof_y[global_node]) += f_node(1);  // y-component
        }
    }
    
    return f_int;
}
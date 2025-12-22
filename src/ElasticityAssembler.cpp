#include "ElasticityAssembler.h"
#include <iostream>
#include <cmath>
#include <vector>
#include <algorithm> 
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
    const std::vector<idx_t>& pivot_x,
    const std::vector<idx_t>& pivot_y) {
    
        idx_t num_active=0;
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
    
   
    idx_t num_nodes = p.grid.num_global_nodes();
    
    // Step 3: Map grid forces to global DOF ordering
    const auto& f_ext_x_g = grid_vars["f_ext_x_g"];
    const auto& f_ext_y_g = grid_vars["f_ext_y_g"];

    idx_t ndofs_x=*std::max_element(pivot_x.begin(), pivot_x.end());
    idx_t ndofs_y=*std::max_element(pivot_y.begin(), pivot_y.end());
    idx_t ndir_x=-*std::min_element(pivot_x.begin(), pivot_x.end());
    idx_t ndir_y=-*std::min_element(pivot_y.begin(), pivot_y.end());

    Eigen::VectorXd f_ext(ndofs_x+ndofs_y+ndir_x+ndir_y);
    f_ext.setZero();

    for (idx_t inode = 0; inode < num_nodes; ++inode) {
        idx_t dof_x = pivot_x[inode];
        idx_t dof_y = pivot_y[inode];

        if (dof_x == 0 && dof_y == 0) {
            continue; // Inactive node, skip
        } 
        
        // Apply forces for active DOFs, zero forces for Dirichlet nodes
        if (dof_x > 0) {
            f_ext[dof_x-1] = f_ext_x_g[inode];  // Active DOF
        } else if (dof_x < 0) {
            f_ext[ndofs_x+ndofs_y-dof_x-1] = 0.0;  // Dirichlet node
        }

        if (dof_y > 0) {
            f_ext[ndofs_x + dof_y-1] = f_ext_y_g[inode];  // Active DOF
        } else if (dof_y < 0) {
            f_ext[ndofs_x + ndofs_y + ndir_x - dof_y-1] = 0.0;  // Dirichlet node
        }

        /*for (int i = 0; i < f_ext.size(); ++i) {
            if (f_ext[i] != 0.0) {
                std::cout << "f_ext[" << i << "] = " << f_ext[i] << std::endl;
            }
        }*/
    }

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

std::tuple<std::vector<idx_t>, std::vector<idx_t>> 
ElasticityAssembler::compute_dof_mapping(
    particles_t& p, 
    const std::map<std::string, std::vector<int>>& node_info)
{
    idx_t num_nodes = p.grid.num_global_nodes();

    std::vector<idx_t> pivot_x(num_nodes, 0);
    std::vector<idx_t> pivot_y(num_nodes, 0);

    const auto& bc_x = node_info.at("bc_x");
    const auto& bc_y = node_info.at("bc_y");

    idx_t ndof_x=0;
    idx_t ndof_y=0;
    idx_t ndir_x=0;
    idx_t ndir_y=0;

   // Identify active nodes
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        for (int inode = 0; inode < 4; ++inode) {
            idx_t gnode = icell.gt(inode);
            if (pivot_x[gnode] != 0 && pivot_y[gnode] != 0) {
                continue; // already processed
            }
            if (bc_x[gnode] == 1) {
                pivot_x[gnode] = -(++ndir_x); // Dirichlet node: negative value
            } else if (bc_x[gnode] == 0) {
                pivot_x[gnode] = ++ndof_x;
            } // else: leave as NaN (inactive)
            if (bc_y[gnode] == 1) {
                pivot_y[gnode] = -(++ndir_y); // Dirichlet node: negative value
            } else if (bc_y[gnode] == 0) {
                pivot_y[gnode] = ++ndof_y;
            } // else: leave as inactive
        }
    }

    return std::make_tuple(pivot_x, pivot_y);
}


// Function to assemble global stiffness matrix
std::tuple<Eigen::SparseMatrix<double>, Eigen::VectorXd> 
ElasticityAssembler::assemble_global_stiffness_matrix(
    particles_t& p,
    const std::vector<std::vector<BMatrix>>& B_matrices,
    const std::vector<Eigen::Matrix3d>& D_matrices,
    const std::vector<idx_t>& pivot_x,
    const std::vector<idx_t>& pivot_y) {
    
    idx_t num_nodes = p.grid.num_global_nodes();
   
    
    std::vector<Eigen::Triplet<double>> mat_triplets;
    std::vector<Eigen::Triplet<double>> vec_triplets;
    mat_triplets.reserve(p.num_particles * 64);
    vec_triplets.reserve(p.num_particles * 64);

    idx_t ndofs_x=*std::max_element(pivot_x.begin(), pivot_x.end());
    idx_t ndofs_y=*std::max_element(pivot_y.begin(), pivot_y.end());
    idx_t ndir_x=-*std::min_element(pivot_x.begin(), pivot_x.end());
    idx_t ndir_y=-*std::min_element(pivot_y.begin(), pivot_y.end());

    idx_t matrix_size = ndofs_x + ndofs_y + ndir_x + ndir_y;  

    // Step 3: Add stiffness contributions for active nodes only
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        double volume_p = p.dprops["V_p"][ip];
        
        // Compute element stiffness matrix contributions
        for (int i = 0; i < 4; ++i) {
            idx_t inode = icell.gt(i);

            idx_t x_idof = pivot_x[inode];
            if (x_idof > 0) {
                for (int j=0; j<4; ++j){
                    idx_t jnode = icell.gt(j);
                    idx_t x_jdof = pivot_x[jnode];
                    idx_t y_jdof = pivot_y[jnode];

                    double K_ij_xx= B_matrices[ip][inode].B.col(0).transpose() * 
                                D_matrices[ip] * 
                                B_matrices[ip][jnode].B.col(0);
                    K_ij_xx*= volume_p;

                    if (x_jdof > 0) {
                        mat_triplets.emplace_back(x_idof - 1, x_jdof - 1, K_ij_xx);
                    } else {
                        vec_triplets.emplace_back(x_idof - 1, 0, K_ij_xx);
                    }

                    double K_ij_xy= B_matrices[ip][inode].B.col(0).transpose() * 
                                D_matrices[ip] * 
                                B_matrices[ip][jnode].B.col(1);
                    K_ij_xy*= volume_p;

                    if (y_jdof > 0) {
                        mat_triplets.emplace_back(x_idof - 1, ndofs_x + y_jdof - 1, K_ij_xy);
                    } else {
                        vec_triplets.emplace_back(x_idof - 1, 0, K_ij_xy);
                    }

                }
            } 
            idx_t y_idof = pivot_y[inode];

            if (y_idof > 0) {
                for (int j=0; j<4; ++j){
                    idx_t jnode = icell.gt(j);
                    idx_t x_jdof = pivot_x[jnode];
                    idx_t y_jdof = pivot_y[jnode];

                    double K_ij_yx= B_matrices[ip][inode].B.col(1).transpose() * 
                                D_matrices[ip] * 
                                B_matrices[ip][jnode].B.col(0);
                    K_ij_yx*= volume_p;
                    if (x_jdof > 0) {
                        mat_triplets.emplace_back(ndofs_x + y_idof - 1, x_jdof - 1, K_ij_yx);
                    } else {
                        vec_triplets.emplace_back(ndofs_x + y_idof - 1, 0, K_ij_yx);
                    }

                    double K_ij_yy= B_matrices[ip][inode].B.col(1).transpose() * 
                                D_matrices[ip] * 
                                B_matrices[ip][jnode].B.col(1);
                    K_ij_yy*= volume_p;
                    if (y_jdof > 0) {
                        mat_triplets.emplace_back(ndofs_x + y_idof - 1, ndofs_x + y_jdof - 1, K_ij_yy);
                    } else {
                        vec_triplets.emplace_back(ndofs_x + y_idof - 1, 0, K_ij_yy);
                    }

                }

            }

        }
    }

    // Enforce Dirichlet conditions by adding identity entries
    for (idx_t i = 0; i < pivot_x.size(); ++i) {
        if (pivot_x[i] < 0) {
            idx_t row = ndofs_x + ndofs_y - pivot_x[i] - 1;
            mat_triplets.emplace_back(row, row, 1.0);
        }
}
    for (idx_t i = 0; i < pivot_y.size(); ++i) {
        if (pivot_y[i] < 0) {
            idx_t row = ndofs_x + ndofs_y + ndir_x - pivot_y[i] - 1;
            mat_triplets.emplace_back(row, row, 1.0);
    }
}
    
    // Create sparse matrix
    Eigen::SparseMatrix<double> K_global(matrix_size, matrix_size);
    Eigen::SparseMatrix<double> bc_vector(matrix_size, 1);
    K_global.setFromTriplets(mat_triplets.begin(), mat_triplets.end());
    bc_vector.setFromTriplets(vec_triplets.begin(), vec_triplets.end());
    Eigen::VectorXd bc_vect= Eigen::VectorXd(bc_vector);
    return std::make_tuple(K_global, bc_vect);
}

// Function to compute strain increments at particles from displacement increments on grid
std::vector<Eigen::Vector3d> ElasticityAssembler::compute_strain_increments(
    particles_t& p,
    const std::vector<std::vector<BMatrix>>& B_matrices,
    const Eigen::VectorXd& du,
    const std::vector<idx_t>& pivot_x,
    const std::vector<idx_t>& pivot_y) {

    idx_t ndofs_x=*std::max_element(pivot_x.begin(), pivot_x.end());
    idx_t ndofs_y=*std::max_element(pivot_y.begin(), pivot_y.end());
    idx_t ndir_x=-*std::min_element(pivot_x.begin(), pivot_x.end());
    idx_t ndir_y=-*std::min_element(pivot_y.begin(), pivot_y.end());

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
            idx_t dof_x = pivot_x[global_node];
            idx_t dof_y = pivot_y[global_node];

            if (dof_x > 0) {
                u_node(0) = du(dof_x-1); // x-displacement
            } else if (dof_x < 0) {
                u_node(0) = du(ndofs_x+ndofs_y-dof_x-1);
            }

            if (dof_y > 0) {
                u_node(1) = du(ndofs_x+dof_y-1); // y-displacement
            } else if (dof_y < 0) {
                u_node(1) = du(ndofs_x+ndofs_y+ndir_x-dof_y-1);
            }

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
    const std::vector<idx_t>& pivot_x,
    const std::vector<idx_t>& pivot_y) {

    idx_t ndofs_x=*std::max_element(pivot_x.begin(), pivot_x.end());
    idx_t ndofs_y=*std::max_element(pivot_y.begin(), pivot_y.end());
    idx_t ndir_x=-*std::min_element(pivot_x.begin(), pivot_x.end());
    idx_t ndir_y=-*std::min_element(pivot_y.begin(), pivot_y.end());

    idx_t matrix_size=ndofs_x + ndofs_y + ndir_x + ndir_y;
    // Initialize internal force vector
    Eigen::VectorXd f_int = Eigen::VectorXd::Zero(matrix_size);

    // Loop over all particles
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        // Get particle area (or volume in 3D)
        double A_p = p.dprops.at("V_p")[ip];  // Particle volume (area for 2d)

        // Get the cell for this particle
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        
        // Loop over nodes in the cell (4 nodes for quadrilateral)
        for (int inode = 0; inode < 4; ++inode) {
            idx_t global_node = icell.gt(inode);
            idx_t idof_x = pivot_x[global_node];
            idx_t idof_y = pivot_y[global_node];

            idx_t pos_x, pos_y;

            if (idof_x>0){
                pos_x=idof_x-1;
            } else if (idof_x<0) {
                pos_x=ndofs_x + ndofs_y - idof_x-1;
            }
            if (idof_y>0){
                pos_y=ndofs_x + idof_y-1;
            } else if (idof_y<0) {
                pos_y=ndofs_x + ndofs_y + ndir_x - idof_y-1;
            }

            // Get B-matrix for this particle-node combination
            const auto& B_ip = B_matrices[ip][global_node].B;
            
            // Compute force contributions: f = B^T * sigma * A_p
            Eigen::Vector2d f_node = B_ip.transpose() * (sigma_p[ip]-sigma_p0[ip]) * A_p;
            
            // Add contributions to global internal force vector
            f_int(pos_x) += f_node(0);  // x-component
            f_int(pos_y) += f_node(1);  // y-component
        }
    }
    
    return f_int;
}
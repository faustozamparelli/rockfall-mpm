#include "PhaseFieldSolver.h"
#include "LinearSolverUtils.h"
#include <iostream>
#include <cmath>

// PhaseFieldSolver constructor
PhaseFieldSolver::PhaseFieldSolver() {
    std::cout << "PhaseFieldSolver initialized" << std::endl;
}

// Phase field matrix assembly
std::pair<Eigen::SparseMatrix<double>, std::vector<idx_t>> 
PhaseFieldSolver::assemble_matrix(
    const particles_t& p, 
    const quadgrid_t<std::vector<double>>& grid) {
    
    std::vector<char> is_active(grid.num_global_nodes(), 0);
    std::vector<Eigen::Triplet<double>> triplets;
    
    // Reserve space for efficiency (estimate: 4 nodes per particle * 4 nodes = 16 entries per particle)
    triplets.reserve(p.num_particles * 16);

    // Loop over particles - mark active nodes and assemble matrix
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        
        // Get particle position and volume and l0
        double x_p = p.x[ip];                        // Particle x-coordinate
        double y_p = p.y[ip];                        // Particle y-coordinate
        double Omega_p = p.dprops.at("V_p")[ip];     // Particle volume (material volume for integration)
        double l0_p = p.dprops.at("ell0_p")[ip];     // Characteristic length scale for phase field
        
        double k_p = p.dprops.at("k_p")[ip];     // phase field parameter k
        double H_p = p.dprops.at("H_p")[ip];     // history field H
        double Gc_p = p.dprops.at("Gc_p")[ip];   // critical energy release rate Gc

        double F_p;
        F_p = (4.0 * l0_p * (1.0 - k_p) * H_p) / Gc_p + 1.0;
        
        
        auto icell = grid[p.ptcl_to_grd[ip]];
        
        // Mark all 4 nodes as active
        for (int inode = 0; inode < 4; ++inode) {
            is_active[icell.gt(inode)] = true;
        }
        
        // Assemble matrix entries
        for (int inode = 0; inode < 4; ++inode) {
            for (int jnode = 0; jnode < 4; ++jnode) {
                double N_I = icell.shp(x_p, y_p, inode);
                double N_J = icell.shp(x_p, y_p, jnode);
                
                // Shape function gradients at particle location
                double dNI_dx = icell.shg(x_p, y_p, 0, inode);  // ∂N_I/∂x
                double dNI_dy = icell.shg(x_p, y_p, 1, inode);  // ∂N_I/∂y
                double dNJ_dx = icell.shg(x_p, y_p, 0, jnode);  // ∂N_J/∂x
                double dNJ_dy = icell.shg(x_p, y_p, 1, jnode);  // ∂N_J/∂y
                
                double k_IJ_p = (F_p * N_J * N_I + 4.0 * l0_p * l0_p * 
                               (dNJ_dx * dNI_dx + dNJ_dy * dNI_dy)) * Omega_p;
                
                if (std::abs(k_IJ_p) > 1e-15) {
                    triplets.emplace_back(icell.gt(inode), icell.gt(jnode), k_IJ_p);
                }
            }
        }
    }
    
    // Create active node list and mapping
    std::vector<idx_t> active_nodes;
    std::vector<idx_t> global_to_active(grid.num_global_nodes(), 0);
    for (idx_t i = 0; i < grid.num_global_nodes(); ++i) {
        if (is_active[i]) {
            global_to_active[i] = active_nodes.size();
            active_nodes.push_back(i);
        }
    }
    
    // Create reduced triplets
    std::vector<Eigen::Triplet<double>> active_triplets;
    for (const auto& t : triplets) {
        active_triplets.emplace_back(global_to_active[t.row()], global_to_active[t.col()], t.value());
    }
    
    // Build reduced matrix
    idx_t n_active = active_nodes.size();
    Eigen::SparseMatrix<double> K_reduced(n_active, n_active);
    K_reduced.setFromTriplets(active_triplets.begin(), active_triplets.end());
    
    std::cout << "Phase field matrix: Active nodes " << n_active << "/" << grid.num_global_nodes()
              << ", Matrix " << n_active << "x" << n_active 
              << " with " << K_reduced.nonZeros() << " non-zeros" << std::endl;
    
    return {K_reduced, active_nodes};
}

// Linear system solver - now uses shared utility
Eigen::VectorXd PhaseFieldSolver::solve(
    const Eigen::SparseMatrix<double>& K_matrix,
    const Eigen::VectorXd& b_vector) {
    
    return LinearSolverUtils::solve_sparse_system(K_matrix, b_vector, "Phase field");
}
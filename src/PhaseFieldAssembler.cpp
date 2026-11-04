#include "PhaseFieldAssembler.h"
#include <iostream>
#include <algorithm>

PhaseFieldAssembler::PhaseFieldAssembler() {
}

PhaseFieldDOFMapping PhaseFieldAssembler::compute_phasefield_dof_mapping(const particles_t& p) const {
    idx_t num_nodes = p.grid.num_global_nodes();
    PhaseFieldDOFMapping dof_map;
    dof_map.pivot.assign(num_nodes, 0);

    idx_t ndofs = 0;
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        for (int inode = 0; inode < 4; ++inode) {
            idx_t gnode = icell.gt(inode);
            if (dof_map.pivot[gnode] == 0) {
                dof_map.pivot[gnode] = ++ndofs;
            }
        }
    }

    dof_map.ndofs = ndofs;
    dof_map.total_size = ndofs;
    return dof_map;
}

Eigen::VectorXd PhaseFieldAssembler::map_gridvar_to_dof_vec(
    const std::map<std::string, std::vector<double>>& grid_vars,
    std::string var_name,
    const PhaseFieldDOFMapping& dof_map) const {

    const auto& var_grid = grid_vars.at(var_name);
    Eigen::VectorXd var_dof(dof_map.total_size);
    var_dof.setZero();

    for (idx_t inode = 0; inode < var_grid.size(); ++inode) {
        idx_t pivot_val = dof_map.pivot[inode];
        if (pivot_val > 0) {
            var_dof[pivot_val - 1] = var_grid[inode];
        }
    }

    return var_dof;
}

void PhaseFieldAssembler::map_dof_vec_to_gridvar(
    const Eigen::VectorXd& var_dof,
    std::map<std::string, std::vector<double>>& grid_vars,
    std::string var_name,
    const PhaseFieldDOFMapping& dof_map) const {

    auto& var_grid = grid_vars[var_name];

    for (idx_t inode = 0; inode < var_grid.size(); ++inode) {
        idx_t pivot_val = dof_map.pivot[inode];
        if (pivot_val > 0) {
            var_grid[inode] = var_dof[pivot_val - 1];
        } else {
            var_grid[inode] = 0.0;
        }
    }
}

Eigen::SparseMatrix<double> PhaseFieldAssembler::assemble_matrix(
    const particles_t& p,
    const std::map<std::string, std::vector<double>>& grid_vars,
    const PhaseFieldDOFMapping& dof_map,
    const ParticleHistoryState* history_state,
    double diag_reg
){

    std::vector<Eigen::Triplet<double>> mat_triplets;
    mat_triplets.reserve(p.num_particles * 16);

    for (idx_t ip=0; ip<p.num_particles; ++ip){
        // get all the particle properties
        double x_p = p.x[ip];                        // Particle x-coordinate
        double y_p = p.y[ip];                        // Particle y-coordinate
        double Omega_p = p.dprops.at("V_p")[ip];     // Particle volume (material volume for integration)
        double l0_p = p.dprops.at("ell0_p")[ip];     // Characteristic length scale for phase field
        
        double k_p = p.dprops.at("k_p")[ip];     // phase field parameter k
        // mode I / mode II parts of the history field
        double H_I_p = history_state ? history_state->h_I[ip] : p.dprops.at("H_I_p")[ip];
        double H_II_p = history_state ? history_state->h_II[ip] : p.dprops.at("H_II_p")[ip];
        double Gc_p = p.dprops.at("Gc_p")[ip];         // mode I critical energy release rate
        double Gc_II_p = p.dprops.at("Gc_II_p")[ip];   // mode II critical energy release rate

        double F_p;
        F_p = 4.0 * l0_p * (1.0 - k_p) * (H_I_p / Gc_p + H_II_p / Gc_II_p) + 1.0;

        auto icell = p.grid[p.ptcl_to_grd[ip]];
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
                    idx_t row_dof = dof_map.pivot[icell.gt(inode)];
                    idx_t col_dof = dof_map.pivot[icell.gt(jnode)];
                    if (row_dof > 0 && col_dof > 0) {
                        mat_triplets.emplace_back(row_dof - 1, col_dof - 1, k_IJ_p);
                    }
                }
            }
        }
    }

    // Tikhonov regularization on every diagonal entry (same pattern as elasticity assembler)
    if (diag_reg != 0.0) {
        for (idx_t i = 0; i < dof_map.total_size; ++i)
            mat_triplets.emplace_back(i, i, diag_reg);
    }

     // Create sparse matrix
    Eigen::SparseMatrix<double> K(dof_map.total_size, dof_map.total_size);
    K.setFromTriplets(mat_triplets.begin(), mat_triplets.end());

    // Check for zero diagonal entries and set them to identity
    for (idx_t i = 0; i < dof_map.total_size; ++i) {
        if (std::abs(K.coeff(i, i)) < 1e-15) {
            K.coeffRef(i, i) = 1.0;
        }
    }
    
    return K;
}




#include "PhaseFieldAssembler.h"
#include <iostream>
#include <algorithm>

PhaseFieldAssembler::PhaseFieldAssembler() {
}

Eigen::SparseMatrix<double> PhaseFieldAssembler::assemble_matrix(
    const particles_t& p,
    const std::map<std::string, std::vector<double>>& grid_vars,
    const double matrix_size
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
        double H_p = p.dprops.at("H_p")[ip];     // history field H
        double Gc_p = p.dprops.at("Gc_p")[ip];   // critical energy release rate Gc

        double F_p;
        F_p = (4.0 * l0_p * (1.0 - k_p) * H_p) / Gc_p + 1.0;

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
                    mat_triplets.emplace_back(icell.gt(inode), icell.gt(jnode), k_IJ_p);
                }
            }
        }
    }

     // Create sparse matrix
    Eigen::SparseMatrix<double> K(matrix_size, matrix_size);
    K.setFromTriplets(mat_triplets.begin(), mat_triplets.end());
    
    // Check for zero diagonal entries and set them to identity
    for (int i = 0; i < matrix_size; ++i) {
        if (std::abs(K.coeff(i, i)) < 1e-15) {
            K.coeffRef(i, i) = 1.0;
        }
    }
    
    return K;
}




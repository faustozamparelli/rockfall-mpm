#include "ElasticitySolver.h"
#include "LinearSolverUtils.h"
#include <iostream>
#include <cmath>

// BMatrix constructor implementation
BMatrix::BMatrix() {
    // Initialize all components to zero
    for (int i = 0; i < 3; ++i) {
        for (int j = 0; j < 4; ++j) {
            for (int k = 0; k < 2; ++k) {
                B[i][j][k] = 0.0;
            }
        }
    }
}

// ElasticitySolver constructor
ElasticitySolver::ElasticitySolver(double lambda, double mu) 
    : lambda_(lambda), mu_(mu) {
    std::cout << "ElasticitySolver initialized with lambda = " << lambda_ 
              << ", mu = " << mu_ << std::endl;
}

// Function to precompute B-matrices for all particles
std::vector<BMatrix> ElasticitySolver::precompute_B_matrices(
    const particles_t& p, 
    const quadgrid_t<std::vector<double>>& grid) {
    
    std::vector<BMatrix> B_matrices(p.num_particles);
        
    // Loop over all particles
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        double x_p = p.x[ip];
        double y_p = p.y[ip];
        
        auto icell = grid[p.ptcl_to_grd[ip]];
        
        // Compute B-matrix for this particle
        for (int inode = 0; inode < 4; ++inode) {
            // Shape function gradients at particle location
            double dNI_dx = icell.shg(x_p, y_p, 0, inode);  // ∂N_I/∂x
            double dNI_dy = icell.shg(x_p, y_p, 1, inode);  // ∂N_I/∂y
            
            // Strain component xx (ε_xx = ∂u_x/∂x)
            B_matrices[ip].B[0][inode][0] = dNI_dx;  // ∂N_I/∂x for u_x
            B_matrices[ip].B[0][inode][1] = 0.0;     // no contribution from u_y
            
            // Strain component yy (ε_yy = ∂u_y/∂y)
            B_matrices[ip].B[1][inode][0] = 0.0;     // no contribution from u_x
            B_matrices[ip].B[1][inode][1] = dNI_dy;  // ∂N_I/∂y for u_y
            
            // Strain component xy (ε_xy = (1/2)(∂u_x/∂y + ∂u_y/∂x))
            B_matrices[ip].B[2][inode][0] = 0.5 * dNI_dy;  // (1/2) * ∂N_I/∂y for u_x
            B_matrices[ip].B[2][inode][1] = 0.5 * dNI_dx;  // (1/2) * ∂N_I/∂x for u_y
        }
    }
    return B_matrices;
}

// Principal strains computation
std::tuple<double, double, double, double> 
ElasticitySolver::compute_principal_strains_2D(double eps_xx, double eps_yy, double eps_xy) {
    
    // Principal strains (eigenvalues)
    double trace = eps_xx + eps_yy;
    double det = eps_xx * eps_yy - eps_xy * eps_xy;
    double discriminant = trace * trace - 4.0 * det;
    
    if (discriminant < 0.0) discriminant = 0.0; // Numerical safety
    
    double eps_1 = 0.5 * (trace + std::sqrt(discriminant));  // Maximum principal strain
    double eps_2 = 0.5 * (trace - std::sqrt(discriminant));  // Minimum principal strain
    
    // Principal directions (eigenvectors)
    double cos_theta, sin_theta;
    if (std::abs(eps_xy) < 1e-12) {
        // No shear strain - principal axes align with coordinate axes
        cos_theta = 1.0;
        sin_theta = 0.0;
    } else {
        // Eigenvector corresponding to eps_1
        double v_x = eps_xy;
        double v_y = eps_1 - eps_xx;
        double norm = std::sqrt(v_x * v_x + v_y * v_y);
        cos_theta = v_x / norm;
        sin_theta = v_y / norm;
    }
    
    return {eps_1, eps_2, cos_theta, sin_theta};
}

// Stress splitting computation
std::tuple<double, double, double, double, double, double> 
ElasticitySolver::compute_stress_split_2D(double eps_xx, double eps_yy, double eps_xy) {
    
    // Compute principal strains and directions
    auto [eps_1, eps_2, cos_theta, sin_theta] = compute_principal_strains_2D(eps_xx, eps_yy, eps_xy);
    
    // compute positive and negative parts
    double eps_1_pos = macaulay_bracket(eps_1);   // <eps_1>
    double eps_2_pos = macaulay_bracket(eps_2);   // <eps_2>
    double eps_1_neg = eps_1 - eps_1_pos;         // eps_1 - <eps_1>
    double eps_2_neg = eps_2 - eps_2_pos;         // eps_2 - <eps_2>
    
    // Trace decomposition
    double tr_eps = eps_xx + eps_yy;
    double tr_eps_pos = macaulay_bracket(tr_eps);  // <Tr[ε]>
    double tr_eps_neg = tr_eps - tr_eps_pos;       // Tr[ε] - <Tr[ε]>
    
    // Principal stress components
    // σ⁺ in principal directions
    double sigma_1_pos = lambda_ * tr_eps_pos + 2.0 * mu_ * eps_1_pos;
    double sigma_2_pos = lambda_ * tr_eps_pos + 2.0 * mu_ * eps_2_pos;
    
    // σ⁻ in principal directions  
    double sigma_1_neg = lambda_ * tr_eps_neg + 2.0 * mu_ * eps_1_neg;
    double sigma_2_neg = lambda_ * tr_eps_neg + 2.0 * mu_ * eps_2_neg;
    
    // Transform back to global coordinate system
    double c = cos_theta;
    double s = sin_theta;
    double c2 = c * c;
    double s2 = s * s;
    double cs = c * s;
    
    // Tensile stress components σ⁺ in global coordinates
    double sigma_xx_pos = sigma_1_pos * c2 + sigma_2_pos * s2;
    double sigma_yy_pos = sigma_1_pos * s2 + sigma_2_pos * c2;
    double sigma_xy_pos = (sigma_1_pos - sigma_2_pos) * cs;
    
    // Compressive stress components σ⁻ in global coordinates
    double sigma_xx_neg = sigma_1_neg * c2 + sigma_2_neg * s2;
    double sigma_yy_neg = sigma_1_neg * s2 + sigma_2_neg * c2;
    double sigma_xy_neg = (sigma_1_neg - sigma_2_neg) * cs;
    
    return {sigma_xx_pos, sigma_yy_pos, sigma_xy_pos, 
            sigma_xx_neg, sigma_yy_neg, sigma_xy_neg};
}

// Degraded stress computation
std::tuple<double, double, double> 
ElasticitySolver::compute_degraded_stress_2D(double eps_xx, double eps_yy, double eps_xy, double k) {
    
    // Compute stress splitting
    auto [sigma_xx_pos, sigma_yy_pos, sigma_xy_pos,
          sigma_xx_neg, sigma_yy_neg, sigma_xy_neg] = 
          compute_stress_split_2D(eps_xx, eps_yy, eps_xy);
    
    // Degradation function g = (1-k)²
    double g = (1.0 - k) * (1.0 - k);
    
    // Apply degradation: σ = g(σ⁺) + σ⁻
    double sigma_xx = g * sigma_xx_pos + sigma_xx_neg;
    double sigma_yy = g * sigma_yy_pos + sigma_yy_neg;
    double sigma_xy = g * sigma_xy_pos + sigma_xy_neg;
    
    return {sigma_xx, sigma_yy, sigma_xy};
}

// Constitutive matrix computation
Eigen::Matrix3d ElasticitySolver::compute_constitutive_matrix_2D(
    double eps_xx, double eps_yy, double eps_xy, double ph_field) {
    
    Eigen::Matrix3d D = Eigen::Matrix3d::Zero();
    
    // Small perturbation for numerical derivatives
    const double h = 1e-8;
    
    // Get reference stress
    auto [sigma_xx_0, sigma_yy_0, sigma_xy_0] = 
        compute_degraded_stress_2D(eps_xx, eps_yy, eps_xy, ph_field);
    
    // Compute derivatives ∂σ/∂ε_xx (column 0)
    auto [sigma_xx_px, sigma_yy_px, sigma_xy_px] = 
        compute_degraded_stress_2D(eps_xx + h, eps_yy, eps_xy, ph_field);
    D(0,0) = (sigma_xx_px - sigma_xx_0) / h;  // ∂σ_xx/∂ε_xx
    D(1,0) = (sigma_yy_px - sigma_yy_0) / h;  // ∂σ_yy/∂ε_xx
    D(2,0) = (sigma_xy_px - sigma_xy_0) / h;  // ∂σ_xy/∂ε_xx
    
    // Compute derivatives ∂σ/∂ε_yy (column 1)
    auto [sigma_xx_py, sigma_yy_py, sigma_xy_py] = 
        compute_degraded_stress_2D(eps_xx, eps_yy + h, eps_xy, ph_field);
    D(0,1) = (sigma_xx_py - sigma_xx_0) / h;  // ∂σ_xx/∂ε_yy
    D(1,1) = (sigma_yy_py - sigma_yy_0) / h;  // ∂σ_yy/∂ε_yy
    D(2,1) = (sigma_xy_py - sigma_xy_0) / h;  // ∂σ_xy/∂ε_yy
    
    // Compute derivatives ∂σ/∂ε_xy (column 2)
    auto [sigma_xx_pxy, sigma_yy_pxy, sigma_xy_pxy] = 
        compute_degraded_stress_2D(eps_xx, eps_yy, eps_xy + h, ph_field);
    D(0,2) = (sigma_xx_pxy - sigma_xx_0) / h;  // ∂σ_xx/∂ε_xy
    D(1,2) = (sigma_yy_pxy - sigma_yy_0) / h;  // ∂σ_yy/∂ε_xy  
    D(2,2) = (sigma_xy_pxy - sigma_xy_0) / h;  // ∂σ_xy/∂ε_xy
    
    return D;
}

// Strain computation from displacements
void ElasticitySolver::compute_strains_from_displacements(
    particles_t& p,
    const std::vector<BMatrix>& B_matrices,
    const quadgrid_t<std::vector<double>>& grid,
    const std::map<std::string, std::vector<double>>& grid_vars) {
    
    for (idx_t ip = 0; ip < p.num_particles; ip++) {
        const auto& B = B_matrices[ip];
        auto icell = grid[p.ptcl_to_grd[ip]];
        
        // Initialize strains
        double eps_xx = 0.0, eps_yy = 0.0, eps_xy = 0.0;
        
        // Sum over all 4 nodes of the cell
        for (int I = 0; I < 4; I++) {
            idx_t node_id = icell.gt(I);
            
            // Get nodal displacements
            double u_x = grid_vars.at("ux")[node_id];
            double u_y = grid_vars.at("uy")[node_id];
            
            // Compute strain components using B-matrix
            eps_xx += B.B[0][I][0] * u_x + B.B[0][I][1] * u_y;  // ∂u_x/∂x
            eps_yy += B.B[1][I][0] * u_x + B.B[1][I][1] * u_y;  // ∂u_y/∂y  
            eps_xy += B.B[2][I][0] * u_x + B.B[2][I][1] * u_y;  // (∂u_x/∂y + ∂u_y/∂x)/2
        }
        
        // Store strain components in particle properties
        p.dprops.at("eps_xx")[ip] = eps_xx;
        p.dprops.at("eps_yy")[ip] = eps_yy;
        p.dprops.at("eps_xy")[ip] = eps_xy;
    }
}

// Internal forces computation
void ElasticitySolver::compute_internal_forces(
    particles_t& p,
    const std::vector<BMatrix>& B_matrices,
    const quadgrid_t<std::vector<double>>& grid,
    std::map<std::string, std::vector<double>>& grid_vars) {
    
    // Clear internal force vectors
    std::fill(grid_vars["f_int_x"].begin(), grid_vars["f_int_x"].end(), 0.0);
    std::fill(grid_vars["f_int_y"].begin(), grid_vars["f_int_y"].end(), 0.0);
    
    for (idx_t ip = 0; ip < p.num_particles; ip++) {
        const auto& B = B_matrices[ip];
        auto icell = grid[p.ptcl_to_grd[ip]];
        
        // Get particle properties
        double k = p.dprops.at("phi_p")[ip];
        double volume = p.dprops.at("V_p")[ip];
        double eps_xx = p.dprops.at("eps_xx")[ip];
        double eps_yy = p.dprops.at("eps_yy")[ip];
        double eps_xy = p.dprops.at("eps_xy")[ip];
        
        // Compute degraded stress
        auto [sigma_xx, sigma_yy, sigma_xy] = compute_degraded_stress_2D(
            eps_xx, eps_yy, eps_xy, k);
        
        // Compute internal forces: f_int = ∫ B^T σ dV = Σ_p B^T σ_p V_p
        for (int I = 0; I < 4; I++) {
            idx_t node_id = icell.gt(I);
            
            // f_int_x contribution
            double f_x = volume * (B.B[0][I][0] * sigma_xx + 
                                   B.B[1][I][0] * sigma_yy +
                                   B.B[2][I][0] * sigma_xy);
            
            // f_int_y contribution  
            double f_y = volume * (B.B[0][I][1] * sigma_xx + 
                                   B.B[1][I][1] * sigma_yy +
                                   B.B[2][I][1] * sigma_xy);
            
            grid_vars["f_int_x"][node_id] += f_x;
            grid_vars["f_int_y"][node_id] += f_y;
        }
    }
}

// Matrix assembly
std::pair<Eigen::SparseMatrix<double>, std::vector<idx_t>> ElasticitySolver::assemble_matrix(
    const particles_t& p,
    const std::vector<BMatrix>& B_matrices,
    const quadgrid_t<std::vector<double>>& grid) {
    
    // First, identify active nodes (nodes that have particles)
    std::vector<char> is_active(grid.num_global_nodes(), 0);
    std::vector<Eigen::Triplet<double>> triplets;
    
    std::cout << "Assembling stiffness matrix for " << p.num_particles << " particles..." << std::endl;
    
    // Loop over all particles to identify active nodes and build stiffness matrix
    for (idx_t ip = 0; ip < p.num_particles; ip++) {
        const auto& B = B_matrices[ip];
        
        // Get particle properties from dprops map
        double ph_field = p.dprops.at("phi_p")[ip];  // Phase field
        double volume = p.dprops.at("V_p")[ip];  // Particle volume
        
        // Get particle strain components
        double eps_xx = p.dprops.at("eps_p_xx")[ip];
        double eps_yy = p.dprops.at("eps_p_yy")[ip]; 
        double eps_xy = p.dprops.at("eps_p_xy")[ip];
        
        // Compute constitutive matrix D for this particle
        Eigen::Matrix3d D = compute_constitutive_matrix_2D(eps_xx, eps_yy, eps_xy, ph_field);
        
        // Get cell containing this particle
        auto icell = grid[p.ptcl_to_grd[ip]];
        
        // Mark nodes of this cell as active
        for (int inode = 0; inode < 4; ++inode) {
            is_active[icell.gt(inode)] = 1;
        }
        
        // Loop over nodes I and J (4x4 = 16 combinations)
        for (int I = 0; I < 4; I++) {
            for (int J = 0; J < 4; J++) {
                
                // Loop over DOF directions i,j (2x2 = 4 combinations)
                for (int i = 0; i < 2; i++) {        // i: u_x=0, u_y=1  
                    for (int j = 0; j < 2; j++) {    // j: u_x=0, u_y=1
                        
                        double K_IJ_ij = 0.0;
                        
                        // Contract with constitutive matrix: D_{lk} B^{jk}_J B^{il}_I
                        // For 2D: l,k ∈ {0,1,2} represent strain components {xx,yy,xy}
                        for (int l = 0; l < 3; l++) {      // σ component
                            for (int k = 0; k < 3; k++) {  // ε component 
                                K_IJ_ij += D(l,k) * B.B[k][J][j] * B.B[l][I][i];
                            }
                        }
                        
                        K_IJ_ij *= volume;  // Multiply by particle volume Ω_p
                        
                        // Get global DOF indices using grid connectivity
                        int global_I_i = icell.gt(I) * 2 + i;  // Global DOF for node I, direction i
                        int global_J_j = icell.gt(J) * 2 + j;  // Global DOF for node J, direction j
                        
                        // Add to triplet list if non-zero
                        if (std::abs(K_IJ_ij) > 1e-14) {
                            triplets.emplace_back(global_I_i, global_J_j, K_IJ_ij);
                        }
                    }
                }
            }
        }
        
        // Progress output every 1000 particles
        if ((ip + 1) % 1000 == 0) {
            std::cout << "  Processed particle " << (ip + 1) << "/" << p.num_particles << std::endl;
        }
    }
    
    // Build list of active nodes and create global-to-active mapping
    std::vector<idx_t> active_nodes;
    std::vector<idx_t> global_to_active(grid.num_global_nodes(), -1);
    
    for (idx_t i = 0; i < grid.num_global_nodes(); ++i) {
        if (is_active[i]) {
            global_to_active[i] = active_nodes.size();
            active_nodes.push_back(i);
        }
    }
    
    std::cout << "  Active nodes: " << active_nodes.size() << " out of " << grid.num_global_nodes() << std::endl;
    
    // Convert global triplets to active node triplets
    std::vector<Eigen::Triplet<double>> active_triplets;
    active_triplets.reserve(triplets.size());
    
    for (const auto& triplet : triplets) {
        idx_t global_row = triplet.row() / 2;  // Convert DOF index back to node index
        idx_t global_col = triplet.col() / 2;
        int dof_row = triplet.row() % 2;       // Get DOF direction (0=x, 1=y)
        int dof_col = triplet.col() % 2;
        
        // Skip if either node is not active
        if (global_to_active[global_row] == -1 || global_to_active[global_col] == -1) {
            continue;
        }
        
        idx_t active_row = global_to_active[global_row] * 2 + dof_row;
        idx_t active_col = global_to_active[global_col] * 2 + dof_col;
        
        active_triplets.emplace_back(active_row, active_col, triplet.value());
    }
    
    // Create reduced stiffness matrix
    idx_t active_dofs = active_nodes.size() * 2;
    Eigen::SparseMatrix<double> K_active(active_dofs, active_dofs);
    K_active.setFromTriplets(active_triplets.begin(), active_triplets.end());
    
    std::cout << "Stiffness matrix assembly complete. Matrix size: " << active_dofs << "x" << active_dofs 
              << ", nnz: " << K_active.nonZeros() << std::endl;
    
    return std::make_pair(K_active, active_nodes);
}



#include "ElasticityAssembler.h"
#include <iostream>
#include <cmath>
#include <vector>
#include <array>
#include <algorithm> 
#include <map>
#include <tuple>  
#include <cstdint>
#include <chrono>
#include <iomanip>


// ElasticityAssembler constructor
ElasticityAssembler::ElasticityAssembler(){
}

// Function to map a grid variable to a dof-ordered Eigen vector
Eigen::VectorXd ElasticityAssembler::map_gridvar_to_dof_vec(
    const std::map<std::string, std::vector<double>>& grid_vars,
    std::string var_name,
    idx_t component,
    const ElasticityDOFMapping& dof_map) {

    const auto& var_grid = grid_vars.at(var_name);
    idx_t num_nodes = var_grid.size();
    Eigen::VectorXd var_dof(dof_map.total_size);
    var_dof.setZero();
    idx_t start_dof, start_dir, pivot_val;
    for (idx_t inode = 0; inode < num_nodes; ++inode) {
        if (component == 0){
            start_dof=0;
            start_dir=dof_map.ndofs.x + dof_map.ndofs.y;
            pivot_val=dof_map.pivot.x[inode];
        } else if (component == 1){
            start_dof=dof_map.ndofs.x;
            start_dir=dof_map.ndofs.x + dof_map.ndofs.y + dof_map.ndir.x;
            pivot_val=dof_map.pivot.y[inode];
        }

        if (pivot_val == 0) {
            continue; // Inactive node, skip
        } else if (pivot_val > 0) {
            var_dof[start_dof + pivot_val - 1] = var_grid[inode]; 
        } else {
            var_dof[start_dir - pivot_val - 1] = 0.0; // Dirichlet node, set to zero
        }
    }
    return var_dof;
}

void ElasticityAssembler::map_dof_vec_to_gridvar(
    const Eigen::VectorXd& var_dof,
    std::map<std::string, std::vector<double>>& grid_vars,
    std::string var_name,
    idx_t component,
    const ElasticityDOFMapping& dof_map) {

    auto& var_grid = grid_vars[var_name];
    idx_t num_nodes = var_grid.size();
    idx_t start_dof, start_dir, pivot_val;
    for (idx_t inode = 0; inode < num_nodes; ++inode) {
        if (component == 0){
            start_dof=0;
            start_dir=dof_map.ndofs.x + dof_map.ndofs.y;
            pivot_val=dof_map.pivot.x[inode];
        } else if (component == 1){
            start_dof=dof_map.ndofs.x;
            start_dir=dof_map.ndofs.x + dof_map.ndofs.y + dof_map.ndir.x;
            pivot_val=dof_map.pivot.y[inode];
        }

        if (pivot_val == 0) {
            continue; // Inactive node, skip
        } else if (pivot_val > 0) {
            var_grid[inode] = var_dof[start_dof + pivot_val - 1]; 
        } else {
            var_grid[inode] = var_dof[start_dir - pivot_val - 1];
        }
    }
}

// Function to precompute B-matrices for all particles
particle_Bmatrices ElasticityAssembler::compute_B_matrices(particles_t& p) {
//for each particle we store 4 B-matrices corresponding to the 4 nodes of the cell it lies in
    using clock = std::chrono::steady_clock;
    using sec = std::chrono::duration<double>;
    const auto t_start = clock::now();

    const auto weak_bc_x_it = p.iprops.find("weak_bc_x");
    const auto weak_bc_y_it = p.iprops.find("weak_bc_y");
    const bool has_weak_bc_flags = (weak_bc_x_it != p.iprops.end() && weak_bc_y_it != p.iprops.end());
    const auto* weak_bc_x = has_weak_bc_flags ? &weak_bc_x_it->second : nullptr;
    const auto* weak_bc_y = has_weak_bc_flags ? &weak_bc_y_it->second : nullptr;

    particle_Bmatrices particle_Bmatrices(p.num_particles); 
    for (idx_t ip=0; ip<p.num_particles;++ip){
        /*if (has_weak_bc_flags && ((*weak_bc_x)[ip] == 1 || (*weak_bc_y)[ip] == 1)) {
            continue;
        }*/
        double x_p = p.x[ip];
        double y_p = p.y[ip];

        // get the cell in which the particle lies
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        
        // Compute B-matrix for this particle
        for (int inode = 0; inode < 4; ++inode) {
            idx_t global_node = icell.gt(inode);
            auto& entry = particle_Bmatrices[ip][inode];
            entry.node = global_node;

            // Shape function gradients at particle location
            double dNI_dx = icell.shg(x_p, y_p, 0, inode);  
            double dNI_dy = icell.shg(x_p, y_p, 1, inode);  

            //x-column
            entry.matrix(0,0) = dNI_dx;  
            entry.matrix(2,0) = dNI_dy;  

             //y-column
            entry.matrix(1,1) = dNI_dy;  
            entry.matrix(2,1) = dNI_dx;  
        }
    }

    const auto t_end = clock::now();
    const double t_ms = sec(t_end - t_start).count();
    std::cout << "  B-matrices assembly [s]: " << std::fixed << std::setprecision(3) << t_ms << "\n\n";

    return particle_Bmatrices;
}

// Function to assemble global external force vector in blocked DOF ordering
Eigen::VectorXd ElasticityAssembler::assemble_global_force_vector(
    particles_t& p,
    std::map<std::string, std::vector<double>>& grid_vars,
    const ElasticityDOFMapping& dof_map) {
    
        idx_t num_active=0;
    const auto& b_x_p = p.dprops.at("b_x_p");
    const auto& b_y_p = p.dprops.at("b_y_p");
    const auto& t_x_p = p.dprops.at("t_x_p");
    const auto& t_y_p = p.dprops.at("t_y_p");
    const auto& V_p = p.dprops.at("V_p");
    auto& f_ext_x_p = p.dprops["f_ext_x_p"];
    auto& f_ext_y_p = p.dprops["f_ext_y_p"];

    // Step 1: Compute external forces at particle level
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        // Get particle properties
        double b_x = b_x_p[ip];  // Body force x-component
        double b_y = b_y_p[ip];  // Body force y-component

        double t_x = t_x_p[ip];  // Traction force x-component
        double t_y = t_y_p[ip];  // Traction force y-component
        
        // Get particle volume 
        double Vp = V_p[ip];
        
        // Compute total external forces: body forces (volumetric) + traction forces (surface)
        // Body forces are multiplied by volume, traction forces are applied directly
        double f_ext_x = b_x * Vp + t_x * Vp;
        double f_ext_y = b_y * Vp + t_y * Vp;
        
        // Store external forces in particle properties
        f_ext_x_p[ip] = f_ext_x;
        f_ext_y_p[ip] = f_ext_y;
    }
    
    // Step 2: Use p2g kernel to map particle external forces to grid nodes
    p.p2g(grid_vars, {"f_ext_x_p", "f_ext_y_p"}, {"f_ext_x_g", "f_ext_y_g"});
    
   
    idx_t num_nodes = p.grid.num_global_nodes();
    Eigen::VectorXd f_ext(dof_map.total_size);
    f_ext.setZero();
    f_ext=map_gridvar_to_dof_vec(grid_vars, "f_ext_x_g", 0, dof_map) + 
          map_gridvar_to_dof_vec(grid_vars, "f_ext_y_g", 1, dof_map);

    return f_ext;
}

// Function to compute constitutive matrices for all particles
void ElasticityAssembler::compute_constitutive_matrices(
    particles_t& p,
    const ParticleStrainState* strain_state,
    bool is_plane_stress,
    std::vector<Eigen::Matrix3d>& D_matrices) {
    using clock = std::chrono::steady_clock;
    using sec = std::chrono::duration<double>;
    const auto t_start = clock::now();

    const auto& Young_p = p.dprops.at("Young_p");
    const auto& Poisson_p = p.dprops.at("Poisson_p");
    const auto& k_p = p.dprops.at("k_p");
    const auto& ph_field_p = p.dprops.at("ph_field_p");
    const auto& eps_xx_p = p.dprops.at("eps_xx_p");
    const auto& eps_yy_p = p.dprops.at("eps_yy_p");
    const auto& gamma_xy_p = p.dprops.at("gamma_xy_p");
    const auto weak_bc_x_it = p.iprops.find("weak_bc_x");
    const auto weak_bc_y_it = p.iprops.find("weak_bc_y");
    const bool has_weak_bc_flags = (weak_bc_x_it != p.iprops.end() && weak_bc_y_it != p.iprops.end());
    const auto* weak_bc_x = has_weak_bc_flags ? &weak_bc_x_it->second : nullptr;
    const auto* weak_bc_y = has_weak_bc_flags ? &weak_bc_y_it->second : nullptr;
    
    D_matrices.resize(p.num_particles);
    last_correction_count = 0;

    // Compute constitutive matrix for each particle
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        /*if (has_weak_bc_flags && ((*weak_bc_x)[ip] == 1 || (*weak_bc_y)[ip] == 1)) {
            D_matrices[ip].setZero();
            continue;
        }*/
        double E = Young_p[ip];   // Young's modulus
        double nu = Poisson_p[ip]; // Poisson's ratio
        double k=k_p[ip];

         // Compute Lamé parameters
        double lambda, mu;
        
        lambda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        mu = E / (2.0 * (1.0 + nu));
        if (is_plane_stress) {
            // modify lambda for plane stress condition
            lambda = 2.0 * lambda * mu / (lambda + 2.0 * mu);  
        }

        //compute degradation form phase field
        auto c=ph_field_p[ip];
        auto g=(1-k)*c*c+k;
        Eigen::Matrix3d D;
        D.setZero();
        if (std::abs(g-1.0) < 1e-12){
            D(0,0) = lambda + 2.0 * mu;
            D(0,1) = lambda;
            D(1,0) = lambda;
            D(1,1) = lambda + 2.0 * mu;
            D(2,2) = mu;
        }
        else
        {
            // use provided strain state (inner iterations) or committed strain in dprops (first inner iteration)
            double exx = strain_state ? strain_state->exx[ip] : eps_xx_p[ip];
            double eyy = strain_state ? strain_state->eyy[ip] : eps_yy_p[ip];
            double gxy = strain_state ? strain_state->gxy[ip] : gamma_xy_p[ip];

            // eigenvalues of strain tensor
            double trace = exx + eyy;
            double det = exx * eyy - (gxy * gxy) / 4.0;
            double discrim = trace * trace - 4.0 * det;
            double lambda1 = 0.5 * (trace + std::sqrt(discrim));
            double lambda2 = 0.5 * (trace - std::sqrt(discrim));

            // count particles where the deadband correction changes the result


            //eigenvectors of strain tensor
            Eigen::Vector2d v1, v2;
            if (std::abs(gxy) > 1e-12) {
                v1 << lambda1 - eyy, gxy / 2.0;
                v2 << lambda2 - eyy, gxy / 2.0;
            } else {
                v1 << 1.0, 0.0;
                v2 << 0.0, 1.0;
            }
            v1.normalize();
            v2.normalize();

            //define Macaulay brackets
            auto macaulay = [](double x) { return std::max(0.0, x); };

            // Cubic Hermite smoothstep replaces the discontinuous Heaviside to eliminate
            // 2-cycle limit cycles in the secant iteration: a discontinuous H causes the
            // fixed-point map to have spectral radius 1 whenever a strain eigenvalue sits
            // near zero, producing an exact period-2 oscillation independent of step size.
            // The smooth ramp over [0, h_eps=1e-4] makes the map a contraction again.
            // Energy error at the ramp boundary: 2μ*(1e-4)²≈1.6e-6 << Gc=0.0027.
            constexpr double h_eps = 1e-5;
            auto heaviside = [h_eps](double x) -> double {
                if (x <= 0.0)   return 0.0;
                if (x >= h_eps) return 1.0;
                const double t = x / h_eps;
                return t * t * (3.0 - 2.0 * t);
            };
            // compute N1=v1*v1^T and N2=v2*v2^T
            Eigen::Matrix2d N1 = v1 * v1.transpose();
            Eigen::Matrix2d N2 = v2 * v2.transpose();
            // compute S=0.5*(v1*v2^T+v2*v1^T)
            Eigen::Matrix2d S = 0.5 * (v1 * v2.transpose() + v2 * v1.transpose());

            // Handle the case of repeated eigenvalues to avoid division by zero
            Eigen::Matrix3d Pplus;
            Pplus.setZero();
            if (std::abs(lambda1 - lambda2) < 1e-12) {
            
                // if the eigenvalues are positive, we can set Pplus to the identity matrix, otherwise we leave it to zero
                if (lambda1>0){
                    Pplus(0,0) = 1.0;
                    Pplus(1,1) = 1.0;
                    Pplus(2,2) = 0.5; // factor of 0.5 for engineering shear strain convention
                }
            } 
            else {

                 // compute the double contractions of N1, N2 and S with the Voigt basis matrices 
                //M1=[1 0; 0 0], M2=[0 0; 0 1], M3=[0 0.5; 0.5 0]
                double S_M1, S_M2, S_M3;
                double N1_M1, N1_M2, N1_M3;
                double N2_M1, N2_M2, N2_M3;

                S_M1 = S(0,0); N1_M1 = N1(0,0); N2_M1 = N2(0,0); 
                S_M2 = S(1,1); N1_M2 = N1(1,1); N2_M2 = N2(1,1);
                S_M3 = (0.5*S(0,1)+0.5*S(1,0)); 
                N1_M3 = (0.5*N1(0,1)+0.5*N1(1,0));
                N2_M3 = (0.5*N2(0,1)+0.5*N2(1,0)); 

                double alpha = 2*(macaulay(lambda1)-macaulay(lambda2))/(lambda1-lambda2);

                Eigen::Matrix2d Y1, Y2, Y3;
                // projection of first Voigt basis matrix M1=[1 0; 0 0]
                Y1=(heaviside(lambda1)*N1_M1)*N1 + (heaviside(lambda2)*N2_M1)*N2+alpha*S_M1*S;
                // projection of second Voigt basis matrix M2=[0 0; 0 1]
                Y2=(heaviside(lambda1)*N1_M2)*N1 + (heaviside(lambda2)*N2_M2)*N2+alpha*S_M2*S;
                // projection of third Voigt basis matrix M3=[0 0.5; 0.5 0]
                Y3=(heaviside(lambda1)*N1_M3)*N1 + (heaviside(lambda2)*N2_M3)*N2+alpha*S_M3*S;


                //assemble Pplus matrix     Pplus(:,j)=[Yj(0,0); Yj(1,1); 2*Yj(0,1)] for j=1,2,3
                Pplus(0,0)= Y1(0,0); Pplus(0,1)= Y1(1,1); Pplus(0,2)= 2*Y1(0,1);
                Pplus(1,0)= Y2(0,0); Pplus(1,1)= Y2(1,1); Pplus(1,2)= 2*Y2(0,1);
                Pplus(2,0)= Y3(0,0); Pplus(2,1)= Y3(1,1); Pplus(2,2)= 2*Y3(0,1);    
            }

            //Define constitutive matrix
            Eigen::Matrix3d K;
            K.setZero();
            K(0,0)=1.0; K(0,1)=1.0; K(1,0)=1.0; K(1,1)=1.0;

            Eigen::Matrix3d I_eng; // identity in engineering strain space
            I_eng.setZero();
            I_eng(0,0)=1.0; I_eng(1,1)=1.0; I_eng(2,2)=0.5;   
        
            Eigen::Matrix3d Dpos, Dneg;
            Dpos = lambda * heaviside(trace) * K + 2.0 * mu * Pplus;
            Dneg = lambda * (1.0 - heaviside(trace)) * K + 2.0 * mu * (I_eng - Pplus);

            D = g*Dpos + Dneg; // Degraded constitutive matrix
        }
        // Store constitutive matrix for this particle
        D_matrices[ip] = D;
    }

    const auto t_end = clock::now();
    const double t_ms = sec(t_end - t_start).count();
    std::cout << "      D-matrices assembly [s]: " << std::fixed << std::setprecision(3) << t_ms << "\n";
}

// Function to compute history field H
void ElasticityAssembler::compute_History_Field(
    particles_t& p,
    ParticleStrainState& strain_state,
    bool is_plane_stress,
    ParticleHistoryState& history_state) {
    
    const auto& Young_p = p.dprops.at("Young_p");
    const auto& Poisson_p = p.dprops.at("Poisson_p");
    const auto& k_p = p.dprops.at("k_p");
    auto& H_p = p.dprops["H_p"];

    const auto& eps_xx_p = strain_state.exx;
    const auto& eps_yy_p = strain_state.eyy;
    const auto& gamma_xy_p = strain_state.gxy;

    history_state.h.resize(p.num_particles);

    // Compute constitutive matrix for each particle
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        double E = Young_p[ip];   // Young's modulus
        double nu = Poisson_p[ip]; // Poisson's ratio
        double k=k_p[ip];
        double H=H_p[ip];

         // Compute Lamé parameters
        double lambda, mu;
        
        lambda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        mu = E / (2.0 * (1.0 + nu));
        if (is_plane_stress) {
            // modify lambda for plane stress condition
            lambda = 2.0 * lambda * mu / (lambda + 2.0 * mu);  
        }

        //define Macaulay brackets
        auto macaulay = [](double x) { return std::max(0.0, x); };

        //get strain from particle properties
        double exx = eps_xx_p[ip];
        double eyy = eps_yy_p[ip];
        double gxy = gamma_xy_p[ip]; // engineering shear strain

        // eigenvalues of strain tensor
        double trace = exx + eyy;
        double det = exx * eyy - (gxy * gxy) / 4.0;
        double discrim = trace * trace - 4.0 * det;
        double lambda1 = 0.5 * (trace + std::sqrt(discrim));
        double lambda2 = 0.5 * (trace - std::sqrt(discrim));

        //eigenvectors of strain tensor
        Eigen::Vector2d v1, v2;
        if (std::abs(gxy) > 1e-12) {
            v1 << lambda1 - eyy, gxy / 2.0;
            v2 << lambda2 - eyy, gxy / 2.0;
        } else {
            v1 << 1.0, 0.0;
            v2 << 0.0, 1.0;
        }
        v1.normalize();
        v2.normalize();
        Eigen::Matrix2d P, L;
        P.col(0) = v1;
        P.col(1) = v2;

        L.setZero();
        L(0,0) = macaulay(lambda1) ;   
        L(1,1) = macaulay(lambda2);


        // positive part of strain tensor
        Eigen::Matrix2d eps_plus = P * L * P.transpose();
        double trace2_plus = eps_plus(0,0)*eps_plus(0,0) + eps_plus(1,1)*eps_plus(1,1) + 2*eps_plus(0,1)*eps_plus(0,1);
        // assemble tensile elastic energy density
        double psi_el_plus=0.5*lambda*macaulay(trace)*macaulay(trace) + mu*trace2_plus;

        
        if (psi_el_plus > H){
            history_state.h[ip] = psi_el_plus;
        } else {
            history_state.h[ip] = H;
        }
    }
}


ElasticityDOFMapping ElasticityAssembler::compute_elasticity_dof_mapping(
    particles_t& p,
    const std::map<std::string, std::vector<int>>& node_info,
    const std::map<std::string, std::vector<double>>& node_info_val)
{
    idx_t num_nodes = p.grid.num_global_nodes();
    const auto weak_bc_x_it = p.iprops.find("weak_bc_x");
    const auto weak_bc_y_it = p.iprops.find("weak_bc_y");
    const bool has_weak_bc_flags = (weak_bc_x_it != p.iprops.end() && weak_bc_y_it != p.iprops.end());
    const auto* weak_bc_x = has_weak_bc_flags ? &weak_bc_x_it->second : nullptr;
    const auto* weak_bc_y = has_weak_bc_flags ? &weak_bc_y_it->second : nullptr;

    // Pre-pass: nodal volume V_I = sum_p N_I(x_p) * V_p.
    // A node whose V_I falls below alpha*hx*hy is under-supported: its shape
    // function weight is too small to produce a well-conditioned stiffness row,
    // so we exclude it from the DOF system entirely (pivot stays 0 = inactive).
    const auto& V_p = p.dprops.at("V_p");
    const double cell_area = p.grid.hx() * p.grid.hy();
    constexpr double activation_alpha = 1e-3;
    const double activation_threshold = activation_alpha * cell_area;
    std::vector<double> nodal_volume(num_nodes, 0.0);
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        const double x_p = p.x[ip];
        const double y_p = p.y[ip];
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        for (int inode = 0; inode < 4; ++inode)
            nodal_volume[icell.gt(inode)] += icell.shp(x_p, y_p, inode) * V_p[ip];
    }

    ElasticityDOFMapping dof_map;
    dof_map.pivot = ElasticityPivotArrays(num_nodes);

    const auto& bc_x = node_info.at("bc_x");
    const auto& bc_y = node_info.at("bc_y");

    // Optional prescribed value arrays (default to zero if not present)
    const std::vector<double>* bc_x_val_ptr = nullptr;
    const std::vector<double>* bc_y_val_ptr = nullptr;
    auto it_xv = node_info_val.find("bc_x_val");
    auto it_yv = node_info_val.find("bc_y_val");
    if (it_xv != node_info_val.end()) bc_x_val_ptr = &it_xv->second;
    if (it_yv != node_info_val.end()) bc_y_val_ptr = &it_yv->second;

    idx_t ndof_x = 0;
    idx_t ndof_y = 0;
    idx_t ndir_x = 0;
    idx_t ndir_y = 0;

    // Identify active nodes
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        for (int inode = 0; inode < 4; ++inode) {
            idx_t gnode = icell.gt(inode);
            if (dof_map.pivot.x[gnode] != 0 && dof_map.pivot.y[gnode] != 0) {
                continue; // already processed
            }
            if (nodal_volume[gnode] < activation_threshold) {
                continue; // under-supported: leave inactive (pivot stays 0)
            }
            if (bc_x[gnode] == 1) {
                dof_map.pivot.x[gnode] = -(++ndir_x); // Dirichlet node: negative value
            } else if (bc_x[gnode] == 0) {
                dof_map.pivot.x[gnode] = ++ndof_x;
            } // else: leave as 0 (inactive)

            if (bc_y[gnode] == 1) {
                dof_map.pivot.y[gnode] = -(++ndir_y); // Dirichlet node: negative value
            } else if (bc_y[gnode] == 0) {
                dof_map.pivot.y[gnode] = ++ndof_y;
            } // else: leave as 0 (inactive)
        }
    }

    // Report nodes that have some particle support but fall below the threshold.
    idx_t n_undersupported = 0;
    for (idx_t gnode = 0; gnode < num_nodes; ++gnode) {
        if (dof_map.pivot.x[gnode] == 0 &&
            nodal_volume[gnode] > 0.0 &&
            nodal_volume[gnode] < activation_threshold)
            ++n_undersupported;
    }
    if (n_undersupported > 0)
        std::cout << "  Node activation: " << n_undersupported
                  << " under-supported nodes excluded"
                  << " (alpha=" << activation_alpha
                  << ", threshold=" << std::scientific << std::setprecision(2)
                  << activation_threshold << std::defaultfloat << ")\n";

    // Set DOF counts
    dof_map.ndofs = ElasticityDOFCounts(ndof_x, ndof_y);
    dof_map.ndir = ElasticityDOFCounts(ndir_x, ndir_y);
    dof_map.total_size = ndof_x + ndof_y + ndir_x + ndir_y;

    // Fill prescribed values for Dirichlet DOFs
    dof_map.prescribed_x.assign(ndir_x, 0.0);
    dof_map.prescribed_y.assign(ndir_y, 0.0);
    if (bc_x_val_ptr) {
        for (idx_t inode = 0; inode < num_nodes; ++inode) {
            idx_t pv = dof_map.pivot.x[inode];
            if (pv < 0) {
                idx_t k = (-pv) - 1; // 0-indexed Dirichlet DOF
                dof_map.prescribed_x[k] = (*bc_x_val_ptr)[inode];
            }
        }
    }
    if (bc_y_val_ptr) {
        for (idx_t inode = 0; inode < num_nodes; ++inode) {
            idx_t pv = dof_map.pivot.y[inode];
            if (pv < 0) {
                idx_t k = (-pv) - 1;
                dof_map.prescribed_y[k] = (*bc_y_val_ptr)[inode];
            }
        }
    }

    return dof_map;
}

// Function to map from grid node and component to global DOF index
idx_t ElasticityAssembler::grid_to_dof_mapping(
    idx_t node_id, 
    int component, 
    const ElasticityDOFMapping& dof_map) const {

    // Validate inputs
    if (node_id >= dof_map.pivot.x.size() || node_id >= dof_map.pivot.y.size()) {
        throw std::out_of_range("Node ID exceeds grid size");
    }
    
    if (component != 0 && component != 1) {
        throw std::invalid_argument("Component must be 0 (x) or 1 (y)");
    }

    idx_t dof_index = 0;
    
    if (component == 0) { // x-component
        idx_t pivot_val = dof_map.pivot.x[node_id];
        if (pivot_val > 0) {
            // Active DOF in x-direction
            dof_index = pivot_val - 1;
        } else if (pivot_val < 0) {
            // Dirichlet DOF in x-direction
            dof_index = dof_map.ndofs.x + dof_map.ndofs.y - pivot_val - 1;
        }
    } else { // component == 1, y-component
        idx_t pivot_val = dof_map.pivot.y[node_id];
        if (pivot_val > 0) {
            // Active DOF in y-direction
            dof_index = dof_map.ndofs.x + pivot_val - 1;
        } else if (pivot_val < 0) {
            // Dirichlet DOF in y-direction
            dof_index = dof_map.ndofs.x + dof_map.ndofs.y + dof_map.ndir.x - pivot_val - 1;
        }
    }
    
    return dof_index;
}

// Function to map from global DOF index to grid node and component
std::pair<idx_t, int> ElasticityAssembler::dof_to_grid_mapping(
    idx_t dof_index,
    const ElasticityDOFMapping& dof_map) const {

    // Validate input
    if (dof_index >= dof_map.total_size) {
        throw std::out_of_range("DOF index exceeds total DOF count");
    }

    idx_t node_id = 0;
    int component = 0;

    if (dof_index < dof_map.ndofs.x) {
        // Active x-DOF
        component = 0;
        idx_t target_pivot = dof_index + 1;
        
        // Find the node with this pivot value in x-direction
        for (idx_t i = 0; i < dof_map.pivot.x.size(); ++i) {
            if (dof_map.pivot.x[i] == target_pivot) {
                node_id = i;
                break;
            }
        }
        
    } else if (dof_index < dof_map.ndofs.x + dof_map.ndofs.y) {
        // Active y-DOF
        component = 1;
        idx_t target_pivot = dof_index - dof_map.ndofs.x + 1;
        
        // Find the node with this pivot value in y-direction
        for (idx_t i = 0; i < dof_map.pivot.y.size(); ++i) {
            if (dof_map.pivot.y[i] == target_pivot) {
                node_id = i;
                break;
            }
        }
        
    } else if (dof_index < dof_map.ndofs.x + dof_map.ndofs.y + dof_map.ndir.x) {
        // Dirichlet x-DOF
        component = 0;
        idx_t target_pivot = -(dof_index - dof_map.ndofs.x - dof_map.ndofs.y + 1);
        
        // Find the node with this pivot value in x-direction
        for (idx_t i = 0; i < dof_map.pivot.x.size(); ++i) {
            if (dof_map.pivot.x[i] == target_pivot) {
                node_id = i;
                break;
            }
        }
        
    } else {
        // Dirichlet y-DOF
        component = 1;
        idx_t target_pivot = -(dof_index - dof_map.ndofs.x - dof_map.ndofs.y - dof_map.ndir.x + 1);
        
        // Find the node with this pivot value in y-direction
        for (idx_t i = 0; i < dof_map.pivot.y.size(); ++i) {
            if (dof_map.pivot.y[i] == target_pivot) {
                node_id = i;
                break;
            }
        }
    }

    return std::make_pair(node_id, component);
}

// Function to assemble global stiffness matrix
Eigen::SparseMatrix<double> ElasticityAssembler::assemble_global_stiffness_matrix(
    particles_t& p,
    const particle_Bmatrices& particle_Bmatrices,
    const std::vector<Eigen::Matrix3d>& D_matrices,
    const ElasticityDOFMapping& dof_map) {

    using clock = std::chrono::steady_clock;
    using sec = std::chrono::duration<double>;
    const auto t_total_start = clock::now();
    const auto& V_p = p.dprops.at("V_p");
    const auto weak_bc_x_it = p.iprops.find("weak_bc_x");
    const auto weak_bc_y_it = p.iprops.find("weak_bc_y");
    const bool has_weak_bc_flags = (weak_bc_x_it != p.iprops.end() && weak_bc_y_it != p.iprops.end());
    const auto* weak_bc_x = has_weak_bc_flags ? &weak_bc_x_it->second : nullptr;
    const auto* weak_bc_y = has_weak_bc_flags ? &weak_bc_y_it->second : nullptr;
    
    std::vector<Eigen::Triplet<double>> mat_triplets;
    mat_triplets.reserve(p.num_particles * 64);

    auto add_coeff = [&](idx_t row, idx_t col, double value) {
        mat_triplets.emplace_back(row, col, value);
    };

    // Step 3: Add stiffness contributions for active nodes only
    const auto t_element_start = clock::now();
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        /*if (has_weak_bc_flags && ((*weak_bc_x)[ip] == 1 || (*weak_bc_y)[ip] == 1)) {
            continue;
        }*/
        const double volume_p = V_p[ip];
        const auto& D = D_matrices[ip];
        const double D00 = D(0,0);
        const double D01 = D(0,1);
        const double D02 = D(0,2);
        const double D10 = D(1,0);
        const double D11 = D(1,1);
        const double D12 = D(1,2);
        const double D20 = D(2,0);
        const double D21 = D(2,1);
        const double D22 = D(2,2);

        // Precompute D * B_j(:,x/y) and active DOFs for j-nodes once per particle
        std::array<idx_t, 4> x_jdof_arr;
        std::array<idx_t, 4> y_jdof_arr;
        std::array<double, 4> d_bjx0_arr;
        std::array<double, 4> d_bjx1_arr;
        std::array<double, 4> d_bjx2_arr;
        std::array<double, 4> d_bjy0_arr;
        std::array<double, 4> d_bjy1_arr;
        std::array<double, 4> d_bjy2_arr;

        for (int j = 0; j < 4; ++j) {
            idx_t jnode = particle_Bmatrices[ip][j].node;
            const auto& B_j = particle_Bmatrices[ip][j].matrix;

            x_jdof_arr[j] = dof_map.pivot.x[jnode];
            y_jdof_arr[j] = dof_map.pivot.y[jnode];

            const double bjx0 = B_j(0,0);
            const double bjx1 = B_j(1,0);
            const double bjx2 = B_j(2,0);
            const double bjy0 = B_j(0,1);
            const double bjy1 = B_j(1,1);
            const double bjy2 = B_j(2,1);

            d_bjx0_arr[j] = D00*bjx0 + D01*bjx1 + D02*bjx2;
            d_bjx1_arr[j] = D10*bjx0 + D11*bjx1 + D12*bjx2;
            d_bjx2_arr[j] = D20*bjx0 + D21*bjx1 + D22*bjx2;
            d_bjy0_arr[j] = D00*bjy0 + D01*bjy1 + D02*bjy2;
            d_bjy1_arr[j] = D10*bjy0 + D11*bjy1 + D12*bjy2;
            d_bjy2_arr[j] = D20*bjy0 + D21*bjy1 + D22*bjy2;
        }
        
        // Compute element stiffness matrix contributions
        for (int i = 0; i < 4; ++i) {
            idx_t inode = particle_Bmatrices[ip][i].node;
            const auto& B_i = particle_Bmatrices[ip][i].matrix;

            const double bix0 = B_i(0,0);
            const double bix1 = B_i(1,0);
            const double bix2 = B_i(2,0);
            const double biy0 = B_i(0,1);
            const double biy1 = B_i(1,1);
            const double biy2 = B_i(2,1);

            const idx_t x_idof = dof_map.pivot.x[inode];
            const idx_t y_idof = dof_map.pivot.y[inode];
            const bool x_active = (x_idof > 0);
            const bool y_active = (y_idof > 0);

            if (!x_active && !y_active) {
                continue;
            }

            const idx_t x_row = x_active ? (x_idof - 1) : 0;
            const idx_t y_row = y_active ? (dof_map.ndofs.x + y_idof - 1) : 0;

            for (int j = 0; j < 4; ++j) {
                const idx_t x_jdof = x_jdof_arr[j];
                const idx_t y_jdof = y_jdof_arr[j];
                const double d_bjx0 = d_bjx0_arr[j];
                const double d_bjx1 = d_bjx1_arr[j];
                const double d_bjx2 = d_bjx2_arr[j];
                const double d_bjy0 = d_bjy0_arr[j];
                const double d_bjy1 = d_bjy1_arr[j];
                const double d_bjy2 = d_bjy2_arr[j];

                if (x_active) {
                    const double K_ij_xx = (bix0*d_bjx0 + bix1*d_bjx1 + bix2*d_bjx2) * volume_p;
                    if (x_jdof > 0) {
                        add_coeff(x_row, x_jdof - 1, K_ij_xx);
                    } else if (x_jdof < 0) {
                        // K_fc: active row, Dirichlet column
                        idx_t dir_col = dof_map.ndofs.x + dof_map.ndofs.y - x_jdof - 1;
                        add_coeff(x_row, dir_col, K_ij_xx);
                    }

                    const double K_ij_xy = (bix0*d_bjy0 + bix1*d_bjy1 + bix2*d_bjy2) * volume_p;
                    if (y_jdof > 0) {
                        add_coeff(x_row, dof_map.ndofs.x + y_jdof - 1, K_ij_xy);
                    } else if (y_jdof < 0) {
                        idx_t dir_col = dof_map.ndofs.x + dof_map.ndofs.y + dof_map.ndir.x - y_jdof - 1;
                        add_coeff(x_row, dir_col, K_ij_xy);
                    }
                }

                if (y_active) {
                    const double K_ij_yx = (biy0*d_bjx0 + biy1*d_bjx1 + biy2*d_bjx2) * volume_p;
                    if (x_jdof > 0) {
                        add_coeff(y_row, x_jdof - 1, K_ij_yx);
                    } else if (x_jdof < 0) {
                        idx_t dir_col = dof_map.ndofs.x + dof_map.ndofs.y - x_jdof - 1;
                        add_coeff(y_row, dir_col, K_ij_yx);
                    }

                    const double K_ij_yy = (biy0*d_bjy0 + biy1*d_bjy1 + biy2*d_bjy2) * volume_p;
                    if (y_jdof > 0) {
                        add_coeff(y_row, dof_map.ndofs.x + y_jdof - 1, K_ij_yy);
                    } else if (y_jdof < 0) {
                        idx_t dir_col = dof_map.ndofs.x + dof_map.ndofs.y + dof_map.ndir.x - y_jdof - 1;
                        add_coeff(y_row, dir_col, K_ij_yy);
                    }
                }
            }

        }
    }
    const auto t_element_end = clock::now();

    // Enforce Dirichlet conditions by adding identity entries
    const auto t_dirichlet_start = clock::now();
    for (idx_t i = 0; i < dof_map.pivot.x.size(); ++i) {
        if (dof_map.pivot.x[i] < 0) {
            idx_t row = dof_map.ndofs.x + dof_map.ndofs.y - dof_map.pivot.x[i] - 1;
            add_coeff(row, row, 1.0);
        }
}
    for (idx_t i = 0; i < dof_map.pivot.y.size(); ++i) {
        if (dof_map.pivot.y[i] < 0) {
            idx_t row = dof_map.ndofs.x + dof_map.ndofs.y + dof_map.ndir.x - dof_map.pivot.y[i] - 1;
            add_coeff(row, row, 1.0);
    }
}
    const auto t_dirichlet_end = clock::now();

    // Create sparse matrix
    Eigen::SparseMatrix<double> K_global(dof_map.total_size, dof_map.total_size);
    const auto t_sparse_build_start = clock::now();
    K_global.setFromTriplets(mat_triplets.begin(), mat_triplets.end());
    const auto t_sparse_build_end = clock::now();

    const auto t_total_end = clock::now();
    const double t_element = sec(t_element_end - t_element_start).count();
    const double t_dirichlet = sec(t_dirichlet_end - t_dirichlet_start).count();
    const double t_sparse_build = sec(t_sparse_build_end - t_sparse_build_start).count();
    const double t_total = sec(t_total_end - t_total_start).count();

    std::cout << "      K assembly internals [s] -> element loop: " << std::fixed << std::setprecision(3) << t_element
              << " | dirichlet: " << t_dirichlet
              << " | setFromTriplets: " << t_sparse_build
              << " | total: " << t_total
              << " | triplets: " << mat_triplets.size()
              << std::endl;

    return K_global;
}

// Function to compute stress from strain state and return particle stress state
void ElasticityAssembler::compute_stress(
    particles_t& p,
    const ParticleStrainState& strain_state,
    const std::vector<Eigen::Matrix3d>& D_matrices,
    ParticleStressState& stress_state) {

    stress_state.sxx.resize(p.num_particles);
    stress_state.syy.resize(p.num_particles);
    stress_state.sxy.resize(p.num_particles);
    const auto& sigma_xx_p = p.dprops.at("sigma_xx_p");
    const auto& sigma_yy_p = p.dprops.at("sigma_yy_p");
    const auto& sigma_xy_p = p.dprops.at("sigma_xy_p");
    const auto weak_bc_x_it = p.iprops.find("weak_bc_x");
    const auto weak_bc_y_it = p.iprops.find("weak_bc_y");
    const bool has_weak_bc_flags = (weak_bc_x_it != p.iprops.end() && weak_bc_y_it != p.iprops.end());
    const auto* weak_bc_x = has_weak_bc_flags ? &weak_bc_x_it->second : nullptr;
    const auto* weak_bc_y = has_weak_bc_flags ? &weak_bc_y_it->second : nullptr;
    
    // Loop over all particles
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        /*if (has_weak_bc_flags && ((*weak_bc_x)[ip] == 1 || (*weak_bc_y)[ip] == 1)) {
            stress_state.sxx[ip] = sigma_xx_p[ip];
            stress_state.syy[ip] = sigma_yy_p[ip];
            stress_state.sxy[ip] = sigma_xy_p[ip];
            continue;
        }*/
        Eigen::Vector3d eps;
        eps << strain_state.exx[ip],
               strain_state.eyy[ip],
               strain_state.gxy[ip];
        
        // Compute stress: sigma = D * eps
        Eigen::Vector3d sigma = D_matrices[ip] * eps;

        stress_state.sxx[ip] = sigma(0);
        stress_state.syy[ip] = sigma(1);
        stress_state.sxy[ip] = sigma(2);
    }
}

// Function to increment displacement and store it in grid_vars
Eigen::VectorXd ElasticityAssembler::increment_displacement(
    const Eigen::VectorXd& du,
    Eigen::VectorXd& Du,
    std::map<std::string, std::vector<double>>& grid_vars,
    const ElasticityDOFMapping& dof_map) {
    
    // Update displacement increment
    Du += du;
    
    // Get number of nodes from grid_vars
    size_t num_nodes = grid_vars["ux"].size();
    
    // Store grid displacements in grid_vars
    map_dof_vec_to_gridvar(Du, grid_vars, "Dux", 0, dof_map);
    map_dof_vec_to_gridvar(Du, grid_vars, "Duy", 1, dof_map);
   
    return Du;
}

// Function to compute strains from displacement and return particle strain state
void ElasticityAssembler::compute_strain(
    const std::map<std::string, std::vector<double>>& grid_vars,
    particles_t& p,
    const particle_Bmatrices& particle_Bmatrices,
    ParticleStrainState& strain_state) {

    const auto& Dux = grid_vars.at("Dux");
    const auto& Duy = grid_vars.at("Duy");
    const auto& eps_xx_p = p.dprops.at("eps_xx_p");
    const auto& eps_yy_p = p.dprops.at("eps_yy_p");
    const auto& gamma_xy_p = p.dprops.at("gamma_xy_p");
    const auto weak_bc_x_it = p.iprops.find("weak_bc_x");
    const auto weak_bc_y_it = p.iprops.find("weak_bc_y");
    const bool has_weak_bc_flags = (weak_bc_x_it != p.iprops.end() && weak_bc_y_it != p.iprops.end());
    const auto* weak_bc_x = has_weak_bc_flags ? &weak_bc_x_it->second : nullptr;
    const auto* weak_bc_y = has_weak_bc_flags ? &weak_bc_y_it->second : nullptr;
    strain_state.exx.resize(p.num_particles);
    strain_state.eyy.resize(p.num_particles);
    strain_state.gxy.resize(p.num_particles);

    // Loop over all particles
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        /*if (has_weak_bc_flags && ((*weak_bc_x)[ip] == 1 || (*weak_bc_y)[ip] == 1)) {
            strain_state.exx[ip] = eps_xx_p[ip];
            strain_state.eyy[ip] = eps_yy_p[ip];
            strain_state.gxy[ip] = gamma_xy_p[ip];
            continue;
        }*/
        Eigen::Vector3d Dstrain = Eigen::Vector3d::Zero();
        
        // Sum contributions from local particle-node entries (4 nodes for quadrilateral)
        for (int inode = 0; inode < 4; ++inode) {
            idx_t global_node = particle_Bmatrices[ip][inode].node;
            
            // Extract displacements for this node from grid_vars
            Eigen::Vector2d Du_node;
            Du_node << Dux[global_node], Duy[global_node];

            // Compute strain contribution: B * u_node
            Dstrain += particle_Bmatrices[ip][inode].matrix * Du_node;
        }
        
        strain_state.exx[ip] = eps_xx_p[ip] + Dstrain(0);
        strain_state.eyy[ip] = eps_yy_p[ip] + Dstrain(1);
        strain_state.gxy[ip] = gamma_xy_p[ip] + Dstrain(2);
    }
}

// Function to compute internal force increment from particle stresses
Eigen::VectorXd ElasticityAssembler::compute_internal_forces(
    particles_t& p,
    const ParticleStressState& stress_state,
    const particle_Bmatrices& particle_Bmatrices,
    std::map<std::string, std::vector<double>>& grid_vars,
    const ElasticityDOFMapping& dof_map) {

    // Initialize internal force vector
    Eigen::VectorXd f_int = Eigen::VectorXd::Zero(dof_map.total_size);

    // Initialize grid internal forces
    idx_t num_nodes = p.grid.num_global_nodes();
    auto& f_int_x_g = grid_vars["f_int_x_g"];
    auto& f_int_y_g = grid_vars["f_int_y_g"];
    const auto& V_p = p.dprops.at("V_p");
    const auto& sigma_xx_p = p.dprops.at("sigma_xx_p");
    const auto& sigma_yy_p = p.dprops.at("sigma_yy_p");
    const auto& sigma_xy_p = p.dprops.at("sigma_xy_p");
    const auto weak_bc_x_it = p.iprops.find("weak_bc_x");
    const auto weak_bc_y_it = p.iprops.find("weak_bc_y");
    const bool has_weak_bc_flags = (weak_bc_x_it != p.iprops.end() && weak_bc_y_it != p.iprops.end());
    const auto* weak_bc_x = has_weak_bc_flags ? &weak_bc_x_it->second : nullptr;
    const auto* weak_bc_y = has_weak_bc_flags ? &weak_bc_y_it->second : nullptr;
    std::fill(f_int_x_g.begin(), f_int_x_g.end(), 0.0);
    std::fill(f_int_y_g.begin(), f_int_y_g.end(), 0.0);

    // Loop over all particles
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        /*if (has_weak_bc_flags && ((*weak_bc_x)[ip] == 1 || (*weak_bc_y)[ip] == 1)) {
            continue;
        }*/
        // Get particle volume
        double A_p = V_p[ip]; 

        // Read reference stress (sigma_p) from particle properties
        Eigen::Vector3d sigma_ip;
        sigma_ip << sigma_xx_p[ip],
               sigma_yy_p[ip],
               sigma_xy_p[ip];

        // Read current stress from returned stress state
        Eigen::Vector3d stress_state_ip;
        stress_state_ip << stress_state.sxx[ip],
                   stress_state.syy[ip],
                   stress_state.sxy[ip];

        // Stress increment: (sigma_p - sigma_0)
        Eigen::Vector3d sigma_increment = stress_state_ip - sigma_ip;

        // Loop over local particle-node entries (4 nodes for quadrilateral)
        for (int inode = 0; inode < 4; ++inode) {
            idx_t global_node = particle_Bmatrices[ip][inode].node;
            
            // Get B-matrix for this particle-node combination
            const auto& B_ip = particle_Bmatrices[ip][inode].matrix;
            
            // Compute force contributions: f = B^T * (sigma_p - sigma_0) * A_p
            Eigen::Vector2d f_node = B_ip.transpose() * sigma_increment * A_p;
            
            // Update grid internal forces
            f_int_x_g[global_node] += f_node(0);
            f_int_y_g[global_node] += f_node(1);
        }
    }
    f_int = map_gridvar_to_dof_vec(grid_vars, "f_int_x_g", 0, dof_map) + 
            map_gridvar_to_dof_vec(grid_vars, "f_int_y_g", 1, dof_map);
    
    return f_int;
}


//Assemble penalty terms for Dirichlet conditions
std::tuple<Eigen::VectorXd, Eigen::VectorXd, Eigen::SparseMatrix<double>> ElasticityAssembler::assemble_penalty_terms(
    particles_t& p,
    Eigen::VectorXd& displacement,
    const ElasticityDOFMapping& dof_map,
    int current_step) {

    const std::vector<std::array<double, 2>> no_boundary_normals;
    return assemble_penalty_terms(p, displacement, dof_map, no_boundary_normals, current_step);
}


//Assemble penalty terms for Dirichlet conditions
std::tuple<Eigen::VectorXd, Eigen::VectorXd, Eigen::SparseMatrix<double>> ElasticityAssembler::assemble_penalty_terms(
    particles_t& p,
    Eigen::VectorXd& displacement,
    const ElasticityDOFMapping& dof_map,
    const std::vector<std::array<double, 2>>& boundary_normals_per_particle,
    int current_step) {

    // Global penalty contributions in DOF ordering:
    // - f_ext_penalty = Bp^T * bc
    // - f_int_penalty = Bp^T * Bp * u
    // - K_penalty     = Bp^T * Bp
    Eigen::VectorXd f_ext_penalty = Eigen::VectorXd::Zero(dof_map.total_size);
    Eigen::VectorXd f_int_penalty = Eigen::VectorXd::Zero(dof_map.total_size);
    std::vector<Eigen::Triplet<double>> penalty_triplets;
    penalty_triplets.reserve(p.num_particles * 32);
    

    // Get weak BC information from particle properties
    const auto& isweak_bc_x = p.iprops.at("weak_bc_x");
    const auto& isweak_bc_y = p.iprops.at("weak_bc_y");

    const auto& bc_x_val = p.dprops.at("weak_bc_x_val");
    const auto& bc_y_val = p.dprops.at("weak_bc_y_val");

    const auto& bc_x_pp = p.dprops.at("weak_bc_x_penalty_param");
    const auto& bc_y_pp = p.dprops.at("weak_bc_y_penalty_param");

    const bool has_last_input = !boundary_normals_per_particle.empty();
    // Temporary debug override: scale weak BC y target only at global step 1.
    const bool debug_scale_weak_bc_y = (current_step == 70);
    constexpr double debug_weak_bc_y_scale = 1.0;
    
    for (idx_t pid = 0; pid < p.num_particles; ++pid) {
        if (isweak_bc_x[pid] == 0 && isweak_bc_y[pid] == 0) {
            continue; // No weak BC for this particle
        }

        // Get the cell for this particle
        auto icell = p.grid[p.ptcl_to_grd[pid]];

        // Get particle coordinates
        double x_p = p.x[pid];
        double y_p = p.y[pid];

        double bc_x_val_p, bc_y_val_p;
        double bc_y_val_in = bc_y_val[pid];
        if (debug_scale_weak_bc_y) {
            bc_y_val_in *= debug_weak_bc_y_scale;
        }

        if (has_last_input) {
            // get boundary normal for this particle
            double nx_p = boundary_normals_per_particle[pid][0];
            double ny_p = boundary_normals_per_particle[pid][1];

            // compose the two weak bcvals and reorient according to the boundary normal, if provided
            bc_x_val_p = bc_x_val[pid] * nx_p + bc_y_val_in * ny_p;
            bc_y_val_p = -bc_x_val[pid] * ny_p + bc_y_val_in * nx_p;
        } else {
            // otherwise use the provided weak bcvals directly
            bc_x_val_p = bc_x_val[pid];
            bc_y_val_p = bc_y_val_in;
        }

        double penalty_x = bc_x_pp[pid];
        double penalty_y = bc_y_pp[pid];

        // Local non-zero entries for the boundary operator row B (per direction).
        // We keep only active DOFs touched by this particle (max 4 per direction),
        // avoiding a dense (2 x total_size) temporary matrix.
            std::vector<idx_t> dof_ids_x;
            std::vector<double> vals_x;
            std::vector<idx_t> dof_ids_y;
            std::vector<double> vals_y;
            dof_ids_x.reserve(4);
            vals_x.reserve(4);
            dof_ids_y.reserve(4);
            vals_y.reserve(4);

            constexpr double epsilon = 1e-16;
            double sum_x = 0.0;
            double sum_y = 0.0;
            for (int inode = 0; inode < 4; ++inode) {
                idx_t global_node = icell.gt(inode);
                double N_i = icell.shp(x_p, y_p, inode);
                double N_i_star = N_i;
                if (N_i_star <= epsilon) {
                    N_i_star = epsilon;
                }

                // Inactive node: pivot == 0 in both directions (x and y are always
                // activated together), so there is no DOF to contribute to.
                if (dof_map.pivot.x[global_node] == 0) continue;

                if (isweak_bc_x[pid] == 1) {
                    auto dof_id = grid_to_dof_mapping(global_node,0, dof_map);
                    dof_ids_x.push_back(dof_id);
                    vals_x.push_back(N_i_star);
                    sum_x += N_i_star;
                }
                if (isweak_bc_y[pid] == 1) {
                    auto dof_id = grid_to_dof_mapping(global_node,1, dof_map);
                    dof_ids_y.push_back(dof_id);
                    vals_y.push_back(N_i_star);
                    sum_y += N_i_star;
                }
            }

            if (isweak_bc_x[pid] == 1 && sum_x > 0.0) {
                for (double& v : vals_x) {
                    v /= sum_x;
                }
            }

            if (isweak_bc_y[pid] == 1 && sum_y > 0.0) {
                for (double& v : vals_y) {
                    v /= sum_y;
                }
            }

            if (isweak_bc_x[pid] == 1) {
            // dot_u_x = (B_x * u)
            // then:
            // f_int_x += penalty_x * B_x^T * dot_u_x
            // f_ext_x += penalty_x * B_x^T * bc_x
            // K_x += penalty_x * (B_x^T * B_x)
                double dot_u_x = 0.0;
                for (size_t j = 0; j < vals_x.size(); ++j) {
                    dot_u_x += vals_x[j] * displacement[dof_ids_x[j]];
                }

                for (size_t i = 0; i < vals_x.size(); ++i) {
                    f_ext_penalty[dof_ids_x[i]] += penalty_x * vals_x[i] * bc_x_val_p;
                    f_int_penalty[dof_ids_x[i]] += penalty_x * vals_x[i] * dot_u_x;
                    for (size_t j = 0; j < vals_x.size(); ++j) {
                        double val = penalty_x * vals_x[i] * vals_x[j];
                        if (std::abs(val) > 1e-15) {
                            penalty_triplets.emplace_back(dof_ids_x[i], dof_ids_x[j], val);
                        }
                    }
                }
            }

            if (isweak_bc_y[pid] == 1) {
            // Same assembly for y-direction, independent from x block.
                double dot_u_y = 0.0;
                for (size_t j = 0; j < vals_y.size(); ++j) {
                    dot_u_y += vals_y[j] * displacement[dof_ids_y[j]];
                }

                for (size_t i = 0; i < vals_y.size(); ++i) {
                    f_ext_penalty[dof_ids_y[i]] += penalty_y * vals_y[i] * bc_y_val_p;
                    f_int_penalty[dof_ids_y[i]] += penalty_y * vals_y[i] * dot_u_y;
                    for (size_t j = 0; j < vals_y.size(); ++j) {
                        double val = penalty_y * vals_y[i] * vals_y[j];
                        if (std::abs(val) > 1e-15) {
                            penalty_triplets.emplace_back(dof_ids_y[i], dof_ids_y[j], val);
                        }
                    }
                }
            }
        }
    

    Eigen::SparseMatrix<double> K_penalty(dof_map.total_size, dof_map.total_size);
    K_penalty.setFromTriplets(penalty_triplets.begin(), penalty_triplets.end());

    return std::make_tuple(f_ext_penalty, f_int_penalty, K_penalty);
}

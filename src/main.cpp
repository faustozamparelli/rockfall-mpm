#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <iomanip>  // Added for std::setw
#include <chrono>
#include <json.hpp>
#include <particles.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include "mpm_data.h"
#include "ElasticityAssembler.h"
#include "LinearSolver.h"
#include "PhaseFieldAssembler.h"
#include "utils.h"

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

struct UserSettings {
    bool is_phase_field = true;
    bool is_elasticity = true;
    bool is_plane_stress = false;
    bool enable_csv_debug_output = false;
    std::string particle_export_format = "vtp"; // "csv" or "vtp"
    std::vector<std::string> particle_fields_to_export = {"x", "y","ux_p", "uy_p", 
                                "eps_xx_p", "eps_yy_p", "gamma_xy_p", 
                                "sigma_xx_p", "sigma_yy_p", "sigma_xy_p",
                                "ph_field_p", "H_p",
                                "f_ext_penalty_x_p", "f_ext_penalty_y_p"};

    std::string data_dir = "../data/kakouris_1/";
    std::string data_file = data_dir + "DATA.json";

    int n_time_it = 100;
    int n_ext_it = 1;
    int n_int_it = 100;

    double tol_ph = 1e-8;
    double tol_el = 1e-5;
};

int main() {

    using clock = std::chrono::steady_clock;
    using sec = std::chrono::duration<double>;
    const char* BOLD = "\033[1m";
    const char* RESET = "\033[0m";

    /*==================================
                USER SETTINGS
    ====================================*/
    UserSettings settings;

    
    /*=================================================
            STEP 1: DATA LOADING and INITIALIZATION
    ===================================================*/
    // 1a) Load JSON file
    nlohmann::json jfile;
    std::ifstream inbuf(settings.data_file);
    inbuf >> jfile;

    // 1b) Initialize grid from JSON
    quadgrid_t<std::vector<double>> grid(jfile["grid_properties"]);
    // 1c) Pass JSON to particles_t constructor
    particles_t ptcls(jfile, grid);

    // 1d) Load grid variables and node information (boundary conditions)
    std::map<std::string, std::vector<double>> grid_vars=
    jfile["grid_vars"].get<std::map<std::string, std::vector<double>>>();

    std::map<std::string, std::vector<int>> bc_info=
    jfile["node_info"].get<std::map<std::string, std::vector<int>>>();

    // 1e) Export initial conditions to paraview (time = 0)
    export_data(ptcls, grid_vars, settings.data_dir, 0, "time", settings.particle_fields_to_export, settings.particle_export_format);

    //  1f) create instance of assemblers and linear solver
    ElasticityAssembler EL_assembler;
    PhaseFieldAssembler PF_assembler;
    LinearSolver linear_solver;

    Eigen::VectorXd f_ext;
    std::vector<LoadPathPoint> load_path_history;



    /*========================================
                STEP 2: TIME LOOP
    ========================================*/
    for (int time_it = 0; time_it < settings.n_time_it; ++time_it) {
        std::cout << "\n";
        std::cout << BOLD << "===== TIME ITERATION " << (time_it + 1) << "/" << settings.n_time_it << " =====" << RESET << "\n\n";

        // 2a) Create particle <-> grid connectivity
        ptcls.init_particle_mesh ();
        idx_t num_nodes = ptcls.grid.num_global_nodes();

        // 2b) compute B-matrices for all particles
        const auto t_b_start = clock::now();
        auto particle_Bmatrices = EL_assembler.compute_B_matrices(ptcls);
        const auto t_b_end = clock::now();
        const double t_b_ms = sec(t_b_end - t_b_start).count();
        std::cout << "B-matrices assembly [s]: " << std::fixed << std::setprecision(3) << t_b_ms << "\n\n";
        
        // 2c) Compute DOF mapping for elasticity [active_x, active_y, dirichlet_x, dirichlet_y]
        auto EL_dof_map = EL_assembler.compute_elasticity_dof_mapping(ptcls, bc_info);
        idx_t EL_system_size = EL_dof_map.total_size;

        // 2d) Compute DOF mapping for phase field [active]
        auto PF_dof_map = PF_assembler.compute_phasefield_dof_mapping(ptcls);

        // 2e) Before cleaning the grid vars, compute internal and external forces at beginning of time step
        Eigen::VectorXd f_ext_ref(EL_system_size); 
        if (time_it==0) {
            f_ext_ref=Eigen::VectorXd::Zero(EL_system_size);
         } else {
            f_ext_ref=EL_assembler.map_gridvar_to_dof_vec(grid_vars, "f_ext_x_g", 0, EL_dof_map) + 
                    EL_assembler.map_gridvar_to_dof_vec(grid_vars, "f_ext_y_g", 1, EL_dof_map);
         }
        auto f_int_ref = EL_assembler.compute_internal_forces(ptcls, particle_Bmatrices, grid_vars, EL_dof_map);

        // 2f) clean grid variables
        for (auto& [name, values] : grid_vars) {
            std::fill(values.begin(), values.end(), 0.0);
        }

         //external forces for current time step
        f_ext = EL_assembler.assemble_global_force_vector(ptcls, grid_vars, EL_dof_map);
        // increment of external forces (residual) -  non zero only in the degrees of freedom
        Eigen::VectorXd res_u = f_ext-f_ext_ref;
        res_u.segment(EL_dof_map.ndofs.x + EL_dof_map.ndofs.y, EL_dof_map.ndir.x + EL_dof_map.ndir.y).setZero();
         /*=========================================================
                STEP 3: EXTERNAL LOOP: fixed point for phase field
          ==========================================================*/

        int max_ext_it = settings.is_phase_field ? settings.n_ext_it : 1;
        Eigen::SparseMatrix<double> K_ph;
        Eigen::VectorXd c;
        Eigen::VectorXd f_ph;
        Eigen::VectorXd f_penalty_for_load = Eigen::VectorXd::Zero(EL_system_size);

        if (settings.is_phase_field) {
            // 3a) Assemble phase field right-hand side vector and map to Eigen vector
            ptcls.p2g(grid_vars, {"V_p"}, {"f_ph_g"});
            f_ph = PF_assembler.map_gridvar_to_dof_vec(grid_vars, "f_ph_g", PF_dof_map);

            // 3b) Assemble phase field stiffness matrix
            K_ph = PF_assembler.assemble_matrix(ptcls, grid_vars, PF_dof_map);

        }

    
        for (int ext_it = 0; ext_it < max_ext_it; ++ext_it) {
            std::cout << BOLD << "--- EXTERNAL ITERATION " << (ext_it + 1) << "/" << max_ext_it << " ---" << RESET << "\n\n";
            
            if (settings.is_phase_field) {                
                // 3c) Solve linear system K_ph * c = f_ph
                c = linear_solver.solve(K_ph, f_ph,"Phase Field Problem");

                /*std::string prefix = dataDir + "phase_field_time" + std::to_string(time_it) + "_ext" + std::to_string(ext_it);
                exportEigenToCSV(K_ph, prefix + "_K.csv");
                exportEigenToCSV(f_ph, prefix + "_f.csv");
                exportEigenToCSV(c, prefix + "_c.csv");*/

                PF_assembler.map_dof_vec_to_gridvar(c, grid_vars, "ph_field_g", PF_dof_map);
                
                // 3d) Map phase field from grid to particles
                ptcls.dprops.at("ph_field_p").assign(ptcls.num_particles, 0.0);
                ptcls.g2p(grid_vars, {"ph_field_g"}, {"ph_field_p"});

            } else {  
                // Set phase field to 1.0 for all particles (no damage)
                ptcls.dprops["ph_field_p"] = std::vector<double>(ptcls.num_particles, 1.0);
            }
            
            
             /*=========================================================
                STEP 4: INTERNAL LOOP: fixed point for elasticity
              ==========================================================*/
            if (settings.is_elasticity) {
                
                // 4a) Initialize displacement vector
                Eigen::VectorXd  u(EL_system_size);
                u.setZero();

                // assemble penalty terms for weak Dirichlet boundary conditions and add to residual
                auto [f_ext_penalty, f_int_penalty, K_penalty] = EL_assembler.assemble_penalty_terms(ptcls, u, EL_dof_map);
                res_u += (f_ext_penalty - f_int_penalty);
                f_penalty_for_load = (f_ext_penalty - f_int_penalty);

                // Map external penalty force to grid and then to particles for visualization
                EL_assembler.map_dof_vec_to_gridvar(f_ext_penalty, grid_vars, "f_ext_penalty_x_g", 0, EL_dof_map);
                EL_assembler.map_dof_vec_to_gridvar(f_ext_penalty, grid_vars, "f_ext_penalty_y_g", 1, EL_dof_map);
                ptcls.dprops["f_ext_penalty_x_p"].assign(ptcls.num_particles, 0.0);
                ptcls.dprops["f_ext_penalty_y_p"].assign(ptcls.num_particles, 0.0);
                ptcls.g2p(grid_vars,
                          {"f_ext_penalty_x_g", "f_ext_penalty_y_g"},
                          {"f_ext_penalty_x_p", "f_ext_penalty_y_p"});


                for (int int_it = 0; int_it < settings.n_int_it; ++int_it) {
                    std::cout << BOLD << "  > INTERNAL ITERATION " << (int_it + 1) << "/" << settings.n_int_it << RESET << "\n";
                    const auto t_int_start = clock::now();

                   
                     // 4b) compute constitutive matrices for all particles
                    const auto t_d_start = clock::now();
                    auto D_matrices = EL_assembler.compute_constitutive_matrices(ptcls, settings.is_plane_stress);
                    const auto t_d_end = clock::now();
                    const double t_d_ms = sec(t_d_end - t_d_start).count();
                    std::cout << "    D-matrices assembly [s]: " << std::fixed << std::setprecision(3) << t_d_ms << "\n";
                    
                    // 4c) Assemble stiffness matrix
                    const auto t_k_start = clock::now();
                    auto K_global = EL_assembler.assemble_global_stiffness_matrix(ptcls, particle_Bmatrices, D_matrices, EL_dof_map);
                    const auto t_k_end = clock::now();
                    const double t_k_ms = sec(t_k_end - t_k_start).count();
                    std::cout << "    K assembly [s]: " << std::fixed << std::setprecision(3) << t_k_ms << "\n";
                    std::string prefix = settings.data_dir + "elasticity_time" + std::to_string(time_it) + "_ext" + std::to_string(ext_it)+ "_int" + std::to_string(int_it);
                    if (settings.enable_csv_debug_output) {
                        exportEigenToCSV(K_global, prefix + "_K.csv");
                        exportEigenToCSV(K_penalty, prefix + "_Kpenalty.csv");
                    }
                    K_global += K_penalty;
                    
                    // 4d) Solve linear system K * du = res_u
                    const auto t_solve_start = clock::now();
                    Eigen::VectorXd du = linear_solver.solve(K_global, res_u,"Elasticity Problem");
                    const auto t_solve_end = clock::now();

                   
                    if (settings.enable_csv_debug_output) {
                        exportEigenToCSV(res_u, prefix + "_f.csv");
                    }
                    

                
                    // 4e) Update displacements and store in grid_vars
                    u = EL_assembler.increment_displacement(du, u, grid_vars, EL_dof_map);
                    if (settings.enable_csv_debug_output) {
                        exportEigenToCSV(u, prefix + "_u.csv");
                    }
                       


                    // 4f) Compute strains from displacement and update particle properties
                    EL_assembler.compute_strain(grid_vars, ptcls, particle_Bmatrices);
                    
                    // 4g) Compute stresses from updated strains and update particle properties
                    EL_assembler.compute_stress(ptcls, D_matrices);
                    
                    // 4h) Compute internal force increment from particle stresses
                    auto f_int = EL_assembler.compute_internal_forces(ptcls, particle_Bmatrices, grid_vars, EL_dof_map);

                    // 4i) Compute residual on degrees of freedom and map to Eigen vector
                    res_u = (f_ext - f_ext_ref) - (f_int - f_int_ref);
                    // Set Dirichlet nodes residual to zero
                    res_u.segment(EL_dof_map.ndofs.x + EL_dof_map.ndofs.y, EL_dof_map.ndir.x + EL_dof_map.ndir.y).setZero();

                     // assemble penalty terms for weak Dirichlet boundary conditions and add to residual
                    auto [f_ext_penalty, f_int_penalty, K_penalty] = EL_assembler.assemble_penalty_terms(ptcls, u, EL_dof_map);
                    res_u += (f_ext_penalty - f_int_penalty);
                    f_penalty_for_load = (f_ext_penalty - f_int_penalty);  // store net penalty force for load path diagram

                    // Debug output: write forces to file
                    /*std::ofstream force_file(dataDir + "forces_debug_time" + std::to_string(time_it) + "_iter" + std::to_string(int_it) + ".txt");
                    force_file << std::setw(20) << "f_ext" 
                               << std::setw(20) << "f_ext_ref" 
                               << std::setw(20) << "f_int" 
                               << std::setw(20) << "f_int_ref" << std::endl;
                    for (idx_t i = 0; i < f_ext.size(); ++i) {
                        force_file << std::setw(20) << f_ext(i) 
                                   << std::setw(20) << f_ext_ref(i) 
                                   << std::setw(20) << f_int(i) 
                                   << std::setw(20) << f_int_ref(i) << std::endl;
                    }
                    force_file.close();*/

                
                    // 4j) Check convergence
                    double res_el_norm = res_u.norm();  // L2 norm
                    const auto t_int_end = clock::now();
                    const double t_solve_ms = sec(t_solve_end - t_solve_start).count();
                    const double t_int_ms = sec(t_int_end - t_int_start).count();

                    std::cout << "    Residual norm: "
                              << std::scientific << std::setprecision(6)
                              << res_el_norm
                              << std::defaultfloat << "\n";
                    std::cout << "    Timing [s] -> solve: " << std::fixed << std::setprecision(3) << t_solve_ms
                              << " | internal total: " << t_int_ms << "\n\n";

                    if (res_el_norm < settings.tol_el) {
                        std::cout << " Elasticity solver converged after " << int_it + 1 << " iterations!" << std::endl;
                        break;
                    }

                } 
            } 
            EL_assembler.compute_History_Field(ptcls, settings.is_plane_stress);

            Eigen::VectorXd res_ph;
            if (settings.is_phase_field) {
                // compute the phase-field residual
                 K_ph = PF_assembler.assemble_matrix(ptcls, grid_vars, PF_dof_map);
                 res_ph = K_ph * c - f_ph;
            } else { 
                res_ph = Eigen::VectorXd::Zero(PF_dof_map.total_size);
            }

            double res_ph_norm = res_ph.norm();
            std::cout << " Phase field residual norm: "
                      << std::scientific << std::setprecision(6)
                      << res_ph_norm
                      << std::defaultfloat << std::endl;
            if (res_ph_norm < settings.tol_ph) {
                std::cout << " Phase field solver converged after " << ext_it + 1 << " iterations!" << std::endl;
                break;
            }            
        }
        
        // Grid to particles: displacement at particles
        ptcls.dprops.at("ux_p").assign(ptcls.num_particles, 0.0);
        ptcls.dprops.at("uy_p").assign(ptcls.num_particles, 0.0);
        ptcls.g2p(grid_vars, {"ux", "uy"}, {"ux_p", "uy_p"});

        // Build load path point: applied vertical load vs vertical displacement
        const auto load_point = build_load_path_point(ptcls,
                                                      f_penalty_for_load,
                                                      EL_dof_map.ndofs.x,
                                                      EL_dof_map.ndofs.y,
                                                      time_it + 1);
        load_path_diagram(load_path_history,
                          load_point.step,
                          load_point.vertical_displacement,
                          load_point.applied_load);
        export_load_path_diagram(load_path_history, settings.data_dir + "load_path_diagram.csv");

        // Update particle positions using stepper
        stepper step(ptcls.x, ptcls.y, ptcls.dprops["ux_p"], ptcls.dprops["uy_p"]);
        for (size_t p = 0; p < ptcls.num_particles; ++p) {
            step(p);
        }
      
        // Export simulation results for visualization
        export_data(ptcls, grid_vars, settings.data_dir, time_it + 1, "time", settings.particle_fields_to_export, settings.particle_export_format);
        
    } // End time loop

    export_load_path_diagram(load_path_history, settings.data_dir + "load_path_diagram.csv");
    
    return 0;
}

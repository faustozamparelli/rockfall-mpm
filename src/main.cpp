#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <cctype>
#include <iomanip>  // Added for std::setw
#include <chrono>
#include <filesystem>
#include <stdexcept>
#include <json.hpp>
#include <particles.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include "mpm_data.h"
#include "ElasticityAssembler.h"
#include "LinearSolver.h"
#include "PhaseFieldAssembler.h"
#include "BoundaryTracker.h"
#include "utils.h"

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

struct UserSettings {
    bool is_phase_field = false;
    bool is_elasticity = true;
    bool is_plane_stress = false;
    bool enable_csv_debug_output = false;
    bool prefer_llt_solver = true;
    std::string particle_export_format = "vtp"; // "csv" or "vtp"
    std::vector<std::string> particle_fields_to_export = {"x", "y","ux_p", "uy_p", 
                                "eps_xx_p", "eps_yy_p", "gamma_xy_p", 
                                "sigma_xx_p", "sigma_yy_p", "sigma_xy_p",
                                "ph_field_p", "H_p",
                                "f_ext_penalty_x_p", "f_ext_penalty_y_p",
                                "f_int_penalty_x_p", "f_int_penalty_y_p"};

    std::string data_dir = "../data/Test00_square_gravity_and_compression/";
    std::string data_file = data_dir + "DATA.json";

    int n_time_it = 10000;
    int n_ext_it = 1;
    int n_int_it = 100;
    int export_every_steps = 1;
    double boundary_alpha = 10;

    double tol_ph = 1e-8;
    double tol_el = 1e-5;

    int start_step = 0;
};

static void write_restart_checkpoint(const std::string& filename,
                                     const particles_t& ptcls,
                                     const std::map<std::string, std::vector<double>>& grid_vars,
                                     const std::map<std::string, std::vector<int>>& bc_info,
                                     const nlohmann::json& grid_properties,
                                     int step)
{
    nlohmann::json out;
    out["num_particles"] = ptcls.num_particles;
    out["x"] = ptcls.x;
    out["y"] = ptcls.y;
    out["dprops"] = ptcls.dprops;
    out["iprops"] = ptcls.iprops;
    out["grid_vars"] = grid_vars;
    out["node_info"] = bc_info;
    out["grid_properties"] = grid_properties;
    out["saved_step"] = step;

    std::ofstream outbuf(filename);
    if (!outbuf.is_open()) {
        throw std::runtime_error("Could not open restart checkpoint file for writing: " + filename);
    }
    outbuf << out.dump();
}

int main(int argc, char** argv) {

    using clock = std::chrono::steady_clock;
    using sec = std::chrono::duration<double>;

    const char* BOLD = "\033[1m";
    const char* RESET = "\033[0m";

    /*==================================
                USER SETTINGS
    ====================================*/
    UserSettings settings;
    BoundaryTracker boundary_tracker;

    auto is_nonnegative_integer = [](const std::string& value) {
        return !value.empty() && std::all_of(value.begin(), value.end(),
                                              [](unsigned char c) { return std::isdigit(c) != 0; });
    };

    int arg_index = 1;
    if (argc > 1) {
        const std::string first_arg = argv[1];
        if (!is_nonnegative_integer(first_arg)) {
            settings.data_file = first_arg;
            arg_index = 2;
        }
    }

    if (argc > arg_index) {
        settings.n_time_it = std::stoi(argv[arg_index]);
    }
    if (argc > arg_index + 1) {
        settings.start_step = std::stoi(argv[arg_index + 1]);
    }
    if (argc > arg_index + 2) {
        settings.export_every_steps = std::max(1, std::stoi(argv[arg_index + 2]));
    }

    auto last_slash = settings.data_file.find_last_of("/");
    if (last_slash != std::string::npos) {
        settings.data_dir = settings.data_file.substr(0, last_slash + 1);
    }

    std::cout << "Input file: " << settings.data_file << "\n"
              << "Steps this run: " << settings.n_time_it << "\n"
              << "Start step index: " << settings.start_step << "\n"
              << "Export visualization every: " << settings.export_every_steps << " step(s)\n";

    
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

    // 1e) Track boundary edges using alpha-shape and compute normals
    const auto boundary_edges = boundary_tracker.track_outer_boundary_edges(ptcls, settings.boundary_alpha);
    const auto boundary_normals_per_particle = boundary_tracker.get_normals_per_particle(ptcls, boundary_edges);

    // 1f) Export initial conditions to paraview (time = start_step)
    export_data(ptcls, grid_vars, settings.data_dir, settings.start_step, "time", settings.particle_fields_to_export, settings.particle_export_format);
    export_boundary_vtp(ptcls, boundary_edges, boundary_normals_per_particle, settings.data_dir, settings.start_step, "time");

    //  1g) create instance of assemblers and linear solver
    ElasticityAssembler EL_assembler;
    PhaseFieldAssembler PF_assembler;
    LinearSolver linear_solver;
    linear_solver.set_strategy(settings.prefer_llt_solver
                                   ? LinearSolver::Strategy::LLT_FIRST
                                   : LinearSolver::Strategy::LDLT_FIRST);

    Eigen::VectorXd f_ext;
    std::vector<LoadPathPoint> load_path_history =
        import_load_path_diagram(settings.data_dir + "load_path_diagram.csv");



    /*========================================
                STEP 2: TIME LOOP
    ========================================*/
    for (int time_it = 0; time_it < settings.n_time_it; ++time_it) {
        const int current_step = settings.start_step + time_it + 1;
        std::cout << "\n";
        std::cout << BOLD << "===== TIME ITERATION " << (time_it + 1) << "/" << settings.n_time_it
                  << " (global step " << current_step << ") =====" << RESET << "\n\n";

        // 2a) Create particle <-> grid connectivity
        ptcls.init_particle_mesh ();
        idx_t num_nodes = ptcls.grid.num_global_nodes();

        // 2b) compute B-matrices for all particles
        auto particle_Bmatrices = EL_assembler.compute_B_matrices(ptcls);
        
        // 2c) Compute DOF mapping for elasticity [active_x, active_y, dirichlet_x, dirichlet_y]
        auto EL_dof_map = EL_assembler.compute_elasticity_dof_mapping(ptcls, bc_info);
        idx_t EL_system_size = EL_dof_map.total_size;

        // 2d) Compute DOF mapping for phase field [active]
        auto PF_dof_map = PF_assembler.compute_phasefield_dof_mapping(ptcls);

        // 2e) Before cleaning the grid vars, compute external forces at beginning of time step
        Eigen::VectorXd f_ext_ref(EL_system_size); 
        if (current_step == 1) {
            f_ext_ref=Eigen::VectorXd::Zero(EL_system_size);
         } else {
            f_ext_ref=EL_assembler.map_gridvar_to_dof_vec(grid_vars, "f_ext_x_g", 0, EL_dof_map) + 
                    EL_assembler.map_gridvar_to_dof_vec(grid_vars, "f_ext_y_g", 1, EL_dof_map);
         }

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
            std::cout << BOLD << "  --- EXTERNAL ITERATION " << (ext_it + 1) << "/" << max_ext_it << " ---" << RESET << "\n\n";
            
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
                Eigen::VectorXd  Du(EL_system_size);
                Du.setZero();
                ParticleStrainState strain_state(ptcls.num_particles);
                ParticleStressState stress_state(ptcls.num_particles);

                static bool printed_penalty_call_debug = false;
                if (!printed_penalty_call_debug) {
                    if (!boundary_normals_per_particle.empty()) {
                        std::cout << "[PenaltyCall@main] normals_ptr=" << boundary_normals_per_particle.data()
                                  << ", size=" << boundary_normals_per_particle.size()
                                  << ", n0=(" << boundary_normals_per_particle[0][0]
                                  << ", " << boundary_normals_per_particle[0][1] << ")\n";
                    } else {
                        std::cout << "[PenaltyCall@main] normals vector is empty\n";
                    }
                    printed_penalty_call_debug = true;
                }

                // assemble penalty terms for weak Dirichlet boundary conditions and add to residual
                auto [f_ext_penalty, f_int_penalty, K_penalty] = EL_assembler.assemble_penalty_terms(ptcls, Du, EL_dof_map, boundary_normals_per_particle);
                res_u += (f_ext_penalty - f_int_penalty);
                f_penalty_for_load = (f_ext_penalty - f_int_penalty);

                for (int int_it = 0; int_it < settings.n_int_it; ++int_it) {
                    std::cout << BOLD << "    > INTERNAL ITERATION " << (int_it + 1) << "/" << settings.n_int_it << RESET << "\n";
                    const auto t_inner_start = clock::now();
                   
                     // 4b) compute constitutive matrices for all particles
                    const ParticleStrainState* constitutive_strain = (int_it == 0) ? nullptr : &strain_state;
                    auto D_matrices = EL_assembler.compute_constitutive_matrices(ptcls, constitutive_strain, settings.is_plane_stress);
                    
                    // 4c) Assemble stiffness matrix
                    auto K_global = EL_assembler.assemble_global_stiffness_matrix(ptcls, particle_Bmatrices, D_matrices, EL_dof_map);
                    
                    K_global += K_penalty;
                    
                    // 4d) Solve linear system K * du = res_u
                    Eigen::VectorXd du = linear_solver.solve(K_global, res_u,"Elasticity Problem");

                    // 4e) Update displacement increment (Du=Du+du) and store in grid_vars
                    EL_assembler.increment_displacement(du, Du, grid_vars, EL_dof_map);
                    
                    // 4f) Compute strain state from displacement increment
                    strain_state= EL_assembler.compute_strain(grid_vars, ptcls, particle_Bmatrices);
                    
                    // 4g) Compute stress state from strain state
                    stress_state = EL_assembler.compute_stress(ptcls, strain_state, D_matrices);
                    
                    // 4h) Compute internal force increment from particle stresses
                    auto f_int = EL_assembler.compute_internal_forces(ptcls, stress_state, particle_Bmatrices, grid_vars, EL_dof_map);

                    // 4i) Compute residual on degrees of freedom and map to Eigen vector
                    res_u = (f_ext - f_ext_ref) - f_int;
                    // Set Dirichlet nodes residual to zero
                    res_u.segment(EL_dof_map.ndofs.x + EL_dof_map.ndofs.y, EL_dof_map.ndir.x + EL_dof_map.ndir.y).setZero();

                     // assemble penalty terms for weak Dirichlet boundary conditions and add to residual
                    auto [f_ext_penalty, f_int_penalty, K_penalty] = EL_assembler.assemble_penalty_terms(ptcls, Du, EL_dof_map, boundary_normals_per_particle);
                    res_u += (f_ext_penalty - f_int_penalty);
                    f_penalty_for_load = (f_ext_penalty - f_int_penalty);  // store net penalty force for load path diagram

                
                    // 4j) Check convergence
                    double res_el_norm = res_u.norm();  // L2 norm

                    std::cout << "    Residual norm: "
                              << std::scientific << std::setprecision(6)
                              << res_el_norm
                              << std::defaultfloat << "\n\n";

                    const auto t_inner_end = clock::now();
                    const double t_inner_s = sec(t_inner_end - t_inner_start).count();
                    std::cout << "    Inner iteration total [s]: " << std::fixed << std::setprecision(3)
                              << t_inner_s << "\n\n";

                    if (res_el_norm < settings.tol_el) {
                        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                            ptcls.dprops["eps_xx_p"][ip] = strain_state.exx[ip];
                            ptcls.dprops["eps_yy_p"][ip] = strain_state.eyy[ip];
                            ptcls.dprops["gamma_xy_p"][ip] = strain_state.gxy[ip];

                            ptcls.dprops["sigma_xx_p"][ip] = stress_state.sxx[ip];
                            ptcls.dprops["sigma_yy_p"][ip] = stress_state.syy[ip];
                            ptcls.dprops["sigma_xy_p"][ip] = stress_state.sxy[ip];
                        }

                        EL_assembler.map_dof_vec_to_gridvar(f_ext_penalty, grid_vars, "f_ext_penalty_x_g", 0, EL_dof_map);
                        EL_assembler.map_dof_vec_to_gridvar(f_ext_penalty, grid_vars, "f_ext_penalty_y_g", 1, EL_dof_map);
                        EL_assembler.map_dof_vec_to_gridvar(f_int_penalty, grid_vars, "f_int_penalty_x_g", 0, EL_dof_map);
                        EL_assembler.map_dof_vec_to_gridvar(f_int_penalty, grid_vars, "f_int_penalty_y_g", 1, EL_dof_map);

                        ptcls.g2p(grid_vars,
                                  {"f_ext_penalty_x_g", "f_ext_penalty_y_g", "f_int_penalty_x_g", "f_int_penalty_y_g"},
                                  {"f_ext_penalty_x_p", "f_ext_penalty_y_p", "f_int_penalty_x_p", "f_int_penalty_y_p"});

                        std::cout << "    Elasticity solver converged after " << int_it + 1 << " iterations!" << std::endl;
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
            std::cout << "  Phase field residual norm: "
                      << std::scientific << std::setprecision(6)
                      << res_ph_norm
                      << std::defaultfloat << std::endl;
            if (res_ph_norm < settings.tol_ph) {
                std::cout << "  Phase field solver converged after " << ext_it + 1 << " iterations!" << std::endl;
                break;
            }            
        }
        
        // Grid to particles: displacement at particles
        ptcls.g2p(grid_vars, {"Dux", "Duy"}, {"ux_p", "uy_p"});

        // Build load path point: applied vertical load vs vertical displacement
        const auto load_point = build_load_path_point(ptcls,
                                                      f_penalty_for_load,
                                                      EL_dof_map.ndofs.x,
                                                      EL_dof_map.ndofs.y,
                                                      current_step);
        load_path_diagram(load_path_history,
                          load_point.step,
                          load_point.vertical_displacement,
                          load_point.applied_load);
        const auto t_io_loadpath_start = clock::now();
        export_load_path_diagram(load_path_history, settings.data_dir + "load_path_diagram.csv");
        const auto t_io_loadpath_end = clock::now();
        const double t_io_loadpath_s = sec(t_io_loadpath_end - t_io_loadpath_start).count();

        // Update particle positions using stepper
        stepper step(ptcls.x, ptcls.y, ptcls.dprops["ux_p"], ptcls.dprops["uy_p"]);
        for (size_t p = 0; p < ptcls.num_particles; ++p) {
            step(p);
        }

        // Track boundary edges using alpha-shape and compute normals
        const auto boundary_edges = boundary_tracker.track_outer_boundary_edges(ptcls, settings.boundary_alpha);
        const auto boundary_normals_per_particle = boundary_tracker.get_normals_per_particle(ptcls, boundary_edges);
        std::cout << "  Boundary edges (alpha-shape): " << boundary_edges.size() << std::endl;
      
        // Export simulation results for visualization at selected cadence
        double t_io_export_s = 0.0;
        if ((current_step - settings.start_step) % settings.export_every_steps == 0) {
            const auto t_io_export_start = clock::now();
            export_boundary_vtp(ptcls, boundary_edges, boundary_normals_per_particle, settings.data_dir, current_step, "time");
            export_data(ptcls, grid_vars, settings.data_dir, current_step, "time", settings.particle_fields_to_export, settings.particle_export_format);
            const auto t_io_export_end = clock::now();
            t_io_export_s = sec(t_io_export_end - t_io_export_start).count();
        }

        const auto t_io_restart_step_start = clock::now();
        const std::string current_restart_step_file = settings.data_dir + "DATA_restart_step_" + std::to_string(current_step) + ".json";
        write_restart_checkpoint(current_restart_step_file,
                                 ptcls,
                                 grid_vars,
                                 bc_info,
                                 jfile["grid_properties"],
                                 current_step);

        // Keep only current per-step restart file to limit disk usage
        const int previous_step = current_step - 1;
        if (previous_step >= settings.start_step + 1) {
            const std::string previous_restart_step_file =
                settings.data_dir + "DATA_restart_step_" + std::to_string(previous_step) + ".json";
            std::error_code remove_ec;
            std::filesystem::remove(previous_restart_step_file, remove_ec);
            if (remove_ec) {
                std::cerr << "  Warning: could not remove old restart file "
                          << previous_restart_step_file
                          << " (" << remove_ec.message() << ")"
                          << std::endl;
            }
        }
        const auto t_io_restart_step_end = clock::now();
        const double t_io_restart_step_s = sec(t_io_restart_step_end - t_io_restart_step_start).count();

        const double t_io_total_s = t_io_loadpath_s + t_io_export_s + t_io_restart_step_s;
        std::cout << "  Output I/O timing [s]"
                  << " | load_path=" << std::fixed << std::setprecision(3) << t_io_loadpath_s
                  << " | export_data=" << t_io_export_s
                  << " | restart_step=" << t_io_restart_step_s
                  << " | total=" << t_io_total_s
                  << std::endl;
        
    } // End time loop

    export_load_path_diagram(load_path_history, settings.data_dir + "load_path_diagram.csv");
    
    return 0;
}

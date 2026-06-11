#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <unordered_set>
#include <algorithm>
#include <cctype>
#include <iomanip>  // Added for std::setw
#include <cmath>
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
    bool is_phase_field = true;
    bool is_elasticity = true;
    bool is_plane_stress = false;
    bool enable_boundary_tracking = false;
    std::string particle_export_format = "vtp"; // "csv", "vtp"
    std::vector<std::string> particle_fields_to_export = {"x", "y", "ux_p", "uy_p", "sigma_xx_p", "sigma_yy_p", "sigma_xy_p", "ph_field_p", "H_p"};
    std::vector<std::string> grid_fields_to_export = {"V_I_g", "f_inc_y_g", "f_tot_y_g"};

    std::string data_dir = "../data/kakouris_1/";
    std::string data_file = data_dir + "DATA.json";

    int n_time_it = 7000;
    int n_ext_it = 1;
    int n_int_it = 100;
    int export_every_steps = 100;
    int export_window_every = 10;       // cadence inside [tstart, tstop]; 1 = every step
    int restart_every_steps = 100;
    int export_every_step_tstart = 5800;
    int export_every_step_tstop = 7000;
    int restart_every_step_tstart = -1;
    int restart_every_step_tstop  = -1;
    double boundary_alpha = 3.0;
    double node_activation_alpha = 0;
    double elasticity_diag_reg   = 1e-12; // regularization added to every K_el diagonal entry
    double phasefield_diag_reg   = 0.0;  // regularization added to every K_ph diagonal entry

    double tol_ph = 1.0e-6;
    double tol_el = 1.0e-5;

    int start_step = 5990;
    bool update_particle_volume = true;
};

struct TimingBreakdown {
    std::map<std::string, double> seconds_by_label;

    void add(const std::string& label, double value_seconds) {
        seconds_by_label[label] += value_seconds;
    }

    void merge(const TimingBreakdown& other) {
        for (const auto& [label, value] : other.seconds_by_label) {
            seconds_by_label[label] += value;
        }
    }

    void print_sorted(const std::string& title, double normalize = 1.0) const {
        std::vector<std::pair<std::string, double>> rows;
        rows.reserve(seconds_by_label.size());
        for (const auto& [label, value] : seconds_by_label) {
            rows.emplace_back(label, value / normalize);
        }

        std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) {
            return a.second > b.second;
        });

        std::cout << title << "\n";
        for (const auto& [label, value] : rows) {
            std::cout << "    - " << std::left << std::setw(30) << label
                      << " : " << std::right << std::fixed << std::setprecision(6)
                      << value << " s\n";
        }
    }
};

static void write_restart_checkpoint(const std::string& filename,
                                     const particles_t& ptcls,
                                     const std::map<std::string, std::vector<double>>& grid_vars,
                                     const std::map<std::string, std::vector<int>>& bc_info,
                                     const std::map<std::string, std::vector<double>>& bc_info_val,
                                     const nlohmann::json& grid_properties,
                                     int step,
                                     double F_load_top_accumulated,
                                     double F_load_from_int_accumulated)
{
    nlohmann::json out;
    out["num_particles"] = ptcls.num_particles;
    out["x"] = ptcls.x;
    out["y"] = ptcls.y;
    out["dprops"] = ptcls.dprops;
    out["iprops"] = ptcls.iprops;
    out["grid_vars"] = grid_vars;
    out["node_info"] = bc_info;
    if (!bc_info_val.empty()) out["node_info_val"] = bc_info_val;
    out["grid_properties"] = grid_properties;
    out["saved_step"] = step;
    out["F_load_top_accumulated"] = F_load_top_accumulated;
    out["F_load_from_int_accumulated"] = F_load_from_int_accumulated;

    std::ofstream outbuf(filename);
    if (!outbuf.is_open()) {
        throw std::runtime_error("Could not open restart checkpoint file for writing: " + filename);
    }
    outbuf << std::setprecision(17) << out.dump();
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
    bool data_file_provided_via_cli = false;
    if (argc > 1) {
        const std::string first_arg = argv[1];
        if (!is_nonnegative_integer(first_arg)) {
            settings.data_file = first_arg;
            data_file_provided_via_cli = true;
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

    if (!data_file_provided_via_cli && settings.start_step > 0) {
        const std::string exact_restart_file =
            settings.data_dir + "DATA_restart_step_" + std::to_string(settings.start_step) + ".json";

        if (std::filesystem::exists(exact_restart_file)) {
            settings.data_file = exact_restart_file;
        } else {
            const std::string restart_prefix = "DATA_restart_step_";
            const std::string restart_suffix = ".json";
            int best_step = -1;
            std::string best_file;

            std::error_code iter_ec;
            for (const auto& entry : std::filesystem::directory_iterator(settings.data_dir, iter_ec)) {
                if (iter_ec) {
                    break;
                }

                std::error_code type_ec;
                if (!entry.is_regular_file(type_ec) || type_ec) {
                    continue;
                }

                const std::string filename = entry.path().filename().string();
                if (filename.rfind(restart_prefix, 0) != 0) {
                    continue;
                }
                if (filename.size() <= restart_prefix.size() + restart_suffix.size()) {
                    continue;
                }
                if (filename.substr(filename.size() - restart_suffix.size()) != restart_suffix) {
                    continue;
                }

                const std::string step_str = filename.substr(
                    restart_prefix.size(),
                    filename.size() - restart_prefix.size() - restart_suffix.size());

                if (!is_nonnegative_integer(step_str)) {
                    continue;
                }

                const int step = std::stoi(step_str);
                if (step <= settings.start_step && step > best_step) {
                    best_step = step;
                    best_file = entry.path().string();
                }
            }

            if (best_step >= 0) {
                settings.data_file = best_file;
                if (best_step != settings.start_step) {
                    std::cout << "Warning: requested restart step " << settings.start_step
                              << " not found. Falling back to latest available checkpoint at step "
                              << best_step << ".\n";
                    settings.start_step = best_step;
                }
            } else {
                std::cout << "Warning: no restart checkpoint found for start_step=" << settings.start_step
                          << ". Loading base input file instead: " << settings.data_file << "\n";
            }
        }
    }

    settings.restart_every_steps  = std::max(1, settings.restart_every_steps);
    settings.export_every_steps   = std::max(1, settings.export_every_steps);
    settings.export_window_every  = std::max(1, settings.export_window_every);

    std::cout << "Input file: " << settings.data_file << "\n"
              << "Steps this run: " << settings.n_time_it << "\n"
              << "Start step index: " << settings.start_step << "\n"
              << "Export visualization every: " << settings.export_every_steps << " step(s)\n"
              << "Export dense window: [" << settings.export_every_step_tstart
              << ", " << settings.export_every_step_tstop
              << "] every " << settings.export_window_every << " step(s)\n"
              << "Save restart every: " << settings.restart_every_steps << " step(s)\n"
              << "Save restart every-step window: [" << settings.restart_every_step_tstart
              << ", " << settings.restart_every_step_tstop << "]\n"
              << "Node activation alpha (V_I threshold): " << settings.node_activation_alpha << "\n"
              << "Elasticity diagonal regularization   : " << settings.elasticity_diag_reg << "\n"
              << "Phase-field diagonal regularization  : " << settings.phasefield_diag_reg << "\n";

    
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

    // Optional double-valued node_info (prescribed Dirichlet values)
    std::map<std::string, std::vector<double>> bc_info_val;
    if (jfile.contains("node_info_val")) {
        bc_info_val = jfile["node_info_val"].get<std::map<std::string, std::vector<double>>>();
    }

    // 1e) Track boundary edges using alpha-shape and compute normals (optional)
    std::vector<BoundaryEdge> boundary_edges;
    std::vector<std::array<double, 2>> boundary_normals_per_particle;
    if (settings.enable_boundary_tracking) {
        boundary_edges = boundary_tracker.track_outer_boundary_edges(ptcls, settings.boundary_alpha);
        boundary_normals_per_particle = boundary_tracker.get_normals_per_particle(ptcls, boundary_edges);
    }

    // 1f) Export initial conditions to paraview (time = start_step)
    {
        const idx_t nn = static_cast<idx_t>((ptcls.grid.num_rows()+1) * (ptcls.grid.num_cols()+1));
        grid_vars["f_inc_y_g"].assign(nn, 0.0);
        grid_vars["f_tot_y_g"].assign(nn, 0.0);
    }
    export_data(ptcls, grid_vars, settings.data_dir, settings.start_step, "time", settings.particle_fields_to_export, settings.particle_export_format, settings.grid_fields_to_export, true);
    if (settings.is_phase_field) {
        const auto& ph = ptcls.dprops.at("ph_field_p");
        std::vector<double> damage(ptcls.num_particles);
        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip)
            damage[ip] = 1.0 - ph[ip];
        export_threshold_vtp(ptcls, damage, "damage", 1e-1, settings.data_dir, settings.start_step, "time");
    }
    if (settings.enable_boundary_tracking) {
        export_boundary_vtp(ptcls, boundary_edges, boundary_normals_per_particle, settings.data_dir, settings.start_step, "time");
    }

    //  1g) create instance of assemblers and linear solver
    ElasticityAssembler EL_assembler;
    PhaseFieldAssembler PF_assembler;
    LinearSolver linear_solver;

    Eigen::VectorXd F_ext;

    TimingBreakdown cumulative_timing;
    int completed_steps = 0;
    double F_load_top_accumulated =
        (settings.start_step > 0 && jfile.contains("F_load_top_accumulated"))
        ? jfile["F_load_top_accumulated"].get<double>() : 0.0;
    double F_load_from_int_accumulated =
        (settings.start_step > 0 && jfile.contains("F_load_from_int_accumulated"))
        ? jfile["F_load_from_int_accumulated"].get<double>() : 0.0;

    // Open residual log files (append so restarts continue the same file)
    const std::string res_el_file = settings.data_dir + "residuals_elasticity.csv";
    const std::string res_ph_file = settings.data_dir + "residuals_phasefield.csv";
    const bool res_el_is_new = !std::filesystem::exists(res_el_file);
    const bool res_ph_is_new = !std::filesystem::exists(res_ph_file);
    std::ofstream res_el_out(res_el_file, std::ios::app);
    std::ofstream res_ph_out(res_ph_file, std::ios::app);
    if (res_el_is_new) res_el_out << "step,ext_it,int_it,res_norm\n";
    if (res_ph_is_new) res_ph_out << "step,ext_it,res_norm\n";

    // Log when the Heaviside deadband correction is active
    const std::string corr_file = settings.data_dir + "heaviside_correction.csv";
    const bool corr_is_new = !std::filesystem::exists(corr_file);
    std::ofstream corr_out(corr_file, std::ios::app);
    if (corr_is_new) corr_out << "step,int_it,correction_count\n";



    // Write the zero initial entry only for a fresh run (not a restart).
    // On restart the CSV already contains data up to start_step.
    if (settings.start_step == 0) {
        const std::string lp_file = settings.data_dir + "load_path_diagram.csv";
        const bool write_header = !std::filesystem::exists(lp_file);
        std::ofstream lp_out(lp_file, std::ios::app);
        if (write_header)
            lp_out << "step,F_load_bottom,F_load_top,F_load_top_dof,F_load_old\n";
        lp_out << 0 << ","
               << std::scientific << std::setprecision(10) << 0.0 << ","
               << std::scientific << std::setprecision(10) << 0.0 << ","
               << std::scientific << std::setprecision(10) << 0.0 << ","
               << std::scientific << std::setprecision(10) << 0.0 << "\n";
    }

    /*========================================
                STEP 2: TIME LOOP
    ========================================*/
    for (int time_it = 0; time_it < settings.n_time_it; ++time_it) {
        const int current_step = settings.start_step + time_it + 1;
        const auto t_step_start = clock::now();
        TimingBreakdown step_timing;

        auto add_timing = [&](const std::string& label, const clock::time_point& t0) {
            step_timing.add(label, sec(clock::now() - t0).count());
        };

        std::cout << "\n";
        std::cout << BOLD << "===== TIME ITERATION " << (time_it + 1) << "/" << settings.n_time_it
                  << " (global step " << current_step << ") =====" << RESET << "\n\n";

        // 2a) Create particle <-> grid connectivity
        const auto t_mesh_start = clock::now();
        ptcls.init_particle_mesh ();
        add_timing("mesh_connectivity", t_mesh_start);
        idx_t num_nodes = ptcls.grid.num_global_nodes();

        // 2b) compute B-matrices for all particles
        const auto t_bmats_start = clock::now();
        auto particle_Bmatrices = EL_assembler.compute_B_matrices(ptcls);
        add_timing("B_matrix_precompute", t_bmats_start);

        // 2c) Compute DOF mapping for elasticity [active_x, active_y, dirichlet_x, dirichlet_y]
        const auto t_dof_el_start = clock::now();
        auto EL_dof_map = EL_assembler.compute_elasticity_dof_mapping(ptcls, bc_info, bc_info_val, settings.node_activation_alpha);
        add_timing("dof_mapping_elasticity", t_dof_el_start);
        idx_t EL_system_size = EL_dof_map.total_size;

        // 2d) Compute DOF mapping for phase field [active]
        const auto t_dof_pf_start = clock::now();
        auto PF_dof_map = PF_assembler.compute_phasefield_dof_mapping(ptcls);
        add_timing("dof_mapping_phasefield", t_dof_pf_start);

        // 2e) Before cleaning the grid vars, compute external forces at beginning of time step
        Eigen::VectorXd F_ext_0(EL_system_size); 
        if (current_step == 1) {
            F_ext_0 = Eigen::VectorXd::Zero(EL_system_size);
         } else {
            F_ext_0 = EL_assembler.map_gridvar_to_dof_vec(grid_vars, "f_ext_x_g", 0, EL_dof_map) + 
                    EL_assembler.map_gridvar_to_dof_vec(grid_vars, "f_ext_y_g", 1, EL_dof_map);
         }

        // 2f) clean grid variables
        for (auto& [name, values] : grid_vars) {
            std::fill(values.begin(), values.end(), 0.0);
        }

        // 2g) recompute nodal volume V_I = sum_p N_I(x_p)*V_p for diagnostic export
        {
            const auto& V_p_arr = ptcls.dprops.at("V_p");
            auto& V_I_g = grid_vars["V_I_g"];
            V_I_g.assign(num_nodes, 0.0);
            for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                auto icell = ptcls.grid[ptcls.ptcl_to_grd[ip]];
                for (int inode = 0; inode < 4; ++inode)
                    V_I_g[icell.gt(inode)] += icell.shp(ptcls.x[ip], ptcls.y[ip], inode) * V_p_arr[ip];
            }
        }

         //external forces for current time step
        F_ext = EL_assembler.assemble_global_force_vector(ptcls, grid_vars, EL_dof_map);
        // increment of external forces  -  non zero only in the degrees of freedom
        Eigen::VectorXd DF_ext = F_ext - F_ext_0;
        DF_ext.segment(EL_dof_map.ndofs.x + EL_dof_map.ndofs.y, EL_dof_map.ndir.x + EL_dof_map.ndir.y).setZero();

        Eigen::VectorXd res_u = DF_ext; // initialize residual with external force increment (will be updated with internal forces in the loop)
     
        /*=========================================================
                STEP 3: EXTERNAL LOOP: fixed point for phase field
          ==========================================================*/

        int max_ext_it = settings.is_phase_field ? settings.n_ext_it : 1;
        Eigen::SparseMatrix<double> K_ph;
        Eigen::VectorXd c;
        Eigen::VectorXd F_ph;
        double F_load = 0.0;
        Eigen::VectorXd DF_int_converged = Eigen::VectorXd::Zero(EL_system_size);

        if (settings.is_phase_field) {
            const auto t_pf_assembly_start = clock::now();
            // 3a) Assemble phase field right-hand side vector 
            ptcls.p2g(grid_vars, {"V_p"}, {"f_ph_g"});
            F_ph = PF_assembler.map_gridvar_to_dof_vec(grid_vars, "f_ph_g", PF_dof_map);

            // 3b) Assemble phase field stiffness matrix
            K_ph = PF_assembler.assemble_matrix(ptcls, grid_vars, PF_dof_map, nullptr, settings.phasefield_diag_reg);
            add_timing("phasefield_initial_assembly", t_pf_assembly_start);

        }

        // Save committed stress from previous step for incremental force computation
        const std::vector<double> sigma_yy_old = ptcls.dprops.at("sigma_yy_p");
        const std::vector<double> sigma_xy_old = ptcls.dprops.at("sigma_xy_p");

        const auto t_ext_loop_start = clock::now();
        for (int ext_it = 0; ext_it < max_ext_it; ++ext_it) {
            std::cout << BOLD << "  --- EXTERNAL ITERATION " << (ext_it + 1) << "/" << max_ext_it << " ---" << RESET << "\n\n";
            ParticleHistoryState history_state(ptcls.num_particles);

            if (settings.is_phase_field) {                
                // 3c) Solve linear system K_ph * c = f_ph
                const auto t_pf_solve_start = clock::now();
                c = linear_solver.solve(K_ph, K_ph, F_ph,"Phase Field Problem", current_step, settings.data_dir);
                add_timing("phasefield_linear_solve", t_pf_solve_start);

                // Clamp to [0,1]: the analytical solution is non-negative but the
                // Laplacian term can push near-crack nodes slightly below zero.
                c = c.cwiseMax(1e-12).cwiseMin(1.0);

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
            // initialize strain and stress states
                ParticleStrainState strain_state(ptcls.num_particles);
                ParticleStressState stress_state(ptcls.num_particles);
                std::vector<Eigen::Matrix3d> D_matrices;
              if (settings.is_elasticity) {
                
                // 4a) Initialize displacement vector and reset residual
                Eigen::VectorXd  Du(EL_system_size);
                Du.setZero();
                res_u = DF_ext;
                // Set prescribed Dirichlet increment in res_u from the start
                {
                    idx_t dir_start_x = EL_dof_map.ndofs.x + EL_dof_map.ndofs.y;
                    for (idx_t k = 0; k < EL_dof_map.ndir.x; ++k)
                        res_u[dir_start_x + k] = EL_dof_map.prescribed_x[k];
                    idx_t dir_start_y = dir_start_x + EL_dof_map.ndir.x;
                    for (idx_t k = 0; k < EL_dof_map.ndir.y; ++k)
                        res_u[dir_start_y + k] = EL_dof_map.prescribed_y[k];
                }

                // assemble penalty terms for weak Dirichlet boundary conditions and add to residual
                auto [F_ext_penalty, F_int_penalty, K_penalty] = settings.enable_boundary_tracking
                    ? EL_assembler.assemble_penalty_terms(ptcls, Du, EL_dof_map, boundary_normals_per_particle, current_step)
                    : EL_assembler.assemble_penalty_terms(ptcls, Du, EL_dof_map, current_step);
                res_u += (F_ext_penalty - F_int_penalty);

                for (int int_it = 0; int_it < settings.n_int_it; ++int_it) {
                    std::cout << BOLD << "    > INTERNAL ITERATION " << (int_it + 1) << "/" << settings.n_int_it << RESET << "\n";
                    const auto t_inner_start = clock::now();
                   
                     // 4b) compute constitutive matrices for all particles
                    const ParticleStrainState* constitutive_strain = (int_it == 0) ? nullptr : &strain_state;
                    const auto t_constitutive_start = clock::now();
                    EL_assembler.compute_constitutive_matrices(ptcls, constitutive_strain, settings.is_plane_stress, D_matrices);
                    add_timing("elasticity_constitutive", t_constitutive_start);
                    
                    // 4c) Assemble stiffness matrix
                    const auto t_k_start = clock::now();
                    auto K_el = EL_assembler.assemble_global_stiffness_matrix(ptcls, particle_Bmatrices, D_matrices, EL_dof_map, settings.elasticity_diag_reg);
                    add_timing("elasticity_stiffness_assembly", t_k_start);
                    
                    K_el += K_penalty;
                    

                    
                    // 4d) Solve linear system K * du = res_u
                    const auto t_el_solve_start = clock::now();
                    Eigen::VectorXd du = linear_solver.solve(K_el, K_penalty, res_u,"Elasticity Problem", current_step, settings.data_dir);
                    add_timing("elasticity_linear_solve", t_el_solve_start);

                    // ── MATRIX DIAGNOSTIC: K diagonal vs residual at cracked nodes ──
                    // For every particle with c < 0.3 whose nodes produce non-trivial
                    // du, print K_diag / residual / du / res÷K_diag for each free DOF.
                    // Also reports global K diagonal range as a cheap conditioning proxy.
                    // Reveals whether runaway comes from near-zero physical stiffness
                    // (g(c)²→0) or from diag_reg being the only floor.
                    if (current_step >= 5890) {
                        const Eigen::VectorXd K_diag_vec = K_el.diagonal();

                        // Free DOFs: [0, ndofs.x+ndofs.y); Dirichlet DOFs: remainder.
                        // Dirichlet rows are explicitly set to 1.0 — separating them
                        // avoids masking the physical minimum with that sentinel value.
                        const idx_t n_free = EL_dof_map.ndofs.x + EL_dof_map.ndofs.y;
                        Eigen::Index kd_free_min_dof = 0;
                        double kd_free_min = K_diag_vec.head(n_free).minCoeff(&kd_free_min_dof);
                        double kd_free_max = K_diag_vec.head(n_free).maxCoeff();
                        double kd_dir_min  = K_diag_vec.tail(EL_dof_map.total_size - n_free).minCoeff();
                        std::cout << "  [MATRIX-DIAG] step=" << current_step
                                  << " int_it=" << (int_it + 1)
                                  << "  free K_diag: min=" << std::scientific << std::setprecision(3)
                                  << kd_free_min << " (dof " << kd_free_min_dof << ")"
                                  << "  max=" << kd_free_max
                                  << "  proxy_cond=" << kd_free_max / std::max(kd_free_min, 1e-300)
                                  << "  | dirichlet min=" << kd_dir_min << "\n";

                    }
                    // ── END MATRIX DIAGNOSTIC ─────────────────────────────────────────

                    const auto t_update_start = clock::now();

                    // 4e) Update displacement increment (Du=Du+du) and store in grid_vars
                    EL_assembler.increment_displacement(du, Du, grid_vars, EL_dof_map);

                    // 4f) Compute strain state from displacement increment
                    EL_assembler.compute_strain(grid_vars, ptcls, particle_Bmatrices, strain_state);

                    // 4f.1) Recompute constitutive matrices with updated strain state
                    EL_assembler.compute_constitutive_matrices(ptcls, &strain_state, settings.is_plane_stress, D_matrices);
                    if (EL_assembler.last_correction_count > 0)
                        corr_out << current_step << "," << int_it << ","
                                 << EL_assembler.last_correction_count << "\n";

                    // 4g) Compute stress state from strain state
                    EL_assembler.compute_stress(ptcls, strain_state, D_matrices, stress_state);

                    // 4h) Compute internal force increment from particle stresses
                    auto DF_int = EL_assembler.compute_internal_forces(ptcls, stress_state, particle_Bmatrices, grid_vars, EL_dof_map);
                    DF_int_converged = DF_int;

                    // 4i) Compute residual on degrees of freedom and map to Eigen vector
                    res_u = (F_ext - F_ext_0) - DF_int;
                    // Set Dirichlet nodes: prescribed increment on first iteration, zero on subsequent
                    if (int_it == 0) {
                        idx_t dir_start_x = EL_dof_map.ndofs.x + EL_dof_map.ndofs.y;
                        for (idx_t k = 0; k < EL_dof_map.ndir.x; ++k)
                            res_u[dir_start_x + k] = EL_dof_map.prescribed_x[k];
                        idx_t dir_start_y = dir_start_x + EL_dof_map.ndir.x;
                        for (idx_t k = 0; k < EL_dof_map.ndir.y; ++k)
                            res_u[dir_start_y + k] = EL_dof_map.prescribed_y[k];
                    } else {
                        res_u.segment(EL_dof_map.ndofs.x + EL_dof_map.ndofs.y, EL_dof_map.ndir.x + EL_dof_map.ndir.y).setZero();
                    }

                    // assemble penalty terms for weak Dirichlet boundary conditions and add to residual
                    auto [f_ext_penalty, f_int_penalty, K_penalty] = settings.enable_boundary_tracking
                        ? EL_assembler.assemble_penalty_terms(ptcls, Du, EL_dof_map, boundary_normals_per_particle, current_step)
                        : EL_assembler.assemble_penalty_terms(ptcls, Du, EL_dof_map, current_step);
                    res_u += (f_ext_penalty - f_int_penalty);

                    add_timing("elasticity_state_update", t_update_start);

                
                    // 4j) Check convergence
                    double res_el_norm = res_u.norm();  // L2 norm

                    std::cout << "    Residual norm: "
                              << std::scientific << std::setprecision(6)
                              << res_el_norm
                              << std::defaultfloat << "\n\n";

                    res_el_out << current_step << "," << ext_it << "," << int_it << ","
                               << std::scientific << std::setprecision(10) << res_el_norm << "\n";
                    res_el_out.flush();

                    const auto t_inner_end = clock::now();
                    const double t_inner_s = sec(t_inner_end - t_inner_start).count();
                    step_timing.add("elasticity_inner_iteration_total", t_inner_s);
                    std::cout << "    Inner iteration total [s]: " << std::fixed << std::setprecision(3)
                              << t_inner_s << "\n\n";

                    if (res_el_norm < settings.tol_el) {
                        std::cout << "    Elasticity solver converged after " << int_it + 1 << " iterations!" << std::endl;
                        break;
                    }

                    if (int_it == settings.n_int_it - 1) {
                        std::cerr << "\n  ERROR: Elasticity internal loop did NOT converge after "
                                  << settings.n_int_it << " iterations at global step " << current_step
                                  << " (residual norm = " << std::scientific << std::setprecision(6)
                                  << res_el_norm << ").\n"
                                  << "  Saving emergency restart checkpoint and aborting.\n";

                        const std::string emergency_file = settings.data_dir
                            + "DATA_restart_step_" + std::to_string(current_step)
                            + "_NO_CONVERGENCE.json";
                        write_restart_checkpoint(emergency_file,
                                                 ptcls,
                                                 grid_vars,
                                                 bc_info,
                                                 bc_info_val,
                                                 jfile["grid_properties"],
                                                 current_step,
                                                 F_load_top_accumulated,
                                                 F_load_from_int_accumulated);
                        std::cerr << "  Emergency restart saved to: " << emergency_file << "\n";

                        return 1;
                    }

                }
            }
            const auto t_history_start = clock::now();
            EL_assembler.compute_History_Field(ptcls, strain_state, settings.is_plane_stress, history_state);
            add_timing("history_field_update", t_history_start);

            Eigen::VectorXd res_ph;
            if (settings.is_phase_field) {
                // compute the phase-field residual
                 const auto t_pf_res_start = clock::now();
                 K_ph = PF_assembler.assemble_matrix(ptcls, grid_vars, PF_dof_map, &history_state, settings.phasefield_diag_reg);
                 res_ph = K_ph * c - F_ph;
                 add_timing("phasefield_residual_eval", t_pf_res_start);
            } else { 
                res_ph = Eigen::VectorXd::Zero(PF_dof_map.total_size);
            }

            double res_ph_norm = res_ph.norm();
            std::cout << "  Phase field residual norm: "
                      << std::scientific << std::setprecision(6)
                      << res_ph_norm
                      << std::defaultfloat << std::endl;

            res_ph_out << current_step << "," << ext_it << ","
                       << std::scientific << std::setprecision(10) << res_ph_norm << "\n";
            res_ph_out.flush();
            const bool ph_converged = (res_ph_norm < settings.tol_ph);
            const bool ph_last_it   = (ext_it == max_ext_it - 1);
            if (ph_converged) {
                std::cout << "  Phase field solver converged after " << ext_it + 1 << " iterations!" << std::endl;
            } else if (ph_last_it) {
                std::cerr << "  WARNING: Phase field staggered loop did NOT converge after "
                          << max_ext_it << " iterations at global step " << current_step
                          << " (residual = " << std::scientific << std::setprecision(6)
                          << res_ph_norm << "). Committing state anyway.\n";
            }
            if (ph_converged || ph_last_it) {
                // committing to dprops all the changes
                for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {

                            if (settings.update_particle_volume) {
                                const double d_exx = strain_state.exx[ip]  - ptcls.dprops["eps_xx_p"][ip];
                                const double d_eyy = strain_state.eyy[ip]  - ptcls.dprops["eps_yy_p"][ip];
                                const double d_gxy = strain_state.gxy[ip]  - ptcls.dprops["gamma_xy_p"][ip];
                                const double update = (1+d_exx+d_eyy);
                                ptcls.dprops["V_p"][ip] *= update;
                            }

                            ptcls.dprops["eps_xx_p"][ip] = strain_state.exx[ip];
                            ptcls.dprops["eps_yy_p"][ip] = strain_state.eyy[ip];
                            ptcls.dprops["gamma_xy_p"][ip] = strain_state.gxy[ip];

                            ptcls.dprops["sigma_xx_p"][ip] = stress_state.sxx[ip];
                            ptcls.dprops["sigma_yy_p"][ip] = stress_state.syy[ip];
                            ptcls.dprops["sigma_xy_p"][ip] = stress_state.sxy[ip];

                            ptcls.dprops["H_p"][ip] = history_state.h[ip];
                        }
                break;
            }
        }
        add_timing("external_loop_total", t_ext_loop_start);

        // Grid to particles: displacement at particles
        const auto t_g2p_du_start = clock::now();
        ptcls.g2p(grid_vars, {"Dux", "Duy"}, {"ux_p", "uy_p"});

        ptcls.dprops["Dux_p"] = std::vector<double>(ptcls.num_particles, 0.0);
        ptcls.dprops["Duy_p"] = std::vector<double>(ptcls.num_particles, 0.0);
        ptcls.g2p(grid_vars, {"Dux", "Duy"}, {"Dux_p", "Duy_p"});
        add_timing("g2p_displacement", t_g2p_du_start);

        // ── ESCAPE DIAGNOSTIC ──────────────────────────────────────────────
        // Print info for every particle with ph_field_p below the watch threshold.
        // Helps identify whether large motion comes from grid interpolation,
        // penalty BC, or a specific neighbour node.
        {
            constexpr double WATCH_C   = 0.3;   // phase-field threshold to watch
            constexpr double WATCH_DU  = 1e-7;  // minimum |Du| worth printing
            const auto& ph  = ptcls.dprops.at("ph_field_p");
            const auto& DUX = ptcls.dprops.at("Dux_p");
            const auto& DUY = ptcls.dprops.at("Duy_p");
            const auto& Dux_g = grid_vars.at("Dux");
            const auto& Duy_g = grid_vars.at("Duy");
            const auto& wbc_x = ptcls.iprops.at("weak_bc_x");
            const auto& wbc_y = ptcls.iprops.at("weak_bc_y");

            bool header_printed = false;
            for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                if (ph[ip] >= WATCH_C) continue;
                const double du_mag = std::hypot(DUX[ip], DUY[ip]);
                if (du_mag < WATCH_DU) continue;

                if (!header_printed) {
                    std::cout << "\n  [ESCAPE-DIAG] step=" << current_step
                              << "  (ph<" << WATCH_C << ", |Du|>" << WATCH_DU << ")\n"
                              << "  ip        x          y       ph_field"
                              << "    Dux_p      Duy_p    wbc_x wbc_y"
                              << "  | node_Dux(n0..n3)   node_Duy(n0..n3)\n";
                    header_printed = true;
                }

                std::cout << "  " << std::setw(6) << ip
                          << "  " << std::fixed << std::setprecision(5) << ptcls.x[ip]
                          << "  " << ptcls.y[ip]
                          << "  " << std::scientific << std::setprecision(3) << ph[ip]
                          << "  " << DUX[ip] << "  " << DUY[ip]
                          << "  " << wbc_x[ip] << "  " << wbc_y[ip]
                          << "  |";

                auto icell = ptcls.grid[ptcls.ptcl_to_grd[ip]];
                for (int in = 0; in < 4; ++in) {
                    idx_t gn = icell.gt(in);
                    std::cout << "  (" << std::scientific << std::setprecision(2)
                              << Dux_g[gn] << "," << Duy_g[gn] << ")";
                }
                std::cout << "\n";
            }
            if (header_printed) std::cout << "\n";
        }
        // ── END ESCAPE DIAGNOSTIC ──────────────────────────────────────────

        const auto t_loadpath_total_start = clock::now();
        {
            const auto& bc_y_fixed   = bc_info.at("bc_y");
            const auto& weak_bc_y_p  = ptcls.iprops.at("weak_bc_y");
            const auto& sigma_yy_new = ptcls.dprops.at("sigma_yy_p");
            const auto& sigma_xy_new = ptcls.dprops.at("sigma_xy_p");
            const auto& V_p_arr      = ptcls.dprops.at("V_p");

            // Assemble y internal force at each node from total and incremental stress.
            auto& f_tot_y_g = grid_vars["f_tot_y_g"];
            auto& f_inc_y_g = grid_vars["f_inc_y_g"];
            f_tot_y_g.assign(num_nodes, 0.0);
            f_inc_y_g.assign(num_nodes, 0.0);
            for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                const double syy   = sigma_yy_new[ip];
                const double sxy   = sigma_xy_new[ip];
                const double d_syy = syy - sigma_yy_old[ip];
                const double d_sxy = sxy - sigma_xy_old[ip];
                for (int inode = 0; inode < 4; ++inode) {
                    idx_t gnode = particle_Bmatrices[ip][inode].node;
                    const auto& B   = particle_Bmatrices[ip][inode].matrix;
                    const double b11 = B(1, 1), b21 = B(2, 1);
                    f_tot_y_g[gnode] += (b11 * syy   + b21 * sxy)   * V_p_arr[ip];
                    f_inc_y_g[gnode] += (b11 * d_syy + b21 * d_sxy) * V_p_arr[ip];
                }
            }

            // Collect nodes connected to top constrained particles (shared by Method B and old method)
            std::unordered_set<idx_t> top_nodes;
            for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                if (weak_bc_y_p[ip] != 1) continue;
                for (int inode = 0; inode < 4; ++inode)
                    top_nodes.insert(particle_Bmatrices[ip][inode].node);
            }

            // Method A: total stress at bottom fixed nodes
            F_load = 0.0;
            for (idx_t inode = 0; inode < static_cast<idx_t>(num_nodes); ++inode) {
                if (bc_y_fixed[inode] == 1)
                    F_load += f_tot_y_g[inode];
            }

            // Method B: incremental stress accumulated at top constrained nodes
            double dF_top = 0.0;
            for (idx_t gnode : top_nodes)
                dF_top += f_inc_y_g[gnode];
            F_load_top_accumulated += dF_top;

            // Method D: total internal force at top-row nodes from converged DOF vector
            // F_int_total = F_ext_0 + DF_int_converged (by equilibrium at previous step)
            double F_load_from_int = 0.0;
            const Eigen::VectorXd F_int_total = F_ext_0 + DF_int_converged;

            for (idx_t gnode : top_nodes) {
                if (EL_dof_map.pivot.y[gnode] == 0) continue; // inactive node: no DOF, skip
                const idx_t dof_y = EL_assembler.grid_to_dof_mapping(gnode, 1, EL_dof_map);
                F_load_from_int += F_int_total[dof_y];
            }
            F_load_from_int_accumulated += F_load_from_int;

            // Method old    : total stress at top constrained PARTICLE        
            double F_load_old = 0.0;
            const auto& wbc_y     = ptcls.iprops.at("weak_bc_y");
            const auto& wbc_y_val = ptcls.dprops.at("weak_bc_y_val");
            const auto& wbc_x     = ptcls.iprops.at("weak_bc_x");
            const auto& wbc_x_val = ptcls.dprops.at("weak_bc_x_val");

            const auto& sigma_xx  = ptcls.dprops.at("sigma_xx_p");
            const auto& sigma_yy  = ptcls.dprops.at("sigma_yy_p");
            const auto& sigma_xy  = ptcls.dprops.at("sigma_xy_p");
            const auto& V_p       = ptcls.dprops.at("V_p");
            /*for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                if (wbc_x[ip] == 1 && wbc_x_val[ip] > 0.0) {
                    // traction y-component: (σ · n)_x = σ_xx * nx + σ_xy * ny
                    double nx, ny;
                    if (settings.enable_boundary_tracking) {
                        nx = boundary_normals_per_particle[ip][0];
                        ny = boundary_normals_per_particle[ip][1];
                    } else {
                        nx = 1.0; ny = 0.0; // default: loaded top face
                    }
                    F_load += (sigma_xx[ip] * nx + sigma_xy[ip] * ny) * std::sqrt(V_p[ip]);
                }
            }*/

            for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                if (wbc_y[ip] == 1 && wbc_y_val[ip] > 0.0) {
                    // traction y-component: (σ · n)_y = σ_xy * nx + σ_yy * ny
                    double nx, ny;
                    if (settings.enable_boundary_tracking) {
                        nx = boundary_normals_per_particle[ip][0];
                        ny = boundary_normals_per_particle[ip][1];
                    } else {
                        nx = 0.0; ny = 1.0; // default: loaded top face
                    }
                    F_load_old += (sigma_xy[ip] * nx + sigma_yy[ip] * ny) * std::sqrt(V_p[ip]);
                }
            }

            std::cout << "  F_load bottom (total stress):      "
                      << std::scientific << std::setprecision(6) << -F_load << "\n";
            std::cout << "  F_load top    (incremental accum): "
                      << std::scientific << std::setprecision(6) << F_load_top_accumulated << "\n";
            std::cout << "  F_load top    (DOF vector):        "
                      << std::scientific << std::setprecision(6) << F_load_from_int << "\n";
            std::cout << "  F_load old    (total at top nodes):"
                      << std::scientific << std::setprecision(6) << F_load_old << "\n";

            const std::string lp_file = settings.data_dir + "load_path_diagram.csv";
            const bool write_header = !std::filesystem::exists(lp_file);
            std::ofstream lp_out(lp_file, std::ios::app);
            if (write_header)
                lp_out << "step,F_load_bottom,F_load_top,F_load_top_dof,F_load_old\n";
            lp_out << current_step << ","
                   << std::scientific << std::setprecision(10) << -F_load << ","
                   << std::scientific << std::setprecision(10) << F_load_top_accumulated << ","
                   << std::scientific << std::setprecision(10) << F_load_from_int_accumulated << ","
                   << std::scientific << std::setprecision(10) << F_load_old << "\n";
        }
        add_timing("load_path_total", t_loadpath_total_start);

        // Update particle positions using stepper
        const auto t_stepper_start = clock::now();
        stepper step(ptcls.x, ptcls.y, ptcls.dprops["Dux_p"], ptcls.dprops["Duy_p"]);
        for (size_t p = 0; p < ptcls.num_particles; ++p) {
            step(p);
        }
        add_timing("particle_position_update", t_stepper_start);

        // Track boundary edges using alpha-shape and compute normals (optional)
        if (settings.enable_boundary_tracking) {
            const auto t_boundary_start = clock::now();
            boundary_edges = boundary_tracker.track_outer_boundary_edges(ptcls, settings.boundary_alpha);
            boundary_normals_per_particle = boundary_tracker.get_normals_per_particle(ptcls, boundary_edges);
            add_timing("boundary_tracking", t_boundary_start);
            std::cout << "  Boundary edges (alpha-shape): " << boundary_edges.size() << std::endl;
        }
      
        // Export simulation results for visualization:
        // Inside [tstart, tstop] use export_window_every cadence; outside use export_every_steps.
        double t_io_export_s = 0.0;
        const bool has_every_step_window =
            (settings.export_every_step_tstart >= 0) &&
            (settings.export_every_step_tstop >= settings.export_every_step_tstart);
        const bool in_every_step_window =
            has_every_step_window &&
            (current_step >= settings.export_every_step_tstart) &&
            (current_step <= settings.export_every_step_tstop);
        const bool export_now = in_every_step_window
            ? ((current_step - settings.export_every_step_tstart) % settings.export_window_every == 0)
            : ((current_step - settings.start_step) % settings.export_every_steps == 0);

        if (export_now) {
            const auto t_io_export_start = clock::now();
            if (settings.enable_boundary_tracking) {
                export_boundary_vtp(ptcls, boundary_edges, boundary_normals_per_particle, settings.data_dir, current_step, "time");
            }
            export_data(ptcls, grid_vars, settings.data_dir, current_step, "time", settings.particle_fields_to_export, settings.particle_export_format, settings.grid_fields_to_export, true);
            // Export damage (= 1 - ph_field) for particles above threshold
            if (settings.is_phase_field) {
                const auto& ph = ptcls.dprops.at("ph_field_p");
                std::vector<double> damage(ptcls.num_particles);
                for (idx_t ip = 0; ip < ptcls.num_particles; ++ip)
                    damage[ip] = 1.0 - ph[ip];
                export_threshold_vtp(ptcls, damage, "damage", 1e-1, settings.data_dir, current_step, "time");
            }
            const auto t_io_export_end = clock::now();
            t_io_export_s = sec(t_io_export_end - t_io_export_start).count();
        }
        step_timing.add("io_visualization_export", t_io_export_s);

        const auto t_io_restart_step_start = clock::now();
        const bool has_restart_window =
            (settings.restart_every_step_tstart >= 0) &&
            (settings.restart_every_step_tstop >= settings.restart_every_step_tstart);
        const bool in_restart_window =
            has_restart_window &&
            (current_step >= settings.restart_every_step_tstart) &&
            (current_step <= settings.restart_every_step_tstop);
        const bool save_restart_now =
            in_restart_window ||
            ((current_step - settings.start_step) % settings.restart_every_steps == 0);
        if (save_restart_now) {
            const std::string current_restart_step_file = settings.data_dir + "DATA_restart_step_" + std::to_string(current_step) + ".json";
            write_restart_checkpoint(current_restart_step_file,
                                     ptcls,
                                     grid_vars,
                                     bc_info,
                                     bc_info_val,
                                     jfile["grid_properties"],
                                     current_step,
                                     F_load_top_accumulated,
                                     F_load_from_int_accumulated);
        }
        const auto t_io_restart_step_end = clock::now();
        const double t_io_restart_step_s = sec(t_io_restart_step_end - t_io_restart_step_start).count();
        step_timing.add("io_restart_checkpoint", t_io_restart_step_s);

        const double t_io_total_s = t_io_export_s + t_io_restart_step_s;
        step_timing.add("io_total", t_io_total_s);
        std::cout << "  Output I/O timing [s]"
                  << " | export_data=" << t_io_export_s
                  << " | restart_step=" << t_io_restart_step_s
                  << " | total=" << t_io_total_s
                  << std::endl;

        const double t_step_total_s = sec(clock::now() - t_step_start).count();
        step_timing.add("time_step_total", t_step_total_s);

        /*std::cout << "\n" << BOLD << "  Step timing summary [s]" << RESET << "\n";
        step_timing.print_sorted("  (sorted by descending cost)");

        cumulative_timing.merge(step_timing);
        ++completed_steps;
        std::cout << "\n" << BOLD << "  Cumulative average per step [s]" << RESET << "\n";
        cumulative_timing.print_sorted("  (sorted by descending avg cost)", static_cast<double>(completed_steps));
        */
        // Save step timing to CSV for live monitoring
        {
            const std::string st_file = settings.data_dir + "step_timings.csv";
            const bool write_header = !std::filesystem::exists(st_file) || (current_step == settings.start_step + 1);
            std::ofstream st_out(st_file, std::ios::app);
            if (write_header)
                st_out << "step,t_total_s\n";
            st_out << current_step << ","
                   << std::scientific << std::setprecision(10) << t_step_total_s << "\n";
        }

    } // End time loop

    return 0;
}

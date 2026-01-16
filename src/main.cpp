#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <iomanip>  // Added for std::setw
#include <json.hpp>
#include <particles.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include "mpm_data.h"
#include "ElasticityAssembler.h"
#include "LinearSolver.h"
#include "PhaseFieldAssembler.h"

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

// Function to export simulation results for visualization
void export_data(const particles_t& ptcls, 
                const std::map<std::string, std::vector<double>>& grid_vars,
                const std::string& dataDir, 
                int time, 
                const std::string& label = "") {
    
    std::string time_label = label.empty() ? std::to_string(time) : label + "_" + std::to_string(time);
    
    // Export particle data to CSV
    std::string filename = dataDir + "particles_" + time_label + ".csv";
    std::ofstream outfile(filename);
    ptcls.print<particles_t::output_format::csv>(outfile);
    outfile.close();
    std::cout << "Exported particle data to " << filename << std::endl;
    
    // Export grid data to VTS
    std::string grid_filename = dataDir + "grid_" + time_label + ".vts";
    ptcls.grid.vtk_export(grid_filename.c_str(), grid_vars);
    std::cout << "Exported grid data to " << grid_filename << std::endl;
}
class
stepper {
private :
  std::vector<double> &x;
  std::vector<double> &y;
  std::vector<double> &ux;
  std::vector<double> &uy;
  
public :
  
  stepper (std::vector<double> &x_, std::vector<double> &y_,
	   std::vector<double> &ux_, std::vector<double> &uy_)
    : x(x_), y(y_), ux(ux_), uy(uy_) {}
  
  /// Allow the class to be used as a function object
  void operator() (int n) {

    //update particles positions
    x[n] += ux[n];
    y[n] += uy[n];
  } 

};


int main() {

    bool is_phase_field = false;
    bool is_elasticity = true; 
    bool is_plane_stress = false;  // Set to false for plane strain 

    // Set the directory path where the simulation data is stored
    std::string dataDir = "../data/Test11_fracture_gravity_and_compression/";
    std::string dataFile = dataDir + "DATA.json";
    
    // Load JSON file
    nlohmann::json jfile;  
    std::ifstream inbuf (dataFile);
    inbuf >> jfile; 

    // Initialize grid from JSON
    quadgrid_t<std::vector<double>> grid (jfile["grid_properties"]);
    double Ngrid_nodes;
    Ngrid_nodes= grid.num_global_nodes ();
    
    
    // Pass JSON to particles_t constructor
    particles_t ptcls(jfile, grid);

    // load grid variables and node information (bc flags)
    std::map<std::string, std::vector<double>> grid_vars= 
    jfile["grid_vars"].get<std::map<std::string, std::vector<double>>> ();
    
    std::map<std::string, std::vector<int>> node_info= 
    jfile["node_info"].get<std::map<std::string, std::vector<int>>> ();
    
    // Export initial conditions (time = 0)
    export_data(ptcls, grid_vars, dataDir, 0, "time");

    // Set number of iterations
    int N_time_it{200};     // Number of time steps to simulate
    int N_ext_it{1};        // Number of outer iterations for phase field solver
    int N_int_it{1};       // Number of inner iterations for displacement solver

    std::vector<double> res_u;

    // initialize particle strain from particle properties
    std::vector<Eigen::Vector3d> eps_p(ptcls.num_particles);

    for (size_t p = 0; p < ptcls.num_particles; ++p) {
        eps_p[p] << ptcls.dprops["eps_xx_p"][p], 
                    ptcls.dprops["eps_yy_p"][p], 
                    ptcls.dprops["gamma_xy_p"][p];
    }

    // initialize particle stress from particle properties
    std::vector<Eigen::Vector3d> sigma_p(ptcls.num_particles);

    for (size_t p = 0; p < ptcls.num_particles; ++p) {
        sigma_p[p] << ptcls.dprops["sigma_xx_p"][p], 
                      ptcls.dprops["sigma_yy_p"][p], 
                      ptcls.dprops["sigma_xy_p"][p];
    }
    auto sigma_p0 = sigma_p;



    // Time stepping
    for (int time_it = 0; time_it < N_time_it; ++time_it) {
        std::cout << "Time step " << time_it + 1 << "/" << N_time_it << std::endl;
        
        // 1) clean grid variables
        for (auto& [name, values] : grid_vars) {
            std::fill(values.begin(), values.end(), 0.0);
        }

        // 2) Create particle <-> grid connectivity
        ptcls.init_particle_mesh ();
        idx_t num_nodes = ptcls.grid.num_global_nodes();

        ElasticityAssembler EL_assembler;
        PhaseFieldAssembler PF_assembler;
        LinearSolver linear_solver;

        // 3) compute B-matrices for all particles
        auto B_matrices = EL_assembler.compute_B_matrices(ptcls, grid_vars, Ngrid_nodes);
        
        // 4) Compute DOF mapping once for both stiffness matrix and force vector [active_x, active_y, dirichlet_x, dirichlet_y, inactive_x, inactive_y]
        auto [pivot_x, pivot_y] = EL_assembler.compute_dof_mapping(ptcls, node_info);
        
        idx_t ndofs_x=*std::max_element(pivot_x.begin(), pivot_x.end());
        idx_t ndofs_y=*std::max_element(pivot_y.begin(), pivot_y.end());
        idx_t ndir_x=-*std::min_element(pivot_x.begin(), pivot_x.end());
        idx_t ndir_y=-*std::min_element(pivot_y.begin(), pivot_y.end());

        idx_t EL_matrix_size = ndofs_x + ndofs_y + ndir_x + ndir_y;
        idx_t PF_matrix_size= num_nodes;

        Eigen::VectorXd u = Eigen::VectorXd::Zero(EL_matrix_size); // initialize displacement

        // Phase field outer loop
        int max_ext_it = is_phase_field ? N_ext_it : 1;
        for (int ext_it = 0; ext_it < max_ext_it; ++ext_it) {
            
            if (is_phase_field) {
                // Phase-field iterations
                // compute phase-field forcing term by mapping the particle volume to the grid
                ptcls.p2g(grid_vars, {"V_p"}, {"f_ph_g"});
                auto& f_ph_vec = grid_vars["f_ph_g"];  // std::vector<double>

                // Convert to Eigen::VectorXd using Map (no copying)
                Eigen::Map<Eigen::VectorXd> f_ph(f_ph_vec.data(), f_ph_vec.size());
                auto K_ph=PF_assembler.assemble_matrix(ptcls, grid_vars, PF_matrix_size);

                
                // Solve linear system K_ph * c = f_ph
                Eigen::VectorXd c = linear_solver.solve(K_ph, f_ph,"Phase Field Problem");
                grid_vars["ph_field_g"] = std::vector<double>(c.data(), c.data() + c.size());
                // Map phase field from grid to particles
                ptcls.g2p(grid_vars, {"ph_field_g"}, {"ph_field_p"});


            } else {  
                // Set phase field to 1.0 for all particles (no damage)
                ptcls.dprops["ph_field_p"] = std::vector<double>(ptcls.num_particles, 1.0);
            }
            
            
            // Elasticity inner loop
            if (is_elasticity) {
                 
                // compute constitutive matrices for all particles
                auto D_matrices = EL_assembler.compute_constitutive_matrices(ptcls, is_plane_stress);
                // Assemble external force vector
                auto f_ext = EL_assembler.assemble_global_force_vector(ptcls, grid_vars, pivot_x, pivot_y);
                 // Compute internal forces from particle stresses
                std::vector<Eigen::Vector3d> zero_vec(ptcls.num_particles, Eigen::Vector3d::Zero());
                 auto f_int = EL_assembler.compute_internal_forces(ptcls, B_matrices, sigma_p0, zero_vec,
                                                            pivot_x, pivot_y);
                
                // Map internal forces back to grid for visualization
                std::vector<double> f_int_x_g(num_nodes, 0.0);
                std::vector<double> f_int_y_g(num_nodes, 0.0);
                
                for (idx_t inode = 0; inode < num_nodes; ++inode) {
                    idx_t dof_x = pivot_x[inode];
                    idx_t dof_y = pivot_y[inode];
                    
                    if (dof_x > 0) {
                        f_int_x_g[inode] = f_int[dof_x-1];  // Active DOF
                    } else if (dof_x < 0) {
                        f_int_x_g[inode] = f_int[ndofs_x+ndofs_y-dof_x-1];  // Dirichlet node
                    }
                    
                    if (dof_y > 0) {
                        f_int_y_g[inode] = f_int[ndofs_x + dof_y-1];  // Active DOF
                    } else if (dof_y < 0) {
                        f_int_y_g[inode] = f_int[ndofs_x + ndofs_y + ndir_x - dof_y-1];  // Dirichlet node
                    }
                }
                
                // Store internal forces in grid_vars for export
                grid_vars["f_int_x_g"] = f_int_x_g;
                grid_vars["f_int_y_g"] = f_int_y_g;
                
                // Compute residual
                Eigen::VectorXd res_u = f_ext - f_int;

                
                // Convergence tolerance
                double tol = 1e-8;
                
                for (int int_it = 0; int_it < N_int_it; ++int_it) {
                    std::cout << "Inner iteration " << int_it + 1 << "/" << N_int_it << std::endl;
                    
                    // Assemble stiffness matrix
                    auto K_global = EL_assembler.assemble_global_stiffness_matrix(ptcls, B_matrices, D_matrices,
                                                                                pivot_x, pivot_y);
                    
                    // Solve linear system K * du = res_u
                    Eigen::VectorXd du = linear_solver.solve(K_global, res_u,"Elasticity Problem");
                

                    // Update displacements on the grid
                    u += du;

                    // compute strain increments at particles
                    auto d_eps_p = EL_assembler.compute_strain_increments(ptcls, B_matrices, du, 
                                                                        pivot_x, pivot_y);
                    
                    // Update particle strains and compute total stress (including initial stress)
                    for (size_t p = 0; p < ptcls.num_particles; ++p) {
                        eps_p[p] += d_eps_p[p];
                        
                        // Total stress = initial stress + elastic stress from strain
                        sigma_p[p] = D_matrices[p] * eps_p[p];
                    }
                    
                    // Compute internal forces from particle stresses
                    auto f_int = EL_assembler.compute_internal_forces(ptcls, B_matrices, sigma_p, sigma_p0,
                                                               pivot_x, pivot_y);
                   
                    
                    for (idx_t inode = 0; inode < num_nodes; ++inode) {
                    idx_t dof_x = pivot_x[inode];
                    idx_t dof_y = pivot_y[inode];
                    
                    if (dof_x > 0) {
                        f_int_x_g[inode] = f_int[dof_x-1];  // Active DOF
                    } else if (dof_x < 0) {
                        f_int_x_g[inode] = f_int[ndofs_x+ndofs_y-dof_x-1];  // Dirichlet node
                    }
                    
                    if (dof_y > 0) {
                        f_int_y_g[inode] = f_int[ndofs_x + dof_y-1];  // Active DOF
                    } else if (dof_y < 0) {
                        f_int_y_g[inode] = f_int[ndofs_x + ndofs_y + ndir_x - dof_y-1];  // Dirichlet node
                    }
                }
                
                // Store internal forces in grid_vars for export
                grid_vars["f_int_x_g"] = f_int_x_g;
                grid_vars["f_int_y_g"] = f_int_y_g;

                // Compute residual
                res_u = f_ext - f_int;


                // Check convergence
                double res_norm = res_u.norm();  // L2 norm
                std::cout << "  Residual norm: " << res_norm << std::endl;

                if (res_norm < tol) {
                        std::cout << " Inner solver converged after " << int_it + 1 << " iterations!" << std::endl;
                        break;
                    }

                } 
            } 
            
            // TODO: phase field update             
        }
        

        // Store grid displacements in grid_vars for p2g transfer
        idx_t pos_x, pos_y;
        for (size_t i = 0; i < num_nodes; ++i) {
            idx_t idof_x = pivot_x[i];
            idx_t idof_y = pivot_y[i];
             if (idof_x>0){
                pos_x=idof_x-1;
            } else if (idof_x<0) {
                pos_x=ndofs_x + ndofs_y - idof_x-1;
            } else {
                continue;
            }
            if (idof_y>0){
                pos_y=ndofs_x + idof_y-1;
            } else if (idof_y<0) {
                pos_y=ndofs_x + ndofs_y + ndir_x - idof_y-1;
            } else {
                continue;
            }

            grid_vars["ux"][i] = u(pos_x);
            grid_vars["uy"][i] = u(pos_y);
        }
        
        // Grid to particles: displacement at particles
        ptcls.g2p(grid_vars, {"ux", "uy"}, {"ux_p", "uy_p"});

        // Update particle positions using stepper
        stepper step(ptcls.x, ptcls.y, ptcls.dprops["ux_p"], ptcls.dprops["uy_p"]);
        for (size_t p = 0; p < ptcls.num_particles; ++p) {
            step(p);
        }
        
        // Export simulation results for visualization
        export_data(ptcls, grid_vars, dataDir, time_it + 1, "time");
        
    } 
    return 0;
}

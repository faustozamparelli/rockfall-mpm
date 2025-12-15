#include <iostream>
#include <fstream>
#include <json.hpp>
#include <particles.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include "mpm_data.h"
#include "PhaseFieldSolver.h"
#include "ElasticitySolver_new.h"

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

int main() {

    bool is_phase_field = false;
    bool is_elasticity = true; 
    bool is_plane_stress = true;  // Set to false for plane strain 

    // Set the directory path where the simulation data is stored
    std::string dataDir = "../data/Test0_square/";
    std::string dataFile = dataDir + "DATA.json";
    
    // Load JSON file
    nlohmann::json jfile;  // Create JSON object to hold data
    std::ifstream inbuf (dataFile);  // Open input file stream
    inbuf >> jfile;  // Parse JSON data from file into the object

    // Initialize grid from JSON
    quadgrid_t<std::vector<double>> grid (jfile["grid_properties"]);
    double Ngrid_nodes;
    Ngrid_nodes= grid.num_global_nodes ();
    
    
    // Pass JSON to particles_t constructor
    particles_t ptcls(jfile, grid);

    // load grid variables
    std::map<std::string, std::vector<double>> grid_vars= 
    jfile["grid_vars"].get<std::map<std::string, std::vector<double>>> ();
    

    // Set simulation parameters
    int N_time_it{1};  // Number of time steps to simulate
    int N_ext_it{1};   // Number of outer iterations for phase field solver
    int N_int_it{10};   // Number of inner iterations for displacement solver

    std::vector<double> res_ux;
    std::vector<double> res_uy;

    // Time stepping
    for (int time_it = 0; time_it < N_time_it; ++time_it) {
        // clean grid variables
        for (auto& [name, values] : grid_vars) {
            std::fill(values.begin(), values.end(), 0.0);
        }

        // Create particle <-> grid connectivity
        ptcls.init_particle_mesh ();

        // Create instance of ElasticitySolver
        ElasticitySolver_new EL_solver;

        // compute B-matrices for all particles
        auto B_matrices = EL_solver.compute_B_matrices(ptcls, grid_vars, Ngrid_nodes);
        
        // Compute DOF mapping once for both stiffness matrix and force vector
        auto [node_to_dof_x, node_to_dof_y, num_active] = EL_solver.compute_dof_mapping(ptcls);
        
        // compute constitutive matrices for all particles      
        auto D_matrices = EL_solver.compute_constitutive_matrices(ptcls, is_plane_stress);
        
        // Assemble global external force vector in blocked DOF ordering
        Eigen::VectorXd f_ext = EL_solver.assemble_global_force_vector(ptcls, grid_vars, 
                                                                      node_to_dof_x, node_to_dof_y);
        
         //initialize the residuals
        res_ux=ptcls.dprops["f_ext_x_p"];
        res_uy=ptcls.dprops["f_ext_y_p"];
        
        // Phase field outer loop
        int max_ext_it = is_phase_field ? N_ext_it : 1;
        for (int ext_it = 0; ext_it < max_ext_it; ++ext_it) {
            
            if (is_phase_field) {
                // TODO: phase-field iterations
            } else {
                // Set phase field to 1.0 for all particles (no damage)
                ptcls.dprops["ph_field_p"] = std::vector<double>(ptcls.num_particles, 1.0);
            }
            
            double du_x{0.0};
            double du_y{0.0};
            // Elasticity inner loop
            if (is_elasticity) {
                for (int int_it = 0; int_it < N_int_it; ++int_it) {
                    
                    std::cout << "Inner iteration " << int_it + 1 << "/" << N_int_it << std::endl;
                    
                    auto K_global = EL_solver.assemble_global_stiffness_matrix(ptcls, B_matrices, D_matrices, 
                                                                                node_to_dof_x, node_to_dof_y, num_active);
                    std::cout << "  Stiffness matrix assembled" << std::endl;
                    
                    auto f_ext = EL_solver.assemble_global_force_vector(ptcls, grid_vars, 
                                                                        node_to_dof_x, node_to_dof_y);
                    std::cout << "  Forcing vector assembled" << std::endl;
                    
                    // TODO: Solve linear system K * u = f
                    // TODO: Update particle displacements
                    
                } // end elasticity inner loop
            }
            
            // TODO: phase field update             
        }
    }
    return 0;
}

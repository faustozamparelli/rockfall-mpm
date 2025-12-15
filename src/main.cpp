#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <algorithm>
#include <json.hpp>
#include <particles.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include "mpm_data.h"
#include "ElasticityAssembler.h"
#include "LinearSolver.h"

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

    std::vector<double> res_u;

    // Time stepping
    for (int time_it = 0; time_it < N_time_it; ++time_it) {
        // clean grid variables
        for (auto& [name, values] : grid_vars) {
            std::fill(values.begin(), values.end(), 0.0);
        }

        // Create particle <-> grid connectivity
        ptcls.init_particle_mesh ();

        ElasticityAssembler EL_assembler;
        LinearSolver linear_solver;

        // compute B-matrices for all particles
        auto B_matrices = EL_assembler.compute_B_matrices(ptcls, grid_vars, Ngrid_nodes);
        
        // Compute DOF mapping once for both stiffness matrix and force vector
        auto [node_to_dof_x, node_to_dof_y, num_active] = EL_assembler.compute_dof_mapping(ptcls);
        
        // compute constitutive matrices for all particles      
        auto D_matrices = EL_assembler.compute_constitutive_matrices(ptcls, is_plane_stress);

        
        // Phase field outer loop
        int max_ext_it = is_phase_field ? N_ext_it : 1;
        for (int ext_it = 0; ext_it < max_ext_it; ++ext_it) {
            
            if (is_phase_field) {
                // TODO: phase-field iterations
            } else {
                // Set phase field to 1.0 for all particles (no damage)
                ptcls.dprops["ph_field_p"] = std::vector<double>(ptcls.num_particles, 1.0);
            }
            
            // Elasticity inner loop
            if (is_elasticity) {
                // Assemble external force vector
                auto f_ext = EL_assembler.assemble_global_force_vector(ptcls, grid_vars, 
                                                                    node_to_dof_x, node_to_dof_y);
                
                // Initialize internal forces to zero for first iteration
                Eigen::VectorXd f_int = Eigen::VectorXd::Zero(f_ext.size());
                
                for (int int_it = 0; int_it < N_int_it; ++int_it) {
                    std::cout << "Inner iteration " << int_it + 1 << "/" << N_int_it << std::endl;
                    
                    // Assemble stiffness matrix
                    auto K_global = EL_assembler.assemble_global_stiffness_matrix(ptcls, B_matrices, D_matrices, 
                                                                                node_to_dof_x, node_to_dof_y, num_active);
                    
                    // Compute residual: res_u = f_ext - f_int
                    Eigen::VectorXd res_u = f_ext - f_int;
                   
                    // Solve linear system K * du = res_u
                    Eigen::VectorXd du = linear_solver.solve(K_global, res_u,"Elasticity Problem");
                    int pippo{1};
                    
                    
                    
                    // TODO: Update particle displacements
                    
                } // end elasticity inner loop
            }
            
            // TODO: phase field update             
        }
    }
    return 0;
}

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

        // compute B-matrices for all particles (stored in ptcls.dprops)
        EL_solver.compute_B_matrices(ptcls, grid_vars, Ngrid_nodes);
    }
    return 0;
}
      
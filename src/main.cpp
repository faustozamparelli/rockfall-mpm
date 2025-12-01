#include <iostream>
#include <fstream>
#include <json.hpp>
#include <particles.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include "mpm_data.h"
#include "PhaseFieldSolver.h"
#include "ElasticitySolver.h"

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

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
  
  /// Allow the class to be used as a function object (functor)
  void operator() (int n) {

    //update particles positions
    x[n] += ux[n];
    y[n] += uy[n];
      
    // Apply boundary conditions (inelastic bottom wall)
    y[n] = std::max (0.001, y[n]);
  } 

};

int main() {
    // Set the directory path where the simulation data is stored
    std::string dataDir = "../data/Test0_square/";
    std::string dataFile = dataDir + "DATA.json";
    
    // Load JSON file for particles
    nlohmann::json j;  // Create JSON object to hold data
    std::ifstream inbuf (dataFile);  // Open input file stream
    inbuf >> j;  // Parse JSON data from file into the object

    // Initialize grid from JSON
    quadgrid_t<std::vector<double>> grid (j["grid_properties"]);
    
    // Pass JSON to particles_t constructor
    particles_t p(j, grid);

    // Initialize mass matrix for particles (computes lumped mass matrix for MPM)
    p.build_mass ();

    // Create the callable object to be used for moving the particles
    // This stepper object will update particle positions based on displacements
    stepper state (p.x, p.y, p.dprops["ux_p"], p.dprops["uy_p"]);


    // Create particle <-> grid connectivity
    p.init_particle_mesh ();

    // grid variables
    std::map<std::string, std::vector<double>> grid_vars= 
    j["grid_vars"].get<std::map<std::string, std::vector<double>>> ();

    // Set simulation parameters
    int N_time_it{1};  // Number of time steps to simulate
    int N_ext_it{1};   // Number of outer iterations for phase field solver
    int N_int_it{10};   // Number of inner iterations for displacement solver

    // Calculate material parameters from particle properties
    double E = p.dprops.at("Young_p")[0];  // Young's modulus 
    double nu = p.dprops.at("Poisson_p")[0];  // Poisson's ratio
    double lambda = E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));  // Lame parameter
    double mu = E / (2.0 * (1.0 + nu));  // Shear modulus
    
    std::cout << "Material parameters: E = " << E << ", nu = " << nu 
              << ", lambda = " << lambda << ", mu = " << mu << std::endl;

    // Initialize strain fields in particle properties if they don't exist
    if (p.dprops.find("eps_xx") == p.dprops.end()) {
        p.dprops["eps_xx"] = std::vector<double>(p.num_particles, 0.0);
        p.dprops["eps_yy"] = std::vector<double>(p.num_particles, 0.0);
        p.dprops["eps_xy"] = std::vector<double>(p.num_particles, 0.0);
    }
    
    // Initialize internal force vectors in grid variables if they don't exist
    if (grid_vars.find("f_int_x") == grid_vars.end()) {
        grid_vars["f_int_x"] = std::vector<double>(grid.num_global_nodes(), 0.0);
        grid_vars["f_int_y"] = std::vector<double>(grid.num_global_nodes(), 0.0);
    }
    
    // Initialize displacement fields in grid variables if they don't exist
    if (grid_vars.find("ux") == grid_vars.end()) {
        grid_vars["ux"] = std::vector<double>(grid.num_global_nodes(), 0.0);
        grid_vars["uy"] = std::vector<double>(grid.num_global_nodes(), 0.0);
    }
    
    // Initialize external force fields (should already exist from p2g mapping)
    if (grid_vars.find("fx") == grid_vars.end()) {
        grid_vars["fx"] = std::vector<double>(grid.num_global_nodes(), 0.0);
        grid_vars["fy"] = std::vector<double>(grid.num_global_nodes(), 0.0);
    }

    std::vector<double> res_ux;
    std::vector<double> res_uy;


    // Time stepping
    for (int time_it = 0; time_it < N_time_it; ++time_it) {
        // grid variables must be cleaned at each step
        // loop over all the name - values pairs in the map
        for (auto& [name, values] : grid_vars) {
            std::fill(values.begin(), values.end(), 0.0);
        }

        // Create elasticity solver instance with material parameters
        ElasticitySolver EL_solver(lambda, mu);
        
        // Precompute B-matrices for all particles (done once before time stepping)
        std::vector<BMatrix> B_matrices = EL_solver.precompute_B_matrices(p, grid);

        // map external forces from particles to grid
        p.p2g(grid_vars, {"Fx_p", "Fy_p"}, {"Fx_g", "Fy_g"});
        
        // Copy external forces to fx, fy for displacement solver
        grid_vars["fx"] = grid_vars["Fx_g"];
        grid_vars["fy"] = grid_vars["Fy_g"];

        //initialize the displacement residuals
        res_ux=grid_vars["Fx_g"];
        res_uy=grid_vars["Fy_g"];

        // Create phase field solver instance
        PhaseFieldSolver PF_solver;

        // Outer for loop - phase field iterative solver
        for (int ext_it=0; ext_it<N_ext_it; ++ext_it){
          // Transfer particle volumes to grid as phase field forcing term (Particle-to-Grid)
          p.p2g(grid_vars, {"V_p"}, {"Fphi_g"});

          // Phase field matrix assembly - returns reduced matrix and active node list
          auto [K_matrix, active_nodes] = PF_solver.assemble_matrix(p, grid);
          
          // Create reduced RHS vector from active nodes only
          Eigen::VectorXd b(active_nodes.size());
          for (idx_t i = 0; i < active_nodes.size(); ++i) {
              b[i] = grid_vars["Fphi_g"][active_nodes[i]];
          }
          
          // Solve the phase field linear system K * phi = b
          Eigen::VectorXd phi = PF_solver.solve(K_matrix, b);
          
           // Copy solution to grid variables
          for (idx_t i = 0; i < active_nodes.size(); ++i) {
              grid_vars["phi_g"][active_nodes[i]] = phi[i];
          }
        
          // map phase field from grid to particles
            p.g2p(grid_vars, {"phi_g"}, {"phi_p"});

            double delta_ux = 0.0;
            double delta_uy = 0.0;
            
            // inner loop - displacement iterative solver
            for (int int_it=0; int_it<N_int_it; ++int_it){                
                // Assemble stiffness matrix - returns reduced matrix and active node list
                auto [K_el, active_nodes_el] = EL_solver.assemble_matrix(p, B_matrices, grid);
                
                // For now, break after first iteration to avoid infinite loop
                // == SOLVER GOES HERE ==
                break;
            }
            
            // Transfer displacements from grid to particles (Grid-to-Particle)
            p.g2p(grid_vars, {"ux", "uy"}, {"ux_p", "uy_p"});
            
            std::cout << "Total displacement changes: delta_ux = " << delta_ux 
                      << ", delta_uy = " << delta_uy << std::endl;
          
          // TODO: Add convergence check for phase field iterations
          std::cout << "Phase field iteration " << ext_it << " completed" << std::endl;
          
          
       
         
        }

        

        
        // Update particle positions using current displacements
        // Apply the stepper function object to each particle to move them
        for (idx_t ip = 0; ip < p.num_particles; ++ip) {
            state(ip);  // Call the stepper operator() for particle ip
        }


        // Write particle data to CSV file for this time step
        const std::string ofilename = "particle";        // Base filename for particle output
        const std::string ofileext = ".csv";             // File extension for CSV format
        const std::string numfile = std::string(".") + std::to_string(time_it);  // Time step number
	
        std::ofstream outbuf (ofilename + numfile + ofileext);  
        p.print<particles_t::output_format::csv> (outbuf);
	
        outbuf.close ();
	
        // write grid data to file
        const std::string gfilename = std::string("grid.") + std::to_string(time_it) + std::string(".vts");
        grid.vtk_export (gfilename.c_str(), grid_vars);
    }
    
    return 0;
}

#include <iostream>
#include <fstream>
#include <json.hpp>
#include <particles.h>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include "mpm_data.h"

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

/// Function to assemble the phase field matrix K_{I,J} directly as Eigen sparse matrix
/// K_{I,J} = Σ_p [N_J(x_p)*N_I(x_p) + 4*l_0²*∇N_J(x_p)·∇N_I(x_p)]*Ω_p
std::pair<Eigen::SparseMatrix<double>, std::vector<idx_t>> assemble_phase_field_matrix(
    const particles_t& p, 
    const quadgrid_t<std::vector<double>>& grid) {
    
    std::vector<char> is_active(grid.num_global_nodes(), 0);
    std::vector<Eigen::Triplet<double>> triplets;
    
    // Reserve space for efficiency (estimate: 4 nodes per particle * 4 nodes = 16 entries per particle)
    triplets.reserve(p.num_particles * 16);

    // Loop over particles - mark active nodes and assemble matrix
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        
        // Get particle position and volume and l0
        double x_p = p.x[ip];                        // Particle x-coordinate
        double y_p = p.y[ip];                        // Particle y-coordinate
        double Omega_p = p.dprops.at("V_p")[ip];     // Particle volume (material volume for integration)
        double l0_p = p.dprops.at("ell0_p")[ip];     // Characteristic length scale for phase field
        
        auto icell = grid[p.ptcl_to_grd[ip]];
        
        // Mark all 4 nodes as active
        for (int inode = 0; inode < 4; ++inode) {
            is_active[icell.gt(inode)] = true;
        }
        
        // Assemble matrix entries
        for (int inode = 0; inode < 4; ++inode) {
            for (int jnode = 0; jnode < 4; ++jnode) {
                double N_I = icell.shp(x_p, y_p, inode);
                double N_J = icell.shp(x_p, y_p, jnode);
                
                // Shape function gradients at particle location
                double dNI_dx = icell.shg(x_p, y_p, 0, inode);  // ∂N_I/∂x
                double dNI_dy = icell.shg(x_p, y_p, 1, inode);  // ∂N_I/∂y
                double dNJ_dx = icell.shg(x_p, y_p, 0, jnode);  // ∂N_J/∂x
                double dNJ_dy = icell.shg(x_p, y_p, 1, jnode);  // ∂N_J/∂y
                
                double k_IJ_p = (N_J * N_I + 4.0 * l0_p * l0_p * 
                               (dNJ_dx * dNI_dx + dNJ_dy * dNI_dy)) * Omega_p;
                
                if (std::abs(k_IJ_p) > 1e-15) {
                    triplets.emplace_back(icell.gt(inode), icell.gt(jnode), k_IJ_p);
                }
            }
        }
    }
    
    // Create active node list and mapping
    std::vector<idx_t> active_nodes;
    std::vector<idx_t> global_to_active(grid.num_global_nodes(), 0);
    for (idx_t i = 0; i < grid.num_global_nodes(); ++i) {
        if (is_active[i]) {
            global_to_active[i] = active_nodes.size();
            active_nodes.push_back(i);
        }
    }
    
    // Create reduced triplets
    std::vector<Eigen::Triplet<double>> active_triplets;
    for (const auto& t : triplets) {
        active_triplets.emplace_back(global_to_active[t.row()], global_to_active[t.col()], t.value());
    }
    
    // Build reduced matrix
    idx_t n_active = active_nodes.size();
    Eigen::SparseMatrix<double> K_reduced(n_active, n_active);
    K_reduced.setFromTriplets(active_triplets.begin(), active_triplets.end());
    
    std::cout << "Active nodes: " << n_active << "/" << grid.num_global_nodes()
              << ", Matrix: " << n_active << "x" << n_active 
              << " with " << K_reduced.nonZeros() << " non-zeros" << std::endl;
    
    return {K_reduced, active_nodes};
}

/// Function to solve the phase field linear system K * phi = b
/// Returns the solution vector phi
Eigen::VectorXd solve_linear_system(
    const Eigen::SparseMatrix<double>& K_matrix,
    const Eigen::VectorXd& b_vector) {
    
    // Use SparseLU solver for direct solution
    Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
    
    // Compute LU decomposition of the matrix (factorization step)
    solver.compute(K_matrix);
    
    // Check if the decomposition succeeded
    if (solver.info() != Eigen::Success) {
        std::cerr << "ERROR: Matrix decomposition failed!" << std::endl;
        
        // Return zero vector if decomposition fails
        return Eigen::VectorXd::Zero(b_vector.size());
    }
    
    // Solve the linear system using the computed decomposition
    Eigen::VectorXd phi = solver.solve(b_vector);
    
    return phi;
}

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
    int N_time_it{2};  // Number of time steps to simulate
    int N_ext_it{2};   // Number of outer iterations for phase field solver
    int N_int_it{100};   // Number of inner iterations (currently unused)

    std::vector<double> res_ux;
    std::vector<double> res_uy;

    // Time stepping
    for (int time_it = 0; time_it < N_time_it; ++time_it) {
        // grid variables must be cleaned at each step
        // loop over all the name - values pairs in the map
        for (auto& [name, values] : grid_vars) {
            std::fill(values.begin(), values.end(), 0.0);
        }

        // map external forces from particles to grid
        p.p2g(grid_vars, {"Fx_p", "Fy_p"}, {"Fx_g", "Fy_g"});

        //initialize the displacement residuals
        res_ux=grid_vars["Fx_g"];
        res_uy=grid_vars["Fy_g"];

        // Outer for loop - phase field iterative solver
        for (int ext_it=0; ext_it<N_ext_it; ++ext_it){
          // Transfer particle volumes to grid as phase field forcing term (Particle-to-Grid)
          p.p2g(grid_vars, {"V_p"}, {"Fphi_g"});

          // Phase field matrix assembly - returns reduced matrix and active node list
          auto [K_matrix, active_nodes] = assemble_phase_field_matrix(p, grid);
          
          // Create reduced RHS vector from active nodes only
          Eigen::VectorXd b(active_nodes.size());
          for (idx_t i = 0; i < active_nodes.size(); ++i) {
              b[i] = grid_vars["Fphi_g"][active_nodes[i]];
          }
          
          // Solve the phase field linear system K * phi = b
          Eigen::VectorXd phi = solve_linear_system(K_matrix, b);
          
           // Copy solution to grid variables
          for (idx_t i = 0; i < active_nodes.size(); ++i) {
              grid_vars["phi_g"][active_nodes[i]] = phi[i];
          }
        
          // map phase field from grid to particles
             p.g2p(grid_vars, {"phi_g"}, {"phi_p"});
          
          // TODO: Add convergence check for phase field iterations
          std::cout << "Phase field iteration " << ext_it << " completed" << std::endl;
       
          double delta_ux = 0.0;
          double delta_uy = 0.0;
          for (int int_it=0; int_it<N_int_it; ++int_it){

              // Here would go the inner iterations to update displacements
              // For now, we just break after one iteration
              break;
        }

        // TODO: Solve displacement equation on the grid
        // This section will implement the mechanical equilibrium equations for MPM
        // Will involve assembling stiffness matrices and solving for nodal displacements

        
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

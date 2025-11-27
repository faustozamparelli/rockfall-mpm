#include <iostream>
#include <fstream>
#include <json.hpp>
#include <particles.h>
#include "mpm_data.h"

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

/// This class captures references to particle  positions and 
/// displacements and overloads the call operator to allow use
/// in STL algorithms in particular the std::for_each method 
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
  
  /// overload of the call operator to apply motion to the n-th particle
  void operator() (int n) {

    //update particles positions
    x[n] += ux[n];
    y[n] += uy[n];
      
    // Apply boundary conditions (inelastic bottom wall)
    y[n] = std::max (0.001, y[n]);
  } 

};

/// Function to assemble the phase field matrix K_{I,J}
/// K_{I,J} = Σ_p [N_J(x_p)*N_I(x_p) + 4*l_0²*∇N_J(x_p)·∇N_I(x_p)]*Ω_p
std::vector<double> assemble_phase_field_matrix(
    const particles_t& p, 
    const quadgrid_t<std::vector<double>>& grid) {
    
    idx_t nnodes = grid.num_global_nodes();
    std::vector<double> K_IJ(nnodes * nnodes, 0.0);

    // Loop over all particles
    for (idx_t ip = 0; ip < p.num_particles; ++ip) {
        
        // Get particle position and volume and l0
        double x_p = p.x[ip];
        double y_p = p.y[ip];
        double Omega_p = p.dprops.at("V_p")[ip];  // Particle volume
        double l0_p = p.dprops.at("ell0_p")[ip];
        
        // Get the cell containing this particle (already computed)
        idx_t cell_id = p.ptcl_to_grd[ip];
        auto icell = grid[cell_id];  // Direct access using cell ID
        
        // Loop over all node pairs (I, J) in this cell
        for (int inode = 0; inode < 4; ++inode) {      // Node I
            for (int jnode = 0; jnode < 4; ++jnode) {  // Node J
                
                // Shape functions at particle location
                double N_I = icell.shp(x_p, y_p, inode);
                double N_J = icell.shp(x_p, y_p, jnode);
                
                // Shape function gradients at particle location
                double dNI_dx = icell.shg(x_p, y_p, 0, inode);  // ∂N_I/∂x
                double dNI_dy = icell.shg(x_p, y_p, 1, inode);  // ∂N_I/∂y
                double dNJ_dx = icell.shg(x_p, y_p, 0, jnode);  // ∂N_J/∂x
                double dNJ_dy = icell.shg(x_p, y_p, 1, jnode);  // ∂N_J/∂y
                
                // Gradient dot product: ∇N_J · ∇N_I
                double grad_dot_grad = dNJ_dx * dNI_dx + dNJ_dy * dNI_dy;
                
                // K_{I,J} contribution from particle p
                double k_IJ_p = (N_J * N_I + 4.0 * l0_p * l0_p * grad_dot_grad) * Omega_p;
                
                // Global node indices
                idx_t global_I = icell.gt(inode);
                idx_t global_J = icell.gt(jnode);
                
                // Add to global matrix (row-major storage)
                K_IJ[global_I * nnodes + global_J] += k_IJ_p;
            }
        }
    }
    
    return K_IJ;
}

int main() {
    std::string dataDir = "../data/Test0_square/";
    std::string dataFile = dataDir + "DATA.json";
    
    // Load JSON file for particles
    nlohmann::json j;
    std::ifstream inbuf (dataFile);
    inbuf >> j;

    // Initialize grid from JSON
    quadgrid_t<std::vector<double>> grid (j["grid_properties"]);
    
    // Pass JSON to particles_t constructor
    particles_t p(j, grid);

    // initialize mass matrix
    p.build_mass ();

    // Create the callable object to be used for moving the particles
    stepper state (p.x, p.y, p.dprops["ux_p"], p.dprops["uy_p"]);


    // Create particle <-> grid connectivity
    p.init_particle_mesh ();

    // grid variables
    std::map<std::string, std::vector<double>> grid_vars= 
    j["grid_vars"].get<std::map<std::string, std::vector<double>>> ();

    int N_time_it{100};
    int N_ext_it{100};
    int N_int_it{100};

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

        //outer for loop - phase field
        for (int ext_it=0; ext_it<N_ext_it; ++ext_it){
          // phase field forcing term 
          p.p2g(grid_vars, {"V_p"}, {"Fc_g"});

          //phase field matrix assembly
          std::vector<double> K_matrix = assemble_phase_field_matrix(p, grid);
                  

          
        }

       

        //solve displacement equation on the grid

        
      


        // write particle data to file
        const std::string ofilename = "particle";
        const std::string ofileext = ".csv";
        const std::string numfile = std::string(".") + std::to_string(time_it);
	
        std::ofstream outbuf (ofilename + numfile + ofileext);  
        p.print<particles_t::output_format::csv> (outbuf);
	
        outbuf.close ();
	
        // write grid data to file
        const std::string gfilename = std::string("grid.") + std::to_string(time_it) + std::string(".vts");
        grid.vtk_export (gfilename.c_str(), grid_vars);
    }
    
    return 0;
}

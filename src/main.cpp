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
    stepper state (p.x, p.y, p.dprops["uxp"], p.dprops["uyp"]);


    // Create particle <-> grid connectivity
    p.init_particle_mesh ();

    // grid variables
    std::map<std::string, std::vector<double>> grid_vars= 
    j["grid_vars"].get<std::map<std::string, std::vector<double>>> ();

    // Time stepping
    for (int it = 0; it < 1000; ++it) {
        // grid variables must be cleaned at each step
        std::fill(grid_vars["ux"].begin (), grid_vars["ux"].end (), 0.0);
        std::fill(grid_vars["uy"].begin (), grid_vars["uy"].end (), 0.0);

        //solve displacement equation on the grid

        // G2P: interpolate displacement at particle position
        p.g2p (grid_vars, {"ux", "uy"}, {"uxp", "uyp"});
    }
    
    return 0;
}

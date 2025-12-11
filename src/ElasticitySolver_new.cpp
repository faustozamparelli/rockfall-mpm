#include "ElasticitySolver_new.h"
#include <iostream>
#include <cmath>


// ElasticitySolver constructor
ElasticitySolver_new::ElasticitySolver_new(){
}

// Function to precompute B-matrices for all particles
void ElasticitySolver_new::compute_B_matrices(
    particles_t& p, 
    const std::map<std::string, std::vector<double>>& grid_vars, const double Nnodes) {

    //vector to hold B-matrix for each particle
    std::vector<BMatrix> B_matrices(p.num_particles);

    for (idx_t ip=0; ip<p.num_particles;++ip){
        p.dprops["dN0_dx_p"] = std::vector<double>(p.num_particles, 0.0);
        p.dprops["dN0_dy_p"] = std::vector<double>(p.num_particles, 0.0);
        p.dprops["dN1_dx_p"] = std::vector<double>(p.num_particles, 0.0);
        p.dprops["dN1_dy_p"] = std::vector<double>(p.num_particles, 0.0);
        p.dprops["dN2_dx_p"] = std::vector<double>(p.num_particles, 0.0);
        p.dprops["dN2_dy_p"] = std::vector<double>(p.num_particles, 0.0);
        p.dprops["dN3_dx_p"] = std::vector<double>(p.num_particles, 0.0);
        p.dprops["dN3_dy_p"] = std::vector<double>(p.num_particles, 0.0);
        // get the cell in which the particle lies
        auto icell = p.grid[p.ptcl_to_grd[ip]];
        
        // Create 4 vectors for the 4 nodes of the cell
        std::vector<double> node0_vec(Nnodes, 0.0);
        std::vector<double> node1_vec(Nnodes, 0.0);
        std::vector<double> node2_vec(Nnodes, 0.0);
        std::vector<double> node3_vec(Nnodes, 0.0);
        
        // Set 1 at the global indices of the 4 nodes of this cell
        node0_vec[icell.gt(0)] = 1.0;  
        node1_vec[icell.gt(1)] = 1.0;  
        node2_vec[icell.gt(2)] = 1.0; 
        node3_vec[icell.gt(3)] = 1.0;  

        // Temporary grid_vars map to hold shape function vectors
        std::map<std::string, std::vector<double>> temp_grid_vars=grid_vars;
        temp_grid_vars["N0"] = node0_vec;
        temp_grid_vars["N1"] = node1_vec;
        temp_grid_vars["N2"] = node2_vec;
        temp_grid_vars["N3"] = node3_vec;
        
        p.g2pd(temp_grid_vars, {"N0"}, {"dN0_dx_p"}, {"dN0_dy_p"});
        p.g2pd(temp_grid_vars, {"N1"}, {"dN1_dx_p"}, {"dN1_dy_p"});
        p.g2pd(temp_grid_vars, {"N2"}, {"dN2_dx_p"}, {"dN2_dy_p"});
        p.g2pd(temp_grid_vars, {"N3"}, {"dN3_dx_p"}, {"dN3_dy_p"});   
        
    }
    
// TODO: build and store B-matrices in p.dprops. 
// I still have to understand how to do it in a smart way!
}



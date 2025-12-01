#pragma once

#include <Eigen/Dense>     
#include <Eigen/Sparse>     
#include <particles.h>     
#include "mpm_data.h"      
#include <vector>           
#include <map>
#include <tuple>

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

// Structure to store strain-displacement B-matrix for a single particle in 2D
//The B-matrix relates nodal displacements to particle strains: {ε} = [B]{u}
struct BMatrix {
    // B-matrix components [strain][node][dof]
    // Size: [3][4][2] = 3 strain components × 4 nodes × 2 DOF per node
    double B[3][4][2];
    
    // Constructor
    BMatrix();
};


class ElasticitySolver {
private:
    // Material parameters (Lamé constants for linear elasticity)
    double lambda_;  // First Lamé parameter: λ = Eν/[(1+ν)(1-2ν)]
    double mu_;      // Second Lamé parameter (shear modulus): μ = E/[2(1+ν)]

public:
    // Constructor
    ElasticitySolver(double lambda, double mu);
    
    // Destructor
    ~ElasticitySolver() = default;
    
    // Precomputes strain-displacement B-matrices for all particles
    // For each particle at position (x_p, y_p), computes B-matrix relating
    std::vector<BMatrix> precompute_B_matrices(const particles_t& p, 
                                             const quadgrid_t<std::vector<double>>& grid);
    
    // Computes particle strains from grid nodal displacements using B-matrices
    // For each particle, computes strain tensor: {ε}_p = [B]_p {u}_nodes
    void compute_strains_from_displacements(particles_t& p, const std::vector<BMatrix>& B_matrices,
                                          const quadgrid_t<std::vector<double>>& grid,
                                          const std::map<std::string, std::vector<double>>& grid_vars);
    
    // Computes principal strains and their directions for 2D strain tensor
    // Solves eigenvalue problem for 2D strain tensor to find eigenvalues and eigenvectors
    std::tuple<double, double, double, double> 
    compute_principal_strains_2D(double eps_xx, double eps_yy, double eps_xy);
    
    // Decomposes stress into positive (tensile) and negative (compressive) parts
    std::tuple<double, double, double, double, double, double> 
    compute_stress_split_2D(double eps_xx, double eps_yy, double eps_xy);
    
    // Applies damage degradation to stress: σ = g(φ)σ⁺ + σ⁻ 
    // where g(φ) = (1-φ)² is degradation function
    std::tuple<double, double, double> 
    compute_degraded_stress_2D(double eps_xx, double eps_yy, double eps_xy, double k);
    
    // Computes constitutive matrix D = ∂σ/∂ε using numerical differentiation
    Eigen::Matrix3d compute_constitutive_matrix_2D(double eps_xx, double eps_yy, double eps_xy, double k);
    
    // Assembles nodal internal forces: {F_int}_node = Σ_p [B]ᵀ_p {σ}_p V_p
    void compute_internal_forces(particles_t& p, const std::vector<BMatrix>& B_matrices,
                               const quadgrid_t<std::vector<double>>& grid,
                               std::map<std::string, std::vector<double>>& grid_vars);
    
    // Computes: K^u_{IJ,ij} = Σ_p ([B]_p^T [D]_p [B]_p)_{IJ,ij} V_p
    // Returns reduced matrix for active nodes only and list of active node indices
    std::pair<Eigen::SparseMatrix<double>, std::vector<idx_t>> assemble_matrix(const particles_t& p, const std::vector<BMatrix>& B_matrices,
                                               const quadgrid_t<std::vector<double>>& grid);
    
    // Complete Newton-Raphson displacement solver
    // Returns true if converged, false if maximum iterations reached
    bool solve_displacement_step(particles_t& p, const std::vector<BMatrix>& B_matrices,
                               const quadgrid_t<std::vector<double>>& grid,
                               std::map<std::string, std::vector<double>>& grid_vars,
                               int max_iterations = 10, double tolerance = 1e-6);
    
    // Checks convergence based on displacement increments
    bool check_convergence(const Eigen::VectorXd& delta_u, double tolerance = 1e-6);
    
   //=================================================================================
    // UTILITY FUNCTIONS
    // Macaulay bracket function ⟨x⟩ = max(0,x) for positive part extraction
    static inline double macaulay_bracket(double x) { 
        return std::max(0.0, x); 
    }
};

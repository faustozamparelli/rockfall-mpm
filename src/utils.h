#ifndef UTILS_H
#define UTILS_H

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <particles.h>
#include "BoundaryTracker.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

struct LoadPathPoint {
    int step;
    double vertical_displacement;
    double applied_load;
};

// Function to export simulation results for visualization
void export_data(const particles_t& ptcls, 
                const std::map<std::string, std::vector<double>>& grid_vars,
                const std::string& dataDir, 
                int time, 
                const std::string& label = "",
                const std::vector<std::string>& particle_fields = {},
                const std::string& particle_export_format = "csv",
                const std::vector<std::string>& grid_fields = {},
                bool export_grid = true);

// Export only particles where field_values[ip] > threshold (e.g. damage = 1 - ph_field)
void export_threshold_vtp(const particles_t& ptcls,
                          const std::vector<double>& field_values,
                          const std::string& field_name,
                          double threshold,
                          const std::string& dataDir,
                          int time,
                          const std::string& label = "time");

// Export boundary edges (line cells) with edge length and normal for ParaView
void export_boundary_vtp(const particles_t& ptcls,
                         const std::vector<BoundaryEdge>& boundary_edges,
                         const std::vector<std::array<double, 2>>& normals_per_particle,
                         const std::string& dataDir,
                         int time,
                         const std::string& label = "time");

// Stepper class for updating particle positions
class stepper {
private:
    std::vector<double> &x;
    std::vector<double> &y;
    std::vector<double> &ux;
    std::vector<double> &uy;
  
public:
    stepper(std::vector<double> &x_, std::vector<double> &y_,
            std::vector<double> &ux_, std::vector<double> &uy_);
    
    /// Allow the class to be used as a function object
    void operator()(int n);
};

// Functions to export Eigen matrices and vectors to CSV format
template<typename Derived>
void exportEigenToCSV(const Eigen::MatrixBase<Derived>& matrix, 
                      const std::string& filename);

// Overload for sparse matrices (exports in COO format: row, col, value)
template<typename Scalar>
void exportEigenToCSV(const Eigen::SparseMatrix<Scalar>& matrix, 
                      const std::string& filename);

// Append one point to load path diagram history
void load_path_diagram(std::vector<LoadPathPoint>& history,
                       int step,
                       double vertical_displacement,
                       double applied_load);

// Build one load path point from current state
LoadPathPoint build_load_path_point(const particles_t& ptcls,
                                    const Eigen::VectorXd& f_ext,
                                    idx_t ndofs_x,
                                    idx_t ndofs_y,
                                    int step);

// Export load path diagram history to CSV
void export_load_path_diagram(const std::vector<LoadPathPoint>& history,
                              const std::string& filename);

// Import load path diagram history from CSV if file exists
std::vector<LoadPathPoint> import_load_path_diagram(const std::string& filename);

#endif // UTILS_H

#include "utils.h"

// Function to export simulation results for visualization
void export_data(const particles_t& ptcls, 
                const std::map<std::string, std::vector<double>>& grid_vars,
                const std::string& dataDir, 
                int time, 
                const std::string& label) {
    
    std::string time_label = label.empty() ? std::to_string(time) : label + "_" + std::to_string(time);
    
    // Export particle data to CSV
    std::string filename = dataDir + "particles_" + time_label + ".csv";
    std::ofstream outfile(filename);
    ptcls.print<particles_t::output_format::csv>(outfile);
    outfile.close();
    std::cout << "Exported particle data to " << filename << std::endl;
    
    // Export grid data to VTS
    std::string grid_filename = dataDir + "grid_" + time_label + ".vts";
    ptcls.grid.vtk_export(grid_filename.c_str(), grid_vars);
    std::cout << "Exported grid data to " << grid_filename << std::endl;
}

// Stepper class implementation
stepper::stepper(std::vector<double> &x_, std::vector<double> &y_,
                 std::vector<double> &ux_, std::vector<double> &uy_)
    : x(x_), y(y_), ux(ux_), uy(uy_) {}

void stepper::operator()(int n) {
    // Update particle positions
    x[n] += ux[n];
    y[n] += uy[n];
    
}

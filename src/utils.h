#ifndef UTILS_H
#define UTILS_H

#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <map>
#include <particles.h>

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

// Function to export simulation results for visualization
void export_data(const particles_t& ptcls, 
                const std::map<std::string, std::vector<double>>& grid_vars,
                const std::string& dataDir, 
                int time, 
                const std::string& label = "");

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

#endif // UTILS_H

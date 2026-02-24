#include "utils.h"
#include <iomanip>

// Function to export simulation results for visualization
void export_data(const particles_t& ptcls, 
                const std::map<std::string, std::vector<double>>& grid_vars,
                const std::string& dataDir, 
                int time, 
                const std::string& label,
                const std::vector<std::string>& particle_fields,
                const std::string& particle_export_format) {
    
    std::string time_label = label.empty() ? std::to_string(time) : label + "_" + std::to_string(time);
    
    // Build selected particle field list
    std::vector<std::string> valid_fields;
    if (particle_fields.empty()) {
        valid_fields = {"x", "y", "z"};
        for (const auto& [name, values] : ptcls.dprops) {
            valid_fields.push_back(name);
        }
        for (const auto& [name, values] : ptcls.iprops) {
            valid_fields.push_back(name);
        }
    } else {
        valid_fields.reserve(particle_fields.size());

        for (const auto& field : particle_fields) {
            if (field == "x" || field == "y" ||
                ptcls.dprops.find(field) != ptcls.dprops.end() ||
                ptcls.iprops.find(field) != ptcls.iprops.end()) {
                valid_fields.push_back(field);
            } else {
                std::cerr << "Warning: particle field '" << field << "' not found, skipping export." << std::endl;
            }
        }
    }

    if (std::find(valid_fields.begin(), valid_fields.end(), "z") == valid_fields.end()) {
        valid_fields.push_back("z");
    }

    auto particle_value = [&](const std::string& field, idx_t ip) -> double {
        if (field == "x") {
            return ptcls.x[ip];
        }
        if (field == "y") {
            return ptcls.y[ip];
        }
        if (field == "z") {
            return 0.0;
        }
        if (auto it = ptcls.dprops.find(field); it != ptcls.dprops.end()) {
            return it->second[ip];
        }
        if (auto it = ptcls.iprops.find(field); it != ptcls.iprops.end()) {
            return static_cast<double>(it->second[ip]);
        }
        return 0.0;
    };

    // Export particle data
    std::string filename;
    if (particle_export_format == "vtp") {
        filename = dataDir + "particles_" + time_label + ".vtp";
        std::ofstream outfile(filename);

        outfile << "<?xml version=\"1.0\"?>\n";
        outfile << "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
        outfile << "  <PolyData>\n";
        outfile << "    <Piece NumberOfPoints=\"" << ptcls.num_particles
                << "\" NumberOfVerts=\"" << ptcls.num_particles
                << "\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n";

        outfile << "      <PointData>\n";
        for (const auto& field : valid_fields) {
            outfile << "        <DataArray type=\"Float64\" Name=\"" << field << "\" format=\"ascii\">\n";
            for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                outfile << particle_value(field, ip);
                if (ip + 1 < ptcls.num_particles) {
                    outfile << " ";
                }
            }
            outfile << "\n        </DataArray>\n";
        }
        outfile << "      </PointData>\n";

        outfile << "      <Points>\n";
        outfile << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
            outfile << ptcls.x[ip] << " " << ptcls.y[ip] << " 0";
            if (ip + 1 < ptcls.num_particles) {
                outfile << " ";
            }
        }
        outfile << "\n        </DataArray>\n";
        outfile << "      </Points>\n";

        outfile << "      <Verts>\n";
        outfile << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
            outfile << ip;
            if (ip + 1 < ptcls.num_particles) {
                outfile << " ";
            }
        }
        outfile << "\n        </DataArray>\n";

        outfile << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
            outfile << (ip + 1);
            if (ip + 1 < ptcls.num_particles) {
                outfile << " ";
            }
        }
        outfile << "\n        </DataArray>\n";
        outfile << "      </Verts>\n";

        outfile << "    </Piece>\n";
        outfile << "  </PolyData>\n";
        outfile << "</VTKFile>\n";
        outfile.close();
    } else {
        filename = dataDir + "particles_" + time_label + ".csv";
        std::ofstream outfile(filename);
        if (valid_fields.empty()) {
            ptcls.print<particles_t::output_format::csv>(outfile);
        } else {
            for (size_t i = 0; i < valid_fields.size(); ++i) {
                outfile << valid_fields[i];
                if (i + 1 < valid_fields.size()) {
                    outfile << ",";
                }
            }
            outfile << "\n";

            for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                for (size_t i = 0; i < valid_fields.size(); ++i) {
                    const auto& field = valid_fields[i];
                    outfile << particle_value(field, ip);

                    if (i + 1 < valid_fields.size()) {
                        outfile << ",";
                    }
                }
                outfile << "\n";
            }
        }
        outfile.close();
    }
    std::cout << "Exported particle data (" << particle_export_format << ") to " << filename << std::endl;
    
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

// Template implementation for exporting Eigen dense matrices/vectors to CSV format
template<typename Derived>
void exportEigenToCSV(const Eigen::MatrixBase<Derived>& matrix, 
                      const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open file " << filename << " for writing." << std::endl;
        return;
    }
    
    file << std::setprecision(16);
    
    // Export as CSV: each row on a line, values separated by commas
    for (int i = 0; i < matrix.rows(); ++i) {
        for (int j = 0; j < matrix.cols(); ++j) {
            file << matrix(i, j);
            if (j < matrix.cols() - 1) file << ",";
        }
        file << "\n";
    }
    
    file.close();
    std::cout << "Exported matrix (" << matrix.rows() << "x" << matrix.cols() 
              << ") to " << filename << std::endl;
}

// Explicit template instantiations for common types
template void exportEigenToCSV(const Eigen::MatrixBase<Eigen::MatrixXd>&, const std::string&);
template void exportEigenToCSV(const Eigen::MatrixBase<Eigen::VectorXd>&, const std::string&);

// Template implementation for exporting Eigen sparse matrices to CSV format (COO format)
template<typename Scalar>
void exportEigenToCSV(const Eigen::SparseMatrix<Scalar>& matrix, 
                      const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open file " << filename << " for writing." << std::endl;
        return;
    }
    
    file << std::setprecision(16);
    
    // Export sparse matrix in COO (coordinate) format: row, col, value
    // First line: rows, cols, nnz
    file << matrix.rows() << "," << matrix.cols() << "," << matrix.nonZeros() << "\n";
    
    // Subsequent lines: row (1-based), col (1-based), value
    for (int k = 0; k < matrix.outerSize(); ++k) {
        for (typename Eigen::SparseMatrix<Scalar>::InnerIterator it(matrix, k); it; ++it) {
            file << (it.row() + 1) << "," << (it.col() + 1) << "," << it.value() << "\n";
        }
    }
    
    file.close();
    std::cout << "Exported sparse matrix (" << matrix.rows() << "x" << matrix.cols() 
              << ", " << matrix.nonZeros() << " nnz) to " << filename << std::endl;
}

// Explicit instantiations for sparse matrices
template void exportEigenToCSV(const Eigen::SparseMatrix<double>&, const std::string&);

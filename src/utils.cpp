#include "utils.h"
#include <iomanip>
#include <numeric>
#include <sstream>
#include <cstdint>
#include <cstring>
#include <zlib.h>
#include <cctype>

namespace {

std::string base64_encode(const unsigned char* data, size_t len) {
    static const char kEncodeTable[] =
        "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

    std::string out;
    out.reserve(((len + 2) / 3) * 4);

    size_t i = 0;
    while (i + 3 <= len) {
        const uint32_t triple = (static_cast<uint32_t>(data[i]) << 16) |
                                (static_cast<uint32_t>(data[i + 1]) << 8) |
                                static_cast<uint32_t>(data[i + 2]);
        out.push_back(kEncodeTable[(triple >> 18) & 0x3F]);
        out.push_back(kEncodeTable[(triple >> 12) & 0x3F]);
        out.push_back(kEncodeTable[(triple >> 6) & 0x3F]);
        out.push_back(kEncodeTable[triple & 0x3F]);
        i += 3;
    }

    const size_t rem = len - i;
    if (rem == 1) {
        const uint32_t triple = static_cast<uint32_t>(data[i]) << 16;
        out.push_back(kEncodeTable[(triple >> 18) & 0x3F]);
        out.push_back(kEncodeTable[(triple >> 12) & 0x3F]);
        out.push_back('=');
        out.push_back('=');
    } else if (rem == 2) {
        const uint32_t triple = (static_cast<uint32_t>(data[i]) << 16) |
                                (static_cast<uint32_t>(data[i + 1]) << 8);
        out.push_back(kEncodeTable[(triple >> 18) & 0x3F]);
        out.push_back(kEncodeTable[(triple >> 12) & 0x3F]);
        out.push_back(kEncodeTable[(triple >> 6) & 0x3F]);
        out.push_back('=');
    }

    return out;
}

template <typename T>
std::string vtk_binary_payload(const std::vector<T>& values) {
    const uint32_t byte_count = static_cast<uint32_t>(values.size() * sizeof(T));
    std::string raw;
    raw.resize(sizeof(uint32_t) + byte_count);

    std::memcpy(raw.data(), &byte_count, sizeof(uint32_t));
    if (byte_count > 0) {
        std::memcpy(raw.data() + sizeof(uint32_t),
                    reinterpret_cast<const char*>(values.data()),
                    byte_count);
    }

    return base64_encode(reinterpret_cast<const unsigned char*>(raw.data()), raw.size());
}

template <typename T>
std::string vtk_binary_payload_compressed(const std::vector<T>& values) {
    const uint32_t byte_count = static_cast<uint32_t>(values.size() * sizeof(T));
    if (byte_count == 0) {
        return vtk_binary_payload(values);
    }

    const uint32_t block_size = 32768;
    const uint32_t num_blocks = (byte_count + block_size - 1) / block_size;
    const uint32_t last_block_size = byte_count - block_size * (num_blocks - 1);

    const unsigned char* src = reinterpret_cast<const unsigned char*>(values.data());
    std::vector<uint32_t> compressed_sizes;
    compressed_sizes.reserve(num_blocks);

    std::string compressed_data;
    compressed_data.reserve(byte_count);

    size_t offset = 0;
    for (uint32_t block = 0; block < num_blocks; ++block) {
        const uint32_t current_block_size = (block + 1 < num_blocks) ? block_size : last_block_size;
        uLongf dst_bound = compressBound(current_block_size);
        std::vector<unsigned char> compressed_block(dst_bound);

        const int z_status = compress2(compressed_block.data(),
                                       &dst_bound,
                                       src + offset,
                                       current_block_size,
                                       Z_BEST_SPEED);
        if (z_status != Z_OK) {
            return vtk_binary_payload(values);
        }

        compressed_sizes.push_back(static_cast<uint32_t>(dst_bound));
        compressed_data.append(reinterpret_cast<const char*>(compressed_block.data()), dst_bound);
        offset += current_block_size;
    }

    std::string raw;
    raw.resize((3 + num_blocks) * sizeof(uint32_t));

    size_t pos = 0;
    std::memcpy(raw.data() + pos, &num_blocks, sizeof(uint32_t));
    pos += sizeof(uint32_t);
    std::memcpy(raw.data() + pos, &block_size, sizeof(uint32_t));
    pos += sizeof(uint32_t);
    std::memcpy(raw.data() + pos, &last_block_size, sizeof(uint32_t));
    pos += sizeof(uint32_t);
    for (uint32_t s : compressed_sizes) {
        std::memcpy(raw.data() + pos, &s, sizeof(uint32_t));
        pos += sizeof(uint32_t);
    }

    raw += compressed_data;
    return base64_encode(reinterpret_cast<const unsigned char*>(raw.data()), raw.size());
}

std::string normalize_vtp_binary_mode(std::string mode) {
    std::transform(mode.begin(), mode.end(), mode.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });

    for (char& c : mode) {
        if (std::isspace(static_cast<unsigned char>(c)) || c == '-') {
            c = '_';
        }
    }

    if (mode == "binarycompressed") {
        return "binary_compressed";
    }
    return mode;
}

}

// Function to export simulation results for visualization
void export_data(const particles_t& ptcls, 
                const std::map<std::string, std::vector<double>>& grid_vars,
                const std::string& dataDir, 
                int time, 
                const std::string& label,
                const std::vector<std::string>& particle_fields,
                const std::string& particle_export_format,
                const std::string& vtp_binary_mode) {
    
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

    std::vector<std::string> vtp_point_data_fields;
    vtp_point_data_fields.reserve(valid_fields.size());
    for (const auto& field : valid_fields) {
        if (field != "x" && field != "y" && field != "z") {
            vtp_point_data_fields.push_back(field);
        }
    }

    const std::string normalized_vtp_mode = normalize_vtp_binary_mode(vtp_binary_mode);
    const bool compress_vtp_binary = (normalized_vtp_mode == "binary_compressed");

    if (particle_export_format == "vtp" &&
        normalized_vtp_mode != "binary" &&
        normalized_vtp_mode != "binary_compressed") {
        std::cerr << "Warning: unknown vtp_binary_mode='" << vtp_binary_mode
                  << "'. Falling back to 'binary'." << std::endl;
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
        outfile << "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\" header_type=\"UInt32\"";
        if (compress_vtp_binary) {
            outfile << " compressor=\"vtkZLibDataCompressor\"";
        }
        outfile << ">\n";
        outfile << "  <PolyData>\n";
        outfile << "    <Piece NumberOfPoints=\"" << ptcls.num_particles
                << "\" NumberOfVerts=\"" << ptcls.num_particles
                << "\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n";

        outfile << "      <PointData>\n";
        for (const auto& field : vtp_point_data_fields) {
            std::vector<double> values(ptcls.num_particles, 0.0);
            for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
                values[ip] = particle_value(field, ip);
            }
            outfile << "        <DataArray type=\"Float64\" Name=\"" << field << "\" format=\"binary\">"
                    << (compress_vtp_binary ? vtk_binary_payload_compressed(values)
                                            : vtk_binary_payload(values))
                    << "</DataArray>\n";
        }
        outfile << "      </PointData>\n";

        outfile << "      <Points>\n";
        std::vector<double> points;
        points.reserve(ptcls.num_particles * 3);
        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
            points.push_back(ptcls.x[ip]);
            points.push_back(ptcls.y[ip]);
            points.push_back(0.0);
        }
        outfile << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"binary\">"
            << (compress_vtp_binary ? vtk_binary_payload_compressed(points)
                        : vtk_binary_payload(points))
                << "</DataArray>\n";
        outfile << "      </Points>\n";

        outfile << "      <Verts>\n";
        std::vector<int64_t> connectivity(ptcls.num_particles, 0);
        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
            connectivity[ip] = static_cast<int64_t>(ip);
        }
        outfile << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"binary\">"
                << (compress_vtp_binary ? vtk_binary_payload_compressed(connectivity)
                                        : vtk_binary_payload(connectivity))
                << "</DataArray>\n";

        std::vector<int64_t> offsets(ptcls.num_particles, 0);
        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
            offsets[ip] = static_cast<int64_t>(ip + 1);
        }
        outfile << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"binary\">"
                << (compress_vtp_binary ? vtk_binary_payload_compressed(offsets)
                                        : vtk_binary_payload(offsets))
                << "</DataArray>\n";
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

void load_path_diagram(std::vector<LoadPathPoint>& history,
                       int step,
                       double vertical_displacement,
                       double applied_load) {
    history.push_back({step, vertical_displacement, applied_load});
}

LoadPathPoint build_load_path_point(const particles_t& ptcls,
                                    const Eigen::VectorXd& f_ext,
                                    idx_t ndofs_x,
                                    idx_t ndofs_y,
                                    int step) {
    double applied_load = 0.0;
    if (ndofs_y > 0) {
        applied_load = f_ext.segment(ndofs_x, ndofs_y).sum();
    }

    double vertical_displacement = 0.0;
    idx_t loaded_particles = 0;

    if (ptcls.iprops.find("weak_bc_y") != ptcls.iprops.end()) {
        const auto& weak_bc_y = ptcls.iprops.at("weak_bc_y");
        const auto& weak_bc_y_val= ptcls.dprops.at("weak_bc_y_val");

        for (idx_t p = 0; p < ptcls.num_particles; ++p) {
            if (weak_bc_y[p] == 1 && std::abs(weak_bc_y_val[p]) > 0) {
                vertical_displacement += ptcls.dprops.at("uy_p")[p];
                ++loaded_particles;
            }
        }
    }

    if (loaded_particles > 0) {
        vertical_displacement /= static_cast<double>(loaded_particles);
    } else if (ptcls.num_particles > 0) {
        vertical_displacement = std::accumulate(ptcls.dprops.at("uy_p").begin(),
                                                ptcls.dprops.at("uy_p").end(),
                                                0.0) / static_cast<double>(ptcls.num_particles);
    }

    return {step, vertical_displacement, applied_load};
}

void export_load_path_diagram(const std::vector<LoadPathPoint>& history,
                              const std::string& filename) {
    std::ofstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open file " << filename << " for writing." << std::endl;
        return;
    }

    file << std::setprecision(16);
    file << "step,vertical_displacement_step,penalty_reaction_load_step,vertical_displacement_cumulative,penalty_reaction_load_cumulative\n";
    double cumulative_vertical_displacement = 0.0;
    double cumulative_applied_load = 0.0;
    for (const auto& point : history) {
        cumulative_vertical_displacement += point.vertical_displacement;
        cumulative_applied_load += point.applied_load;
        file << point.step << ","
             << point.vertical_displacement << ","
             << point.applied_load << ","
             << cumulative_vertical_displacement << ","
             << cumulative_applied_load << "\n";
    }

    file.close();
    std::cout << "Exported load path diagram to " << filename << std::endl;
}

std::vector<LoadPathPoint> import_load_path_diagram(const std::string& filename) {
    std::vector<LoadPathPoint> history;
    std::ifstream file(filename);
    if (!file.is_open()) {
        return history;
    }

    std::string line;
    std::getline(file, line); // skip header

    while (std::getline(file, line)) {
        if (line.empty()) {
            continue;
        }

        std::stringstream ss(line);
        std::string token;
        std::vector<std::string> cols;
        while (std::getline(ss, token, ',')) {
            cols.push_back(token);
        }

        if (cols.size() < 3) {
            continue;
        }

        try {
            LoadPathPoint point;
            point.step = std::stoi(cols[0]);
            point.vertical_displacement = std::stod(cols[1]);
            point.applied_load = std::stod(cols[2]);
            history.push_back(point);
        } catch (...) {
            continue;
        }
    }

    return history;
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

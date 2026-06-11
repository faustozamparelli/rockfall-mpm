#include "utils.h"
#include <iomanip>
#include <numeric>
#include <sstream>
#include <cstdint>
#include <cstring>
#include <zlib.h>
#include <stdexcept>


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

// Compress data with zlib and encode following the VTK spec:
// VTK expects the header and the compressed data base64-encoded SEPARATELY
// and then concatenated as two base64 strings.
//
// Header (4 x uint32_t, base64-encoded on its own):
//   [num_blocks=1][uncompressed_block_size][last_partial_block_size][compressed_block_size]
// Data (compressed bytes, base64-encoded on its own):
//   zlib-deflated raw bytes
template <typename T>
std::string vtk_binary_payload(const std::vector<T>& values) {
    const uLongf uncompressed_size = static_cast<uLongf>(values.size() * sizeof(T));

    uLongf compressed_size = compressBound(uncompressed_size);
    std::vector<uint8_t> compressed(compressed_size);

    if (compress2(compressed.data(), &compressed_size,
                  reinterpret_cast<const Bytef*>(values.data()),
                  uncompressed_size,
                  Z_BEST_COMPRESSION) != Z_OK) {
        throw std::runtime_error("zlib compression failed in vtk_binary_payload");
    }
    compressed.resize(compressed_size);

    // VTK compressed header: 4 x uint32_t — base64-encoded independently
    const uint32_t header[4] = {
        1,                                          // number of blocks
        static_cast<uint32_t>(uncompressed_size),   // uncompressed block size
        static_cast<uint32_t>(uncompressed_size),   // last partial block size (same: 1 block)
        static_cast<uint32_t>(compressed_size)      // compressed block size
    };

    // Encode header and data SEPARATELY, then concatenate — this is what VTK expects
    std::string result = base64_encode(reinterpret_cast<const uint8_t*>(header), sizeof(header));
    result            += base64_encode(compressed.data(), compressed_size);
    return result;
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
                const std::vector<std::string>& grid_fields,
                bool export_grid) {
    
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
        // compressor attribute added for zlib compression
        outfile << "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\" header_type=\"UInt32\" compressor=\"vtkZLibDataCompressor\">\n";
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
                    << vtk_binary_payload(values)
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
                << vtk_binary_payload(points)
                << "</DataArray>\n";
        outfile << "      </Points>\n";

        outfile << "      <Verts>\n";
        std::vector<int64_t> connectivity(ptcls.num_particles, 0);
        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
            connectivity[ip] = static_cast<int64_t>(ip);
        }
        outfile << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"binary\">"
                << vtk_binary_payload(connectivity)
                << "</DataArray>\n";

        std::vector<int64_t> offsets(ptcls.num_particles, 0);
        for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
            offsets[ip] = static_cast<int64_t>(ip + 1);
        }
        outfile << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"binary\">"
                << vtk_binary_payload(offsets)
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
    
    // Export grid data to VTS (only when export_grid is true)
    // empty grid_fields = geometry only; otherwise export the listed fields
    if (export_grid) {
        std::string grid_filename = dataDir + "grid_" + time_label + ".vts";
        {
            std::map<std::string, std::vector<double>> grid_vars_filtered;
            for (const auto& name : grid_fields) {
                auto it = grid_vars.find(name);
                if (it != grid_vars.end()) {
                    grid_vars_filtered[name] = it->second;
                } else {
                    std::cerr << "Warning: grid field '" << name << "' not found, skipping export." << std::endl;
                }
            }
            ptcls.grid.vtk_export(grid_filename.c_str(), grid_vars_filtered);
        }
        std::cout << "Exported grid data to " << grid_filename << std::endl;
    }
}

void export_boundary_vtp(const particles_t& ptcls,
                         const std::vector<BoundaryEdge>& boundary_edges,
                         const std::vector<std::array<double, 2>>& normals_per_particle,
                         const std::string& dataDir,
                         int time,
                         const std::string& label) {
    const std::string time_label = label.empty() ? std::to_string(time) : label + "_" + std::to_string(time);
    const std::string filename = dataDir + "boundary_" + time_label + ".vtp";

    std::ofstream outfile(filename);
    if (!outfile.is_open()) {
        std::cerr << "Warning: could not open boundary output file " << filename << std::endl;
        return;
    }

    outfile << "<?xml version=\"1.0\"?>\n";
    // compressor attribute added for zlib compression
    outfile << "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\" header_type=\"UInt32\" compressor=\"vtkZLibDataCompressor\">\n";
    outfile << "  <PolyData>\n";
    outfile << "    <Piece NumberOfPoints=\"" << ptcls.num_particles
            << "\" NumberOfVerts=\"0\" NumberOfLines=\"" << boundary_edges.size()
            << "\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n";

    std::vector<double> point_normals;
    point_normals.reserve(ptcls.num_particles * 3);
    for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
        double nx = 0.0;
        double ny = 0.0;
        if (static_cast<std::size_t>(ip) < normals_per_particle.size()) {
            nx = normals_per_particle[static_cast<std::size_t>(ip)][0];
            ny = normals_per_particle[static_cast<std::size_t>(ip)][1];
        }
        point_normals.push_back(nx);
        point_normals.push_back(ny);
        point_normals.push_back(0.0);
    }

    outfile << "      <PointData>\n";
    outfile << "        <DataArray type=\"Float64\" Name=\"boundary_normal\" NumberOfComponents=\"3\" format=\"binary\">"
            << vtk_binary_payload(point_normals)
            << "</DataArray>\n";
    outfile << "      </PointData>\n";
    outfile << "      <CellData>\n";

    std::vector<double> lengths;
    lengths.reserve(boundary_edges.size());
    for (const auto& edge : boundary_edges) {
        lengths.push_back(edge.length);
    }
    outfile << "        <DataArray type=\"Float64\" Name=\"length\" format=\"binary\">"
            << vtk_binary_payload(lengths)
            << "</DataArray>\n";

    std::vector<double> normals;
    normals.reserve(boundary_edges.size() * 3);
    for (const auto& edge : boundary_edges) {
        normals.push_back(edge.nx);
        normals.push_back(edge.ny);
        normals.push_back(0.0);
    }
    outfile << "        <DataArray type=\"Float64\" Name=\"normal\" NumberOfComponents=\"3\" format=\"binary\">"
            << vtk_binary_payload(normals)
            << "</DataArray>\n";
    outfile << "      </CellData>\n";

    outfile << "      <Points>\n";
    std::vector<double> points;
    points.reserve(ptcls.num_particles * 3);
    for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
        points.push_back(ptcls.x[ip]);
        points.push_back(ptcls.y[ip]);
        points.push_back(0.0);
    }
    outfile << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"binary\">"
            << vtk_binary_payload(points)
            << "</DataArray>\n";
    outfile << "      </Points>\n";

    outfile << "      <Lines>\n";
    std::vector<int64_t> connectivity;
    connectivity.reserve(boundary_edges.size() * 2);
    for (const auto& edge : boundary_edges) {
        connectivity.push_back(static_cast<int64_t>(edge.id0));
        connectivity.push_back(static_cast<int64_t>(edge.id1));
    }
    outfile << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"binary\">"
            << vtk_binary_payload(connectivity)
            << "</DataArray>\n";

    std::vector<int64_t> offsets;
    offsets.reserve(boundary_edges.size());
    for (std::size_t e = 0; e < boundary_edges.size(); ++e) {
        offsets.push_back(static_cast<int64_t>(2 * (e + 1)));
    }
    outfile << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"binary\">"
            << vtk_binary_payload(offsets)
            << "</DataArray>\n";
    outfile << "      </Lines>\n";

    outfile << "    </Piece>\n";
    outfile << "  </PolyData>\n";
    outfile << "</VTKFile>\n";

    outfile.close();
    std::cout << "Exported boundary data to " << filename << std::endl;
}

void export_threshold_vtp(const particles_t& ptcls,
                          const std::vector<double>& field_values,
                          const std::string& field_name,
                          double threshold,
                          const std::string& dataDir,
                          int time,
                          const std::string& label) {
    // Collect indices of particles where field_values[ip] > threshold
    std::vector<idx_t> active;
    active.reserve(ptcls.num_particles);
    for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
        if (field_values[ip] > threshold) {
            active.push_back(ip);
        }
    }

    const std::string time_label = label.empty() ? std::to_string(time) : label + "_" + std::to_string(time);
    const std::string filename = dataDir + field_name + "_" + time_label + ".vtp";
    std::ofstream outfile(filename);
    if (!outfile.is_open()) {
        std::cerr << "Warning: could not open " << filename << std::endl;
        return;
    }

    const idx_t n = static_cast<idx_t>(active.size());

    outfile << "<?xml version=\"1.0\"?>\n";
    outfile << "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\" header_type=\"UInt32\" compressor=\"vtkZLibDataCompressor\">\n";
    outfile << "  <PolyData>\n";
    outfile << "    <Piece NumberOfPoints=\"" << n
            << "\" NumberOfVerts=\"" << n
            << "\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n";

    // PointData: the thresholded scalar field
    outfile << "      <PointData>\n";
    {
        std::vector<double> vals(n);
        for (idx_t i = 0; i < n; ++i) vals[i] = field_values[active[i]];
        outfile << "        <DataArray type=\"Float64\" Name=\"" << field_name << "\" format=\"binary\">" 
                << vtk_binary_payload(vals) << "</DataArray>\n";
    }
    outfile << "      </PointData>\n";

    // Points
    outfile << "      <Points>\n";
    {
        std::vector<double> pts;
        pts.reserve(n * 3);
        for (idx_t i = 0; i < n; ++i) {
            pts.push_back(ptcls.x[active[i]]);
            pts.push_back(ptcls.y[active[i]]);
            pts.push_back(0.0);
        }
        outfile << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"binary\">" 
                << vtk_binary_payload(pts) << "</DataArray>\n";
    }
    outfile << "      </Points>\n";

    // Verts
    outfile << "      <Verts>\n";
    {
        std::vector<int64_t> conn(n);
        for (idx_t i = 0; i < n; ++i) conn[i] = static_cast<int64_t>(i);
        outfile << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"binary\">" 
                << vtk_binary_payload(conn) << "</DataArray>\n";

        std::vector<int64_t> offs(n);
        for (idx_t i = 0; i < n; ++i) offs[i] = static_cast<int64_t>(i + 1);
        outfile << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"binary\">" 
                << vtk_binary_payload(offs) << "</DataArray>\n";
    }
    outfile << "      </Verts>\n";

    outfile << "    </Piece>\n";
    outfile << "  </PolyData>\n";
    outfile << "</VTKFile>\n";
    outfile.close();
    std::cout << "Exported " << field_name << " threshold VTP (" << n << " particles) to " << filename << std::endl;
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
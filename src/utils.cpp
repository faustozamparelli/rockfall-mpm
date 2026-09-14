#include "utils.h"
#include <algorithm>
#include <filesystem>
#include <iomanip>
#include <unordered_set>
#include <utility>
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

// TimingBreakdown implementation
void TimingBreakdown::add(const std::string& label, double value_seconds) {
    seconds_by_label[label] += value_seconds;
}

void TimingBreakdown::merge(const TimingBreakdown& other) {
    for (const auto& [label, value] : other.seconds_by_label) {
        seconds_by_label[label] += value;
    }
}

void TimingBreakdown::print_sorted(const std::string& title, double normalize) const {
    std::vector<std::pair<std::string, double>> rows;
    rows.reserve(seconds_by_label.size());
    for (const auto& [label, value] : seconds_by_label) {
        rows.emplace_back(label, value / normalize);
    }

    std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) {
        return a.second > b.second;
    });

    std::cout << title << "\n";
    for (const auto& [label, value] : rows) {
        std::cout << "    - " << std::left << std::setw(30) << label
                  << " : " << std::right << std::fixed << std::setprecision(6)
                  << value << " s\n";
    }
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
void write_restart_checkpoint(const std::string& filename,
                              const particles_t& ptcls,
                              const std::map<std::string, std::vector<double>>& grid_vars,
                              const std::map<std::string, std::vector<int>>& bc_info,
                              const std::map<std::string, std::vector<double>>& bc_info_val,
                              const nlohmann::json& grid_properties,
                              int step,
                              double F_load_top_accumulated_x,
                              double F_load_top_accumulated_y)
{
    nlohmann::json out;
    out["num_particles"] = ptcls.num_particles;
    out["x"] = ptcls.x;
    out["y"] = ptcls.y;
    out["dprops"] = ptcls.dprops;
    out["iprops"] = ptcls.iprops;
    out["grid_vars"] = grid_vars;
    out["node_info"] = bc_info;
    if (!bc_info_val.empty()) out["node_info_val"] = bc_info_val;
    out["grid_properties"] = grid_properties;
    out["saved_step"] = step;
    // Only Method B's per-direction running sums are genuine accumulations across steps, so
    // they are the only load-path state that must survive a restart. Method D (F_load_from_int)
    // is recomputed each step from F_ext_0 + DF_int_converged and is intentionally not saved.
    out["F_load_top_accumulated_x"] = F_load_top_accumulated_x;
    out["F_load_top_accumulated_y"] = F_load_top_accumulated_y;

    std::ofstream outbuf(filename);
    if (!outbuf.is_open()) {
        throw std::runtime_error("Could not open restart checkpoint file for writing: " + filename);
    }
    outbuf << std::setprecision(17) << out.dump();
}

// ---------------------------------------------------------------------------
//  Output cadence
// ---------------------------------------------------------------------------

bool output_is_due(int current_step,
                   int start_step,
                   int every,
                   int window_tstart,
                   int window_tstop,
                   int window_every) {
    const bool has_window = (window_tstart >= 0) && (window_tstop >= window_tstart);
    const bool in_window  = has_window &&
                            (current_step >= window_tstart) &&
                            (current_step <= window_tstop);
    return in_window
        ? ((current_step - window_tstart) % window_every == 0)
        : ((current_step - start_step) % every == 0);
}

// ---------------------------------------------------------------------------
//  CSV logs
// ---------------------------------------------------------------------------

std::ofstream open_csv_log(const std::string& filename, const std::string& header) {
    const bool is_new = !std::filesystem::exists(filename);
    std::ofstream out(filename, std::ios::app);
    if (is_new) out << header << "\n";
    return out;
}

void append_load_path_row(const std::string& output_dir, int step, double F_load) {
    std::ofstream out = open_csv_log(output_dir + "load_path_diagram.csv", "step,F_load");
    out << step << ","
        << std::scientific << std::setprecision(10) << F_load << "\n";
}

void append_step_timing_row(const std::string& output_dir,
                            int step,
                            int start_step,
                            double t_step_total_s) {
    const std::string filename = output_dir + "step_timings.csv";
    const bool write_header = !std::filesystem::exists(filename) || (step == start_step + 1);
    std::ofstream out(filename, std::ios::app);
    if (write_header) out << "step,t_total_s\n";
    out << step << ","
        << std::scientific << std::setprecision(10) << t_step_total_s << "\n";
}

// ---------------------------------------------------------------------------
//  Particle setup
// ---------------------------------------------------------------------------

void apply_k_p_override(particles_t& ptcls, double k_p_override) {
    if (k_p_override == 0.0) return;   // 0 = keep the value from the input file

    auto& k_p = ptcls.dprops.at("k_p");
    const auto old_range = std::minmax_element(k_p.begin(), k_p.end());
    std::cout << "Overriding k_p: input file had ["
              << *old_range.first << ", " << *old_range.second << "], using "
              << k_p_override << " for all " << ptcls.num_particles
              << " particles\n";
    std::fill(k_p.begin(), k_p.end(), k_p_override);
}

double gravity_load_factor(int current_step, int gravity_ramp_steps) {
    if (gravity_ramp_steps <= 0) return 1.0;   // no ramp: full body force from the first step
    return std::min(1.0, static_cast<double>(current_step) /
                         static_cast<double>(gravity_ramp_steps));
}

// ---------------------------------------------------------------------------
//  Grid bookkeeping and diagnostics
// ---------------------------------------------------------------------------

std::vector<double> compute_nodal_volume(const particles_t& ptcls, idx_t num_nodes) {
    const auto& V_p_arr = ptcls.dprops.at("V_p");
    std::vector<double> V_I(num_nodes, 0.0);
    for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
        auto icell = ptcls.grid[ptcls.ptcl_to_grd[ip]];
        for (int inode = 0; inode < 4; ++inode)
            V_I[icell.gt(inode)] += icell.shp(ptcls.x[ip], ptcls.y[ip], inode) * V_p_arr[ip];
    }
    return V_I;
}

void compute_nodal_volume(const particles_t& ptcls,
                          std::map<std::string, std::vector<double>>& grid_vars,
                          idx_t num_nodes) {
    grid_vars["V_I_g"] = compute_nodal_volume(ptcls, num_nodes);
}

idx_t flag_particles_leaving_grid(const particles_t& ptcls,
                                  std::vector<char>& out_of_grid,
                                  int current_step) {
    const double x_max = ptcls.grid.num_cols() * ptcls.grid.hx();
    const double y_max = ptcls.grid.num_rows() * ptcls.grid.hy();
    const auto& Dux_p = ptcls.dprops.at("Dux_p");
    const auto& Duy_p = ptcls.dprops.at("Duy_p");

    std::vector<idx_t> escaped;
    for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
        const double x_new = ptcls.x[ip] + Dux_p[ip];
        const double y_new = ptcls.y[ip] + Duy_p[ip];
        if (x_new < 0.0 || x_new >= x_max || y_new < 0.0 || y_new >= y_max) {
            out_of_grid[ip] = 1;
            escaped.push_back(ip);
        }
    }

    if (!escaped.empty()) {
        std::cerr << "\n  WARNING: " << escaped.size() << " particle(s) would leave the grid "
                  << "[0," << x_max << "] x [0," << y_max << "] at step " << current_step
                  << ". Freezing them: position not updated, state not committed.\n";
        const size_t n_show = std::min<size_t>(escaped.size(), 5);
        for (size_t k = 0; k < n_show; ++k) {
            const idx_t ip = escaped[k];
            std::cerr << "    particle " << ip
                      << ": (" << ptcls.x[ip] << ", " << ptcls.y[ip] << ")"
                      << " -> (" << ptcls.x[ip] + Dux_p[ip]
                      << ", " << ptcls.y[ip] + Duy_p[ip] << ")\n";
        }
        if (escaped.size() > n_show) {
            std::cerr << "    ... and " << (escaped.size() - n_show) << " more\n";
        }
        std::cerr << std::endl;
    }

    return static_cast<idx_t>(escaped.size());
}

// ---------------------------------------------------------------------------
//  Load path
// ---------------------------------------------------------------------------

double compute_load_path_force(const particles_t& ptcls,
                               std::map<std::string, std::vector<double>>& grid_vars,
                               const particle_Bmatrices& Bmatrices,
                               const std::vector<double>& sigma_xx_old,
                               const std::vector<double>& sigma_yy_old,
                               const std::vector<double>& sigma_xy_old,
                               idx_t num_nodes,
                               LoadDirection load_direction,
                               double& F_accumulated_x,
                               double& F_accumulated_y) {
    const auto& weak_bc_y_p  = ptcls.iprops.at("weak_bc_y");
    const auto& weak_bc_x_p  = ptcls.iprops.at("weak_bc_x");

    const auto& sigma_xx_new = ptcls.dprops.at("sigma_xx_p");
    const auto& sigma_yy_new = ptcls.dprops.at("sigma_yy_p");
    const auto& sigma_xy_new = ptcls.dprops.at("sigma_xy_p");

    const auto& V_p_arr      = ptcls.dprops.at("V_p");

    // Assemble the internal force at each node from total and incremental stress.
    auto& f_tot_y_g = grid_vars["f_tot_y_g"];
    auto& f_inc_y_g = grid_vars["f_inc_y_g"];
    f_tot_y_g.assign(num_nodes, 0.0);
    f_inc_y_g.assign(num_nodes, 0.0);

    auto& f_tot_x_g = grid_vars["f_tot_x_g"];
    auto& f_inc_x_g = grid_vars["f_inc_x_g"];
    f_tot_x_g.assign(num_nodes, 0.0);
    f_inc_x_g.assign(num_nodes, 0.0);

    for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
        const double sxx   = sigma_xx_new[ip];
        const double syy   = sigma_yy_new[ip];
        const double sxy   = sigma_xy_new[ip];

        const double d_sxx = sxx - sigma_xx_old[ip];
        const double d_syy = syy - sigma_yy_old[ip];
        const double d_sxy = sxy - sigma_xy_old[ip];

        for (int inode = 0; inode < 4; ++inode) {
            idx_t gnode = Bmatrices[ip][inode].node;
            const auto& B   = Bmatrices[ip][inode].matrix;
            const double b00 = B(0, 0), b20 = B(2, 0), b11 = B(1, 1), b21 = B(2, 1);
            f_tot_y_g[gnode] += (b11 * syy   + b21 * sxy)   * V_p_arr[ip];
            f_inc_y_g[gnode] += (b11 * d_syy + b21 * d_sxy) * V_p_arr[ip];

            f_tot_x_g[gnode] += (b00 * sxx   + b20 * sxy)   * V_p_arr[ip];
            f_inc_x_g[gnode] += (b00 * d_sxx + b20 * d_sxy) * V_p_arr[ip];
        }
    }

    // Nodes connected to top constrained particles.
    std::unordered_set<idx_t> top_nodes;
    for (idx_t ip = 0; ip < ptcls.num_particles; ++ip) {
        if (weak_bc_y_p[ip] != 1 && weak_bc_x_p[ip] != 1) continue;
        for (int inode = 0; inode < 4; ++inode)
            top_nodes.insert(Bmatrices[ip][inode].node);
    }

    // Incremental stress accumulated at top constrained nodes.
    double dF_top_x = 0.0;
    double dF_top_y = 0.0;
    for (idx_t gnode : top_nodes) {
        dF_top_y += f_inc_y_g[gnode];
        dF_top_x += f_inc_x_g[gnode];
    }
    F_accumulated_y += dF_top_y;
    F_accumulated_x += dF_top_x;

    return load_direction == LoadDirection::Y ? F_accumulated_y : F_accumulated_x;
}

void export_state(const particles_t& ptcls,
                  const std::map<std::string, std::vector<double>>& grid_vars,
                  const RunConfig& settings,
                  int step,
                  const std::vector<BoundaryEdge>& boundary_edges,
                  const std::vector<std::array<double, 2>>& boundary_normals) {
    export_data(ptcls, grid_vars, settings.output_dir, step, "time",
                settings.particle_fields_to_export, settings.particle_export_format,
                settings.grid_fields_to_export, true);

    if (settings.enable_boundary_tracking) {
        export_boundary_vtp(ptcls, boundary_edges, boundary_normals,
                            settings.output_dir, step, "time");
    }
}

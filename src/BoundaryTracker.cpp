#include "BoundaryTracker.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <unordered_set>

#include <CGAL/Alpha_shape_2.h>
#include <CGAL/Alpha_shape_face_base_2.h>
#include <CGAL/Alpha_shape_vertex_base_2.h>
#include <CGAL/Delaunay_triangulation_2.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>

namespace {

using K = CGAL::Exact_predicates_inexact_constructions_kernel;
using Vb0 = CGAL::Alpha_shape_vertex_base_2<K>;
using Vb = CGAL::Triangulation_vertex_base_with_info_2<std::size_t, K, Vb0>;
using Fb = CGAL::Alpha_shape_face_base_2<K>;
using Tds = CGAL::Triangulation_data_structure_2<Vb, Fb>;
using Dt = CGAL::Delaunay_triangulation_2<K, Tds>;
using AlphaShape2 = CGAL::Alpha_shape_2<Dt>;
using Point = K::Point_2;

}

std::vector<BoundaryEdge> BoundaryTracker::track_outer_boundary_edges(const particles_t& ptcls,
                                                                      double alpha) const {

    if (ptcls.num_particles < 3 || alpha <= 0.0) {
        return {};
    }

    std::vector<std::pair<Point, std::size_t>> cgal_points;
    cgal_points.reserve(static_cast<std::size_t>(ptcls.num_particles));
    for (std::size_t ip = 0; ip < static_cast<std::size_t>(ptcls.num_particles); ++ip) {
        cgal_points.emplace_back(Point(ptcls.x[ip], ptcls.y[ip]), ip);
    }

    AlphaShape2 A(cgal_points.begin(), cgal_points.end(), alpha, AlphaShape2::GENERAL);

    // Collect REGULAR boundary edges only — singular edges excluded by design.
    std::vector<std::pair<std::size_t, std::size_t>> boundary_edge_ids;
    auto collect_edges = [&]() {
        boundary_edge_ids.clear();
        for (auto eit = A.alpha_shape_edges_begin(); eit != A.alpha_shape_edges_end(); ++eit) {
            if (A.classify(*eit) != AlphaShape2::REGULAR) continue;
            const auto face = eit->first;
            const int  opp  = eit->second;
            const auto id0  = face->vertex((opp + 1) % 3)->info();
            const auto id1  = face->vertex((opp + 2) % 3)->info();
            boundary_edge_ids.emplace_back(
                id0 < id1 ? id0 : id1,
                id0 < id1 ? id1 : id0);
        }
    };

    collect_edges();

    // Fallback: let CGAL pick an alpha that produces a connected boundary.
    if (boundary_edge_ids.empty()) {
        const auto opt = A.find_optimal_alpha(1);
        if (opt == A.alpha_end()) return {};
        A.set_alpha(*opt);
        collect_edges();
    }

    if (boundary_edge_ids.empty()) return {};


    // Build adjacency map.
    std::unordered_map<std::size_t, std::vector<std::size_t>> adjacency;
    adjacency.reserve(boundary_edge_ids.size() * 2);
    for (const auto& [id0, id1] : boundary_edge_ids) {
        adjacency[id0].push_back(id1);
        adjacency[id1].push_back(id0);
    }

    // Verify every node has degree exactly 2 — mandatory for a single clean loop.
    for (const auto& [id, nbrs] : adjacency) {
        if (nbrs.size() != 2) return {};
    }

    // Pick deterministic start node.
    std::size_t start = std::numeric_limits<std::size_t>::max();
    for (const auto& [id, _] : adjacency) {
        start = std::min(start, id);
    }

    // Walk the loop.
    std::vector<std::size_t> loop_nodes;
    loop_nodes.reserve(adjacency.size() + 1);
    loop_nodes.push_back(start);

    std::size_t prev    = std::numeric_limits<std::size_t>::max();
    std::size_t current = start;

    for (std::size_t step = 0; step < adjacency.size() + 1; ++step) {
        const auto& nbrs = adjacency[current];
        const std::size_t next = (nbrs[0] != prev) ? nbrs[0] : nbrs[1];

        loop_nodes.push_back(next);
        if (next == start) break;

        prev    = current;
        current = next;
    }

    if (loop_nodes.size() < 4 || loop_nodes.back() != start) return {};

    // Shoelace for winding direction.
    double signed_area2 = 0.0;
    for (std::size_t i = 0; i + 1 < loop_nodes.size(); ++i) {
        const auto a = loop_nodes[i];
        const auto b = loop_nodes[i + 1];
        signed_area2 += ptcls.x[a] * ptcls.y[b] - ptcls.x[b] * ptcls.y[a];
    }
    const bool is_ccw = signed_area2 > 0.0;

    // Build output edges.
    std::vector<BoundaryEdge> output;
    output.reserve(loop_nodes.size() - 1);
    for (std::size_t i = 0; i + 1 < loop_nodes.size(); ++i) {
        const auto   id0 = loop_nodes[i];
        const auto   id1 = loop_nodes[i + 1];
        const double dx  = ptcls.x[id1] - ptcls.x[id0];
        const double dy  = ptcls.y[id1] - ptcls.y[id0];
        const double len = std::sqrt(dx * dx + dy * dy);

        BoundaryEdge edge;
        edge.id0    = id0;
        edge.id1    = id1;
        edge.length = len;
        if (len > 0.0) {
            edge.nx = is_ccw ?  dy / len : -dy / len;
            edge.ny = is_ccw ? -dx / len :  dx / len;
        }
        output.push_back(edge);
    }

    return output;
}

std::vector<std::array<double, 2>> BoundaryTracker::get_normals_per_particle(const particles_t& ptcls,
                                                                              const std::vector<BoundaryEdge>& boundary_edges) const {
    std::vector<std::array<double, 2>> normals(static_cast<std::size_t>(ptcls.num_particles), {0.0, 0.0});
    std::vector<int> counts(static_cast<std::size_t>(ptcls.num_particles), 0);

    for (const auto& edge : boundary_edges) {
        if (edge.id0 < static_cast<std::size_t>(ptcls.num_particles)) {
            normals[edge.id0][0] += edge.nx;
            normals[edge.id0][1] += edge.ny;
            counts[edge.id0] += 1;
        }
        if (edge.id1 < static_cast<std::size_t>(ptcls.num_particles)) {
            normals[edge.id1][0] += edge.nx;
            normals[edge.id1][1] += edge.ny;
            counts[edge.id1] += 1;
        }
    }

    for (std::size_t ip = 0; ip < static_cast<std::size_t>(ptcls.num_particles); ++ip) {
        if (counts[ip] <= 0) {
            continue;
        }

        const double nx = normals[ip][0];
        const double ny = normals[ip][1];
        const double norm = std::sqrt(nx * nx + ny * ny);
        if (norm > 0.0) {
            normals[ip][0] /= norm;
            normals[ip][1] /= norm;
        }
    }

    return normals;
}

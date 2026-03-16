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

    // Store points and original particle ids for CGAL.
    std::vector<std::pair<Point, std::size_t>> cgal_points;
    cgal_points.reserve(static_cast<std::size_t>(ptcls.num_particles));

    // Convert particle coordinates to CGAL points and keep original ids.
    for (std::size_t ip = 0; ip < static_cast<std::size_t>(ptcls.num_particles); ++ip) {
        cgal_points.emplace_back(Point(ptcls.x[ip], ptcls.y[ip]), ip);
    }

    // Build alpha shape from the point cloud.
    AlphaShape2 A(cgal_points.begin(), cgal_points.end(), alpha, AlphaShape2::GENERAL);

    // Temporary undirected edge connectivity as id pairs.
    std::vector<std::pair<std::size_t, std::size_t>> boundary_edge_ids;
    auto collect_edges = [&](bool include_singular) {
        boundary_edge_ids.clear();

        for (auto edge_it = A.alpha_shape_edges_begin();
             edge_it != A.alpha_shape_edges_end();
             ++edge_it) {
            const auto edge = *edge_it;
            const auto cls = A.classify(edge);
            if (cls != AlphaShape2::REGULAR && !(include_singular && cls == AlphaShape2::SINGULAR)) {
                continue;
            }

            const auto face = edge.first;
            const int opposite = edge.second;

            const auto id0 = face->vertex((opposite + 1) % 3)->info();
            const auto id1 = face->vertex((opposite + 2) % 3)->info();

            if (id0 < id1) {
                boundary_edge_ids.emplace_back(id0, id1);
            } else {
                boundary_edge_ids.emplace_back(id1, id0);
            }
        }
    };

    // First pass: strict boundary edges.
    collect_edges(false);

    // Fallback 1: choose a CGAL-proposed alpha if the current one gives no boundary edges.
    if (boundary_edge_ids.empty()) {
        const auto opt = A.find_optimal_alpha(1);
        if (opt != A.alpha_end()) {
            A.set_alpha(*opt);
            collect_edges(false);
        }
    }

    // Fallback 2: allow singular edges if regular-only remains empty.
    if (boundary_edge_ids.empty()) {
        collect_edges(true);
    }

    // Sort for deterministic output.
    std::sort(boundary_edge_ids.begin(), boundary_edge_ids.end());
    // Remove duplicate edges.
    boundary_edge_ids.erase(std::unique(boundary_edge_ids.begin(), boundary_edge_ids.end()), boundary_edge_ids.end());

    // Return empty if no boundary edges were found.
    if (boundary_edge_ids.empty()) {
        // No boundary available for this alpha.
        return {};
    }

    // Build adjacency graph from boundary edges.
    std::unordered_map<std::size_t, std::vector<std::size_t>> adjacency;
    // Reserve buckets to reduce rehashing.
    adjacency.reserve(boundary_edge_ids.size() * 2);
    // Fill adjacency for an undirected graph.
    for (const auto& [id0, id1] : boundary_edge_ids) {
        // Add neighbor id1 to id0.
        adjacency[id0].push_back(id1);
        // Add neighbor id0 to id1.
        adjacency[id1].push_back(id0);
    }

    // Sort and uniquify neighbor lists.
    for (auto& [id, nbrs] : adjacency) {
        // Keep deterministic neighbor order.
        std::sort(nbrs.begin(), nbrs.end());
        // Remove duplicate neighbors.
        nbrs.erase(std::unique(nbrs.begin(), nbrs.end()), nbrs.end());
    }

    // Track visited nodes for connected-component search.
    std::unordered_set<std::size_t> visited;
    // Keep the largest connected component as the outer boundary candidate.
    std::vector<std::size_t> best_component;

    // Iterate over all graph nodes.
    for (const auto& [seed, _] : adjacency) {
        // Skip nodes already assigned to a component.
        if (visited.find(seed) != visited.end()) {
            continue;
        }

        // DFS stack initialized with the seed.
        std::vector<std::size_t> stack = {seed};
        // Nodes in current component.
        std::vector<std::size_t> component;
        // Mark seed visited.
        visited.insert(seed);

        // Depth-first traversal.
        while (!stack.empty()) {
            // Pop current node.
            const auto current = stack.back();
            stack.pop_back();
            // Add node to component.
            component.push_back(current);

            // Visit neighbors.
            for (const auto neighbor : adjacency[current]) {
                // Add only newly visited neighbors.
                if (visited.insert(neighbor).second) {
                    // Push new neighbor for DFS.
                    stack.push_back(neighbor);
                }
            }
        }

        // Keep the largest component.
        if (component.size() > best_component.size()) {
            best_component = std::move(component);
        }
    }

    // Need at least a triangle to form a loop.
    if (best_component.size() < 3) {
        // No valid closed boundary loop.
        return {};
    }

    // Convert best component into a set for quick membership checks.
    std::unordered_set<std::size_t> component_nodes(best_component.begin(), best_component.end());
    // Choose a deterministic start node.
    std::size_t start = std::numeric_limits<std::size_t>::max();
    // Find minimum id in the component.
    for (const auto id : best_component) {
        start = std::min(start, id);
    }

    // Ordered loop nodes.
    std::vector<std::size_t> loop_nodes;
    // Reserve one extra for repeated start node at closure.
    loop_nodes.reserve(component_nodes.size() + 1);
    // Start loop from chosen node.
    loop_nodes.push_back(start);

    // Previous node in walk.
    std::size_t prev = std::numeric_limits<std::size_t>::max();
    // Current node in walk.
    std::size_t current = start;

    // Walk around the loop.
    for (std::size_t step = 0; step < component_nodes.size() + 2; ++step) {
        // Candidate next node.
        std::size_t next = std::numeric_limits<std::size_t>::max();
        // Search neighbors of current node.
        for (const auto candidate : adjacency[current]) {
            // Keep only candidates in chosen component.
            if (component_nodes.find(candidate) == component_nodes.end()) {
                continue;
            }
            // Avoid immediate backtracking.
            if (candidate == prev) {
                continue;
            }
            // Select first valid candidate.
            next = candidate;
            break;
        }

        // Fail if no continuation exists.
        if (next == std::numeric_limits<std::size_t>::max()) {
            // Open chain instead of closed loop.
            return {};
        }

        // Append next node to ordered loop.
        loop_nodes.push_back(next);
        // Stop once loop closes at start.
        if (next == start) {
            break;
        }

        // Update walk state.
        prev = current;
        current = next;
    }

    // Validate closed loop.
    if (loop_nodes.size() < 4 || loop_nodes.back() != start) {
        // Not a valid closed polygon.
        return {};
    }

    // Twice signed area used to detect winding direction.
    double signed_area2 = 0.0;
    // Accumulate polygon cross products.
    for (std::size_t i = 0; i + 1 < loop_nodes.size(); ++i) {
        // Current node id.
        const auto a = loop_nodes[i];
        // Next node id.
        const auto b = loop_nodes[i + 1];
        // Add cross product term.
        signed_area2 += ptcls.x[a] * ptcls.y[b] - ptcls.x[b] * ptcls.y[a];
    }
    // True if loop is counterclockwise.
    const bool is_ccw = signed_area2 > 0.0;

    // Final output edges with ids, length, and normals.
    std::vector<BoundaryEdge> output;
    // One edge per consecutive pair in the loop.
    output.reserve(loop_nodes.size() - 1);

    // Convert ordered loop segments into BoundaryEdge records.
    for (std::size_t i = 0; i + 1 < loop_nodes.size(); ++i) {
        // Segment first node id.
        const auto id0 = loop_nodes[i];
        // Segment second node id.
        const auto id1 = loop_nodes[i + 1];
        // First endpoint x coordinate.
        const double x0 = ptcls.x[id0];
        // First endpoint y coordinate.
        const double y0 = ptcls.y[id0];
        // Second endpoint x coordinate.
        const double x1 = ptcls.x[id1];
        // Second endpoint y coordinate.
        const double y1 = ptcls.y[id1];

        // Segment x direction.
        const double dx = x1 - x0;
        // Segment y direction.
        const double dy = y1 - y0;
        // Segment length.
        const double len = std::sqrt(dx * dx + dy * dy);

        // Edge output object.
        BoundaryEdge edge;
        // Store first endpoint id.
        edge.id0 = id0;
        // Store second endpoint id.
        edge.id1 = id1;
        // Store segment length.
        edge.length = len;

        // Compute unit normal when length is nonzero.
        if (len > 0.0) {
            // For CCW loop, outward normal is right-hand side.
            if (is_ccw) {
                edge.nx = dy / len;
                edge.ny = -dx / len;
            } else {
                // For CW loop, outward normal is left-hand side.
                edge.nx = -dy / len;
                edge.ny = dx / len;
            }
        }

        // Append edge to output.
        output.push_back(edge);
    }

    // Return full boundary edge list.
    return output;
}

std::vector<AlphaTriangulationEdge> BoundaryTracker::extract_alpha_triangulation_edges(const particles_t& ptcls,
                                                                                        double alpha) const {
    if (ptcls.num_particles < 2 || alpha <= 0.0) {
        return {};
    }

    std::vector<std::pair<Point, std::size_t>> cgal_points;
    cgal_points.reserve(static_cast<std::size_t>(ptcls.num_particles));
    for (std::size_t ip = 0; ip < static_cast<std::size_t>(ptcls.num_particles); ++ip) {
        cgal_points.emplace_back(Point(ptcls.x[ip], ptcls.y[ip]), ip);
    }

    AlphaShape2 A(cgal_points.begin(), cgal_points.end(), alpha, AlphaShape2::GENERAL);

    std::vector<AlphaTriangulationEdge> edges;
    for (auto e = A.finite_edges_begin(); e != A.finite_edges_end(); ++e) {
        const auto face = e->first;
        const int opposite = e->second;

        const auto id0 = face->vertex((opposite + 1) % 3)->info();
        const auto id1 = face->vertex((opposite + 2) % 3)->info();
        const auto cls = A.classify(*e);

        AlphaTriangulationEdge out;
        out.id0 = std::min(id0, id1);
        out.id1 = std::max(id0, id1);
        out.alpha_class = static_cast<int>(cls);
        edges.push_back(out);
    }

    std::sort(edges.begin(), edges.end(), [](const AlphaTriangulationEdge& a, const AlphaTriangulationEdge& b) {
        if (a.id0 != b.id0) return a.id0 < b.id0;
        if (a.id1 != b.id1) return a.id1 < b.id1;
        return a.alpha_class < b.alpha_class;
    });
    edges.erase(std::unique(edges.begin(), edges.end(), [](const AlphaTriangulationEdge& a, const AlphaTriangulationEdge& b) {
        return a.id0 == b.id0 && a.id1 == b.id1;
    }), edges.end());

    return edges;
}

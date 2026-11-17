#pragma once

#include <vector>
#include <Eigen/Sparse>
#include <particles.h>
#include "ElasticityAssembler.h"

// Aggregation of weakly supported nodes (Badia, Verdugo, Martin, CMAME 2018).
//
// A node with free DOFs is weak if V_I < min_nodal_volume, or if every populated cell it
// touches holds fewer than 2 particles (one-point quadrature leaves a 2-dim kernel per cell).
// Each weak node w is extended from a root cell R: a cell with >= 2 particles whose 4 nodes
// are strong and free in both components, the nearest one within +-root_search_cells cells.
// Its displacement is R's bilinear interpolant extrapolated to w:
//     u_w = sum_{j in R} l_j(xi_w) l_j(eta_w) u_j.
// With u_full = T u_red the solve becomes T^T K T u_red = T^T r. T is the identity on strong
// and Dirichlet DOFs; a weak node without a valid root gets a zero row (pinned, counted).
//
// Layouts: full = the assembler's [free x, free y, Dirichlet x, Dirichlet y];
// reduced = the same with the weak free DOFs removed.
struct WeakNodeAggregation {
    Eigen::SparseMatrix<double> T;      // full_size x red_size
    idx_t n_free_red = 0;               // free DOFs of the reduced system
    idx_t n_weak = 0;                   // weak nodes
    idx_t n_aggregated = 0;             // weak nodes extended from a root cell
    idx_t n_pinned = 0;                 // weak nodes without a valid root (u = 0)
    double max_weight = 0.0;            // largest |extrapolation weight|
    std::vector<char> weak_node;        // per grid node
};

constexpr int root_search_cells = 2;

WeakNodeAggregation build_weak_node_aggregation(const particles_t& p,
                                                const ElasticityDOFMapping& dof_map,
                                                const std::vector<double>& nodal_volume,
                                                double min_nodal_volume);

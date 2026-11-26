#include "Aggregation.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <iomanip>

WeakNodeAggregation build_weak_node_aggregation(const particles_t& p,
                                                const ElasticityDOFMapping& dof_map,
                                                const std::vector<double>& nodal_volume,
                                                double min_nodal_volume) {
    WeakNodeAggregation agg;
    const idx_t nrows = p.grid.num_rows();
    const idx_t ncols = p.grid.num_cols();
    const idx_t npc = nrows + 1;                 // node = row + col * npc, cell = row + col * nrows
    const idx_t num_nodes = npc * (ncols + 1);
    const idx_t nfx = dof_map.ndofs.x;
    const idx_t n_free = dof_map.ndofs.x + dof_map.ndofs.y;
    const idx_t n_dir = dof_map.total_size - n_free;

    std::vector<int> cell_count(nrows * ncols, 0);
    for (idx_t ip = 0; ip < p.num_particles; ++ip) ++cell_count[p.ptcl_to_grd[ip]];

    // most populated cell touching each node
    std::vector<int> max_count(num_nodes, 0);
    for (idx_t cc = 0; cc < ncols; ++cc) {
        for (idx_t rr = 0; rr < nrows; ++rr) {
            const int k = cell_count[rr + nrows * cc];
            if (k == 0) continue;
            for (idx_t dc = 0; dc < 2; ++dc)
                for (idx_t dr = 0; dr < 2; ++dr) {
                    int& m = max_count[(rr + dr) + npc * (cc + dc)];
                    m = std::max(m, k);
                }
        }
    }

    auto free_x = [&](idx_t n) { return dof_map.pivot.x[n] > 0; };
    auto free_y = [&](idx_t n) { return dof_map.pivot.y[n] > 0; };

    agg.weak_node.assign(num_nodes, 0);
    std::vector<idx_t> weak_nodes;
    for (idx_t n = 0; n < num_nodes; ++n) {
        if (!free_x(n) && !free_y(n)) continue;
        if (nodal_volume[n] < min_nodal_volume || max_count[n] < 2) {
            agg.weak_node[n] = 1;
            weak_nodes.push_back(n);
        }
    }
    agg.n_weak = static_cast<idx_t>(weak_nodes.size());

    // reduced numbering: free DOFs of strong nodes keep their order, Dirichlet DOFs follow
    std::vector<idx_t> red(n_free, -1);
    std::vector<char> weak_dof(n_free, 0);
    for (idx_t w : weak_nodes) {
        if (free_x(w)) weak_dof[dof_map.pivot.x[w] - 1] = 1;
        if (free_y(w)) weak_dof[nfx + dof_map.pivot.y[w] - 1] = 1;
    }
    idx_t k_red = 0;
    for (idx_t k = 0; k < n_free; ++k)
        if (!weak_dof[k]) red[k] = k_red++;
    agg.n_free_red = k_red;

    std::vector<Eigen::Triplet<double>> trip;
    trip.reserve(dof_map.total_size + 8 * weak_nodes.size());
    for (idx_t k = 0; k < n_free; ++k)
        if (red[k] >= 0) trip.emplace_back(k, red[k], 1.0);
    for (idx_t k = 0; k < n_dir; ++k)
        trip.emplace_back(n_free + k, k_red + k, 1.0);

    // root cell: >= 2 particles, 4 strong nodes free in both components
    auto root_ok = [&](idx_t rr, idx_t cc) {
        if (cell_count[rr + nrows * cc] < 2) return false;
        for (idx_t dc = 0; dc < 2; ++dc)
            for (idx_t dr = 0; dr < 2; ++dr) {
                const idx_t n = (rr + dr) + npc * (cc + dc);
                if (agg.weak_node[n] || !free_x(n) || !free_y(n)) return false;
            }
        return true;
    };

    for (idx_t w : weak_nodes) {
        const idx_t rw = w % npc;
        const idx_t cw = w / npc;

        // nearest valid root (max-norm distance from w to the cell centre), then most populated
        idx_t best_r = -1, best_c = -1;
        double best_d = 0.0;
        for (idx_t cc = std::max<idx_t>(cw - 1 - root_search_cells, 0);
             cc <= std::min<idx_t>(cw + root_search_cells, ncols - 1); ++cc) {
            for (idx_t rr = std::max<idx_t>(rw - 1 - root_search_cells, 0);
                 rr <= std::min<idx_t>(rw + root_search_cells, nrows - 1); ++rr) {
                if (!root_ok(rr, cc)) continue;
                const double d = std::max(std::abs(rw - rr - 0.5), std::abs(cw - cc - 0.5));
                const bool better = best_r < 0 || d < best_d
                    || (d == best_d && cell_count[rr + nrows * cc] > cell_count[best_r + nrows * best_c]);
                if (better) { best_r = rr; best_c = cc; best_d = d; }
            }
        }
        if (best_r < 0) { ++agg.n_pinned; continue; }   // zero row: u_w = 0
        ++agg.n_aggregated;

        // R's bilinear interpolant at w, in cell units (extrapolated outside [0,1])
        const double xi = static_cast<double>(cw - best_c);
        const double eta = static_cast<double>(rw - best_r);
        for (idx_t dc = 0; dc < 2; ++dc) {
            for (idx_t dr = 0; dr < 2; ++dr) {
                const double weight = (dc ? xi : 1.0 - xi) * (dr ? eta : 1.0 - eta);
                if (weight == 0.0) continue;
                agg.max_weight = std::max(agg.max_weight, std::abs(weight));
                const idx_t j = (best_r + dr) + npc * (best_c + dc);
                if (free_x(w)) trip.emplace_back(dof_map.pivot.x[w] - 1,
                                                 red[dof_map.pivot.x[j] - 1], weight);
                if (free_y(w)) trip.emplace_back(nfx + dof_map.pivot.y[w] - 1,
                                                 red[nfx + dof_map.pivot.y[j] - 1], weight);
            }
        }
    }

    agg.T.resize(dof_map.total_size, k_red + n_dir);
    agg.T.setFromTriplets(trip.begin(), trip.end());

    std::cout << "  Weak nodes: " << agg.n_weak << " (aggregated " << agg.n_aggregated
              << ", pinned without root " << agg.n_pinned << "), max |weight| = "
              << std::fixed << std::setprecision(3) << agg.max_weight << std::defaultfloat << "\n";
    return agg;
}

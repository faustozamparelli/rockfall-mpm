#pragma once

#include <vector>
#include <particles.h>

namespace dof {

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

struct VectorDOFCounts {
    idx_t x;
    idx_t y;

    VectorDOFCounts() : x(0), y(0) {}
    VectorDOFCounts(idx_t x_count, idx_t y_count) : x(x_count), y(y_count) {}
};

struct VectorPivotArrays {
    std::vector<idx_t> x;
    std::vector<idx_t> y;

    VectorPivotArrays() = default;
    VectorPivotArrays(size_t size) : x(size, 0), y(size, 0) {}
};

struct VectorDOFMapping {
    VectorPivotArrays pivot;
    VectorDOFCounts ndofs;
    VectorDOFCounts ndir;
    idx_t total_size;
    // prescribed_x[k] = prescribed increment for k-th Dirichlet x DOF (0-indexed)
    std::vector<double> prescribed_x;
    std::vector<double> prescribed_y;

    VectorDOFMapping() : total_size(0) {}
};

struct ScalarDOFMapping {
    std::vector<idx_t> pivot;
    idx_t ndofs;
    idx_t ndir;
    idx_t total_size;

    ScalarDOFMapping() : ndofs(0), ndir(0), total_size(0) {}
};

}  // namespace dof

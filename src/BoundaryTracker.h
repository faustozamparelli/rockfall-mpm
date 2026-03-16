#ifndef BOUNDARY_TRACKER_H
#define BOUNDARY_TRACKER_H

#include <array>
#include <cstddef>
#include <vector>
#include <particles.h>

struct BoundaryEdge {
    std::size_t id0 = 0;
    std::size_t id1 = 0;
    double length = 0.0;
    double nx = 0.0;
    double ny = 0.0;
};

class BoundaryTracker {
public:
    std::vector<BoundaryEdge> track_outer_boundary_edges(const particles_t& ptcls,
                                                         double alpha) const;
    std::vector<std::array<double, 2>> get_normals_per_particle(const particles_t& ptcls,
                                                                const std::vector<BoundaryEdge>& boundary_edges) const;
};

#endif

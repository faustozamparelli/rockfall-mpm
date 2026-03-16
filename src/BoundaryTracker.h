#ifndef BOUNDARY_TRACKER_H
#define BOUNDARY_TRACKER_H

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

struct AlphaTriangulationEdge {
    std::size_t id0 = 0;
    std::size_t id1 = 0;
    int alpha_class = 0; // 0=EXTERIOR, 1=SINGULAR, 2=REGULAR, 3=INTERIOR
};

class BoundaryTracker {
public:
    std::vector<BoundaryEdge> track_outer_boundary_edges(const particles_t& ptcls,
                                                         double alpha) const;
    std::vector<AlphaTriangulationEdge> extract_alpha_triangulation_edges(const particles_t& ptcls,
                                                                          double alpha) const;
};

#endif

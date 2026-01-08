#ifndef PHASE_FIELD_ASSEMBLER_H
#define PHASE_FIELD_ASSEMBLER_H

#include <vector>
#include <map>
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include "particles.h"

using idx_t = quadgrid_t<std::vector<double>>::idx_t;

class PhaseFieldAssembler {
public:
    // constructor
    PhaseFieldAssembler();
    
    //destructor
    ~PhaseFieldAssembler() = default;
    
    Eigen::SparseMatrix<double> assemble_matrix(
        const particles_t& p,
        const std::map<std::string, std::vector<double>>& grid_vars,
        const double matrix_size
    );

};

#endif // PHASE_FIELD_ASSEMBLER_H

// The cases written by scripts/make_case.py are the ones described in the specification, section 8.
// They are read with the functions of the original code, so the format is checked too.
#include <gtest/gtest.h>
#include <json.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <ostream>
#include <string>
#include <vector>

#include "utils.h"

namespace {

struct Case {
    const char* name;
    double tan_angle;  // slope of the surface, or of the tilted gravity
    double mu;
    double gap;        // distance between the block and the surface at the start [m]
    bool real_slope;
    double end_time;   // [s]
    double ramp;       // time in which gravity grows to its full value [s]
};

void PrintTo(const Case& c, std::ostream* os) { *os << c.name; }

double tan_degrees(double angle) { return std::tan(angle * std::numbers::pi / 180.0); }

// tan(angle) when the angle is `offset` degrees away from the one where sliding starts
double near_critical(double mu, double offset) {
    return std::tan(std::atan(mu) + offset * std::numbers::pi / 180.0);
}

const std::vector<Case> cases = {
    {"V1", 0.0, 0.0, 0.25, false, 0.2, 0.0},
    {"V2", 0.0, 0.3, 0.0, false, 0.3, 0.1},
    {"V3", 0.0, 0.0, 0.1, false, 0.4, 0.0},
    {"V3b", tan_degrees(30), 0.0, 0.0, false, 0.5, 0.1},
    {"V4", tan_degrees(20), 0.5, 0.0, false, 0.5, 0.1},
    {"V5", tan_degrees(30), 0.3, 0.0, false, 0.5, 0.1},
    {"V6_-2", near_critical(0.5, -2), 0.5, 0.0, false, 0.5, 0.1},
    {"V6_-1", near_critical(0.5, -1), 0.5, 0.0, false, 0.5, 0.1},
    {"V6_+1", near_critical(0.5, 1), 0.5, 0.0, false, 0.5, 0.1},
    {"V6_+2", near_critical(0.5, 2), 0.5, 0.0, false, 0.5, 0.1},
    {"V7_stick", tan_degrees(20), 0.5, 0.0, true, 0.5, 0.1},
    {"V7_slide", tan_degrees(30), 0.3, 0.0, true, 0.5, 0.1},
    {"V8", tan_degrees(30), 0.3, 0.2, true, 0.8, 0.0},
};

class CaseFile : public testing::TestWithParam<Case> {
protected:
    void SetUp() override {
        const std::string folder = std::string(CASES_DIR) + "/" + GetParam().name;
        data = nlohmann::json::parse(read_input_file(folder + "/DATA.json.gz"));
        config = nlohmann::json::parse(read_input_file(folder + "/config.json"));
        x = data["x"].get<std::vector<double>>();
        y = data["y"].get<std::vector<double>>();
        body = data["iprops"]["body"].get<std::vector<int>>();
        h = data["grid_properties"]["hx"];
        ASSERT_EQ(x.size(), data["num_particles"].get<std::size_t>());
        ASSERT_EQ(y.size(), x.size());
        ASSERT_EQ(body.size(), x.size());
    }

    // Value of a field that is the same for all particles
    double property(const char* name) const { return data["dprops"][name][0]; }

    nlohmann::json data, config;
    std::vector<double> x, y;
    std::vector<int> body;
    double h{};
};

TEST_P(CaseFile, BodiesHaveTheirMassAndAreInsideTheGrid) {
    const double width = h * data["grid_properties"]["nx"].get<int>();
    const double height = h * data["grid_properties"]["ny"].get<int>();
    double mass[2] = {0.0, 0.0};
    for (std::size_t p = 0; p < x.size(); ++p) {
        ASSERT_TRUE(body[p] == 0 || body[p] == 1);
        ASSERT_TRUE(x[p] > 0.0 && x[p] < width && y[p] > 0.0 && y[p] < height);
        mass[body[p]] += data["dprops"]["M_p"][p].get<double>();
    }
    // Density times area: 4 m x 0.5 m for the flat layer, plus the triangle above it for a slope
    const double rise = GetParam().real_slope ? 4.0 * GetParam().tan_angle : 0.0;
    EXPECT_NEAR(mass[0], 2500.0 * 4.0 * (0.5 + rise / 2), 1e-6);
    EXPECT_NEAR(mass[1], 2500.0 * 1.0 * 0.5, 1e-6);
}

// Turn the axes so that the surface is horizontal. The lowest particles of the block are half a spacing
// above its face, and the highest of the slope half a spacing below the surface, measured vertically.
TEST_P(CaseFile, BlockStartsAtTheRightDistanceFromTheSurface) {
    const double angle = GetParam().real_slope ? std::atan(GetParam().tan_angle) : 0.0;
    double surface = -std::numeric_limits<double>::max();
    double bottom = std::numeric_limits<double>::max();
    for (std::size_t p = 0; p < x.size(); ++p) {
        const double n = x[p] * std::sin(angle) + y[p] * std::cos(angle);
        if (body[p] == 0) surface = std::max(surface, n);
        else bottom = std::min(bottom, n);
    }
    const double spacing = std::sqrt(data["dprops"]["V_p"].back().get<double>());  // of the block
    // The columns of a slope have a whole number of particles, so their spacing varies a little
    const double tolerance = GetParam().real_slope ? 0.02 * spacing : 1e-9;
    EXPECT_NEAR(bottom - surface, GetParam().gap + spacing * (1 + std::cos(angle)) / 2, tolerance);
}

TEST_P(CaseFile, GravityFrictionAndTimesAreThoseOfTheTest) {
    const double gx = property("b_x_p"), gy = property("b_y_p");
    EXPECT_NEAR(std::hypot(gx, gy), 9.81, 1e-9);
    EXPECT_NEAR(gx / -gy, GetParam().real_slope ? 0.0 : GetParam().tan_angle, 1e-9);
    EXPECT_DOUBLE_EQ(config["mu"].get<double>(), GetParam().mu);
    const double dt = config["dt"];
    EXPECT_NEAR(dt * config["n_time_it"].get<int>(), GetParam().end_time, dt);
    EXPECT_NEAR(dt * config["gravity_ramp_steps"].get<int>(), GetParam().ramp, dt);
}

// Section 5 of the specification, with the speed that a free fall reaches during the whole run
TEST_P(CaseFile, TimeStepIsBelowTheLimit) {
    const double E = property("Young_p"), nu = property("Poisson_p"), rho = property("rho_p");
    const double c = std::sqrt(E * (1 - nu) / (rho * (1 + nu) * (1 - 2 * nu)));
    const double dt = config["dt"];
    const double v = 9.81 * dt * config["n_time_it"].get<int>();
    EXPECT_LE(dt, 0.4 * h / (c + v));
}

// A block that touches a fixed node would be held by it
TEST_P(CaseFile, FixedNodesHoldTheSlopeAndNotTheBlock) {
    const auto xg = data["grid_vars"]["x_g"].get<std::vector<double>>();
    const auto yg = data["grid_vars"]["y_g"].get<std::vector<double>>();
    const auto bc_x = data["node_info"]["bc_x"].get<std::vector<int>>();
    const auto bc_y = data["node_info"]["bc_y"].get<std::vector<int>>();
    const double right = *std::max_element(xg.begin(), xg.end());
    std::vector<std::size_t> fixed;
    for (std::size_t i = 0; i < xg.size(); ++i) {
        if (bc_x[i] || bc_y[i]) fixed.push_back(i);
        if (yg[i] == 0.0) EXPECT_TRUE(bc_x[i] && bc_y[i]);
    }
    for (std::size_t p = 0; p < x.size(); ++p) {
        if (body[p] == 1) {
            for (std::size_t i : fixed)
                ASSERT_FALSE(std::abs(xg[i] - x[p]) < h && std::abs(yg[i] - y[p]) < h);
        } else if (x[p] < h || x[p] > right - h) {  // on a side: both nodes of the cell are held
            const std::size_t ny = data["grid_properties"]["ny"].get<std::size_t>();
            const std::size_t column = x[p] < h ? 0 : xg.size() - (ny + 1);
            const std::size_t row = static_cast<std::size_t>(y[p] / h);
            ASSERT_TRUE(bc_x[column + row] && bc_x[column + row + 1]);
        }
    }
}

INSTANTIATE_TEST_SUITE_P(Specification, CaseFile, testing::ValuesIn(cases),
                         [](const auto& info) {
                             std::string name = info.param.name;
                             std::replace(name.begin(), name.end(), '-', 'm');
                             std::replace(name.begin(), name.end(), '+', 'p');
                             return name;
                         });

}  // namespace

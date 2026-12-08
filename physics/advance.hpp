#pragma once

#include "physics/mesh.hpp"

namespace thermal {

struct StepResult {
    std::vector<double> temperatures;
    std::vector<double> fluid_temperatures;
    unsigned iterations{};
    double residual_watts{};
};

StepResult advance_field(const Mesh& mesh, const Loads& loads,
                         const std::vector<double>& previous, Tick duration);

}

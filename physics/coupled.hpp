#pragma once

#include "physics/advance.hpp"
#include "physics/fluid.hpp"

#include <vector>

namespace thermal {

// Monolithic backward-Euler advance of the solid field together with every
// fluid segment of the shared loops. Solid-fluid wall links and directed
// upwind advection are assembled into one implicit step, so the two cooling
// edges and all liquid temperatures are mutually consistent at the new time.
StepResult advance_coupled(const Mesh& mesh, const Loads& loads,
                           const FluidCircuit& circuit,
                           const std::vector<double>& previous_solid,
                           const std::vector<double>& previous_fluid,
                           Tick duration);

} // namespace thermal

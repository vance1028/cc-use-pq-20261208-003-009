#pragma once

#include "plans/plan.hpp"
#include "physics/mesh.hpp"

#include <cstddef>
#include <vector>

namespace thermal {

constexpr std::size_t no_fluid_node = static_cast<std::size_t>(-1);

enum class FlowEdgeKind { inlet, internal, outlet };

// One directed advective edge of a loop. Coefficient k is the enthalpy
// heat-capacity rate in W/K: |q| times the volumetric heat capacity of the
// stream's source segment (the receiving segment for the system inlet).
struct FlowEdge {
    FlowEdgeKind kind{};
    std::size_t from{}; // source fluid node for internal/outlet edges
    std::size_t to{};   // destination fluid node for inlet/internal edges
    double k{};
    double temperature{}; // prescribed inlet temperature for inlet edges
    std::size_t loop{};
};

struct LoopPort {
    std::size_t loop{};
    double q{};
    double inlet_temperature{};
    std::size_t inlet_node{};
    std::size_t outlet_node{};
};

// Per-phase linear description of every fluid node and every flow path.
// The same coefficients drive the coupled solve and the energy ledger.
struct FluidCircuit {
    std::vector<double> heat_capacity; // C_f = volume * volumetric capacity, J/K
    std::vector<std::size_t> wall_fluid; // Mesh.walls index -> fluid node, no_fluid_node otherwise
    std::vector<double> wall_conductance; // combined solid-half + film conductance, W/K
    std::vector<FlowEdge> edges;
    std::vector<LoopPort> ports;
};

double fluid_heat_capacity(const FluidDecl& fluid) noexcept;
std::vector<double> initial_fluid(const Plan& plan);
std::vector<double> fluid_inventory(const Plan& plan,
                                    const std::vector<double>& temperatures);

FluidCircuit build_fluid_circuit(const Plan& plan, const Mesh& mesh, std::size_t phase);

const char* flow_direction_name(double q) noexcept;

} // namespace thermal

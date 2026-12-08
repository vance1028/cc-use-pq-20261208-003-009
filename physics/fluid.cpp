#include "physics/fluid.hpp"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace thermal {

double fluid_heat_capacity(const FluidDecl& fluid) noexcept {
    return fluid.volume * fluid.volumetric_capacity;
}

std::vector<double> initial_fluid(const Plan& plan) {
    std::vector<double> temperatures;
    temperatures.reserve(plan.fluids.size());
    for (const auto& fluid : plan.fluids) {
        temperatures.push_back(fluid.initial);
    }
    return temperatures;
}

std::vector<double> fluid_inventory(const Plan& plan,
                                   const std::vector<double>& temperatures) {
    if (temperatures.size() != plan.fluids.size()) {
        throw std::logic_error("fluid temperature count does not match plan");
    }
    std::vector<double> inventory;
    inventory.reserve(plan.fluids.size());
    for (std::size_t f = 0; f < plan.fluids.size(); ++f) {
        inventory.push_back(fluid_heat_capacity(plan.fluids[f]) *
                            (temperatures[f] - reference_temperature));
    }
    return inventory;
}

const char* flow_direction_name(double q) noexcept {
    if (q > 0.0) {
        return "forward";
    }
    if (q < 0.0) {
        return "reverse";
    }
    return "stopped";
}

FluidCircuit build_fluid_circuit(const Plan& plan, const Mesh& mesh, std::size_t phase_index) {
    const auto& phase = plan.phases.at(phase_index);
    const auto m = plan.fluids.size();
    FluidCircuit circuit;
    circuit.heat_capacity.resize(m);
    for (std::size_t f = 0; f < m; ++f) {
        circuit.heat_capacity[f] = fluid_heat_capacity(plan.fluids[f]);
    }

    circuit.wall_fluid.assign(mesh.walls.size(), no_fluid_node);
    circuit.wall_conductance.assign(mesh.walls.size(), 0.0);
    for (std::size_t w = 0; w < mesh.walls.size(); ++w) {
        const auto& face = mesh.walls[w];
        for (std::size_t f = 0; f < m; ++f) {
            if (plan.fluids[f].patch_id != face.patch) {
                continue;
            }
            if (circuit.wall_fluid[w] != no_fluid_node) {
                throw std::logic_error("wall face linked to two fluid segments");
            }
            // Same series-resistance treatment as a convection boundary:
            // solid half-cell conduction in series with the liquid film.
            const double film_conductance = face.area * plan.fluids[f].film;
            circuit.wall_fluid[w] = f;
            circuit.wall_conductance[w] =
                1.0 / (1.0 / face.conduction + 1.0 / film_conductance);
        }
    }

    for (std::size_t l = 0; l < plan.loops.size(); ++l) {
        const auto& loop = plan.loops[l];
        if (loop.fluid_ids.size() != loop.fluids.size() || phase.flows.size() != plan.loops.size()) {
            throw std::logic_error("loop topology or flow schedule was not compiled");
        }
        const double q = phase.flows[l].q;
        const double inlet_temperature = phase.flows[l].inlet;
        const auto& chain = loop.fluid_ids;
        const auto count = chain.size();

        LoopPort port;
        port.loop = l;
        port.q = q;
        port.inlet_temperature = inlet_temperature;
        port.inlet_node = chain.front();
        port.outlet_node = chain.back();

        if (q == 0.0) {
            // Pump stopped: no advective edges. Each segment keeps its own
            // inventory and only the wall couplings remain active.
            circuit.ports.push_back(port);
            continue;
        }

        // Path nodes in flow order. Positive q follows the declared order;
        // negative q traverses it backwards.
        std::vector<std::size_t> path(count);
        if (q > 0.0) {
            for (std::size_t j = 0; j < count; ++j) {
                path[j] = chain[j];
            }
        } else {
            for (std::size_t j = 0; j < count; ++j) {
                path[j] = chain[count - 1 - j];
            }
        }
        const double rate = std::abs(q);
        const auto capacity_rate = [&](std::size_t node) {
            return rate * plan.fluids[node].volumetric_capacity;
        };

        FlowEdge inlet;
        inlet.kind = FlowEdgeKind::inlet;
        inlet.to = path.front();
        inlet.k = capacity_rate(path.front());
        inlet.temperature = inlet_temperature;
        inlet.loop = l;
        circuit.edges.push_back(inlet);
        port.inlet_node = path.front();
        port.outlet_node = path.back();

        for (std::size_t j = 0; j + 1 < count; ++j) {
            FlowEdge link;
            link.kind = FlowEdgeKind::internal;
            link.from = path[j];
            link.to = path[j + 1];
            link.k = capacity_rate(path[j]); // stream carries the source segment's capacity
            link.loop = l;
            circuit.edges.push_back(link);
        }

        FlowEdge outlet;
        outlet.kind = FlowEdgeKind::outlet;
        outlet.from = path.back();
        outlet.k = capacity_rate(path.back());
        outlet.loop = l;
        circuit.edges.push_back(outlet);

        circuit.ports.push_back(port);
    }
    return circuit;
}

} // namespace thermal

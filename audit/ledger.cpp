#include "audit/ledger.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace thermal {
namespace {

void sample(const Plan& plan, const std::vector<double>& field, Tick time,
            Tick weighted_duration, std::vector<ZoneSummary>& summary) {
    for (std::size_t i = 0; i < field.size(); ++i) {
        const auto id = plan.cell_zones[i];
        auto& zone = summary[id];
        const auto value = field[i];
        if (value > zone.maximum) {
            zone.maximum = value;
            zone.hottest_cell = i;
            zone.maximum_at = time;
        }
        if (value > plan.zones[id].limit) {
            if (zone.first_over == -1) {
                zone.first_over = time;
            }
            zone.cell_ms_over += static_cast<std::uint64_t>(weighted_duration);
        }
    }
}

struct TransferTotals {
    explicit TransferTotals(const Plan& plan)
        : generated(plan.zones.size()), boundary(plan.zones.size()),
          exchange(plan.zones.size()), patches(plan.patches.size()) {}
    std::vector<long double> generated;
    std::vector<long double> boundary;
    std::vector<long double> exchange;
    std::vector<long double> patches;
};

TransferTotals integrate_transfers(const Plan& plan, const Mesh& mesh, const Loads& loads,
                                   const std::vector<double>& field, Tick elapsed) {
    TransferTotals heat(plan);
    const auto dt = seconds(elapsed);
    for (std::size_t i = 0; i < field.size(); ++i) {
        heat.generated[plan.cell_zones[i]] += dt * loads.source_watts[i];
    }
    for (std::size_t i = 0; i < mesh.walls.size(); ++i) {
        const auto& face = mesh.walls[i];
        const auto energy = dt * loads.wall_laws[i].incoming(field[face.cell]);
        heat.boundary[plan.cell_zones[face.cell]] += energy;
        heat.patches[face.patch] += energy;
    }
    for (const auto& link : mesh.contacts) {
        const auto a = plan.cell_zones[link.a];
        const auto b = plan.cell_zones[link.b];
        if (a != b) {
            const auto into_a = dt * link.conductance * (field[link.b] - field[link.a]);
            heat.exchange[a] += into_a;
            heat.exchange[b] -= into_a;
        }
    }
    return heat;
}

bool close(double a, double b, double scale) {
    return std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= 2e-8 * scale + 1e-8;
}

void check_totals(const PhaseSummary& phase) {
    long double patch_total = 0;
    long double zone_boundary = 0;
    long double zone_exchange = 0;
    double scale = 0;
    for (auto transfer : phase.patch_heat) {
        patch_total += transfer;
        scale += std::abs(transfer);
    }
    for (const auto& summary : phase.zones) {
        const auto& h = summary.heat;
        if (!balances(h) || h.generated < 0) {
            throw std::runtime_error("zone energy does not balance");
        }
        zone_boundary += h.boundary;
        zone_exchange += h.exchange;
        scale += std::abs(h.exchange) + std::abs(h.boundary);
    }
    if (!close(static_cast<double>(patch_total), static_cast<double>(zone_boundary), scale) ||
        !close(static_cast<double>(zone_exchange), 0, scale)) {
        throw std::runtime_error("patch or inter-zone heat ledger does not reconcile");
    }
}

void validate_zone(const Plan& plan, const PhaseSummary& frame, std::size_t id, std::size_t cells) {
    const auto& zone = frame.zones[id];
    const auto scheduled = [&](Tick clock) {
        return clock >= frame.begin && clock <= frame.end &&
               (clock == frame.end || (clock - frame.begin) % plan.step == 0);
    };
    if (!std::isfinite(zone.maximum) || zone.maximum <= 0 ||
        zone.hottest_cell >= plan.grid.size() || plan.cell_zones[zone.hottest_cell] != id ||
        !scheduled(zone.maximum_at) || (zone.first_over != -1 && !scheduled(zone.first_over)) ||
        zone.cell_ms_over > cells * static_cast<std::uint64_t>(frame.end - frame.begin)) {
        throw std::runtime_error("invalid historical temperature or exposure");
    }
    const auto limit = plan.zones[id].limit;
    if ((zone.maximum > limit) != (zone.first_over != -1) ||
        (zone.first_over != -1 && zone.first_over > zone.maximum_at) ||
        (zone.first_over == -1 && zone.cell_ms_over != 0)) {
        throw std::runtime_error("historical temperature and exposure disagree");
    }
}

void verify_inventory(double observed, double expected) {
    if (!close(observed, expected, std::max(std::abs(observed), std::abs(expected)))) {
        throw std::runtime_error("stored heat inventory does not match the phase boundary");
    }
}

void verify_prescribed_patch(const Plan& plan, std::size_t id, const Boundary& law,
                             Tick duration, double energy) {
    if (law.kind == BoundaryKind::insulated && energy != 0) {
        throw std::runtime_error("insulated patch has nonzero transfer");
    }
    if (law.kind == BoundaryKind::flux) {
        const auto& patch = plan.patches[id];
        const auto side = patch.side;
        const auto face_width = (side == Side::west || side == Side::east)
            ? plan.grid.dy() : plan.grid.dx();
        const double expected = law.value * face_width * plan.grid.depth *
                                static_cast<double>(patch.end - patch.begin) * seconds(duration);
        if (!close(energy, expected, std::abs(expected))) {
            throw std::runtime_error("prescribed heat flux does not match the patch ledger");
        }
    }
}

void verify_terminal_sample(const Plan& plan, const std::vector<double>& field,
                            const PhaseSummary& frame) {
    for (std::size_t i = 0; i < field.size(); ++i) {
        const auto& zone = frame.zones[plan.cell_zones[i]];
        if (field[i] > zone.maximum ||
            (frame.end == zone.maximum_at && i == zone.hottest_cell && field[i] != zone.maximum)) {
            throw std::runtime_error("last field and historical hotspot disagree");
        }
    }
}

}

bool balances(const HeatBalance& tally) noexcept {
    const auto scale = std::abs(tally.start) + std::abs(tally.end) + std::abs(tally.generated)
                     + std::abs(tally.boundary) + std::abs(tally.exchange);
    return std::isfinite(scale) && close(tally.error(), 0, scale);
}

bool fluid_balances(const FluidBalance& tally) noexcept {
    const auto scale = std::abs(tally.start) + std::abs(tally.end)
                     + std::abs(tally.solid_exchange) + std::abs(tally.flow_in)
                     + std::abs(tally.flow_out);
    return std::isfinite(scale) && close(tally.error(), 0, scale);
}

std::vector<double> zone_inventory(const Plan& plan, const Mesh& mesh, const std::vector<double>& field) {
    std::vector<long double> sums(plan.zones.size());
    for (std::size_t i = 0; i < field.size(); ++i) {
        sums[plan.cell_zones[i]] += static_cast<long double>(mesh.capacities[i]) *
                                  (static_cast<long double>(field[i]) - reference_temperature);
    }
    return {sums.begin(), sums.end()};
}

void sample_fluids(const std::vector<double>& fluid, Tick time,
                    std::vector<FluidSummary>& summaries) {
    for (std::size_t f = 0; f < fluid.size(); ++f) {
        auto& summary = summaries[f];
        if (fluid[f] > summary.maximum) {
            summary.maximum = fluid[f];
            summary.maximum_at = time;
        }
    }
}

PhaseSummary open_phase(const Plan& plan, const Mesh& mesh, std::size_t phase_index,
                        Tick begin, const std::vector<double>& field,
                        const std::vector<double>& fluid) {
    PhaseSummary summary;
    summary.begin = begin;
    summary.end = begin;
    summary.zones.resize(plan.zones.size());
    summary.patch_heat.resize(plan.patches.size());
    const auto inventory = zone_inventory(plan, mesh, field);
    for (std::size_t id = 0; id < inventory.size(); ++id) {
        summary.zones[id].heat.start = inventory[id];
        summary.zones[id].heat.end = inventory[id];
    }
    sample(plan, field, begin, 0, summary.zones);

    summary.fluids.resize(plan.fluids.size());
    const auto fluid_inventory_values = fluid_inventory(plan, fluid);
    for (std::size_t f = 0; f < plan.fluids.size(); ++f) {
        summary.fluids[f].heat.start = fluid_inventory_values[f];
        summary.fluids[f].heat.end = fluid_inventory_values[f];
    }
    sample_fluids(fluid, begin, summary.fluids);

    summary.loops.resize(plan.loops.size());
    const auto& duty = plan.phases.at(phase_index);
    for (std::size_t l = 0; l < plan.loops.size(); ++l) {
        auto& loop = summary.loops[l];
        loop.loop_id = l;
        loop.q = duty.flows[l].q;
        loop.inlet = duty.flows[l].inlet;
        loop.direction = flow_direction_name(loop.q);
    }
    return summary;
}

void record_step(const Plan& plan, const Mesh& mesh, const Loads& loads, Tick end,
                 const std::vector<double>& old, const StepResult& result, PhaseSummary& phase) {
    if (end <= phase.end || old.size() != plan.grid.size() ||
        result.temperatures.size() != plan.grid.size()) {
        throw std::logic_error("invalid ledger step");
    }
    const auto elapsed = end - phase.end;
    const auto& field = result.temperatures;
    const auto before = zone_inventory(plan, mesh, old);
    const auto after = zone_inventory(plan, mesh, field);
    const auto transfers = integrate_transfers(plan, mesh, loads, field, elapsed);

    // Commit the sample only after each local balance passes, including the
    // opposite signs for energy exchanged by a pair of material zones.
    std::vector<HeatBalance> step;
    step.reserve(plan.zones.size());
    for (std::size_t z = 0; z < plan.zones.size(); ++z) {
        step.push_back({before[z], after[z], static_cast<double>(transfers.generated[z]),
                        static_cast<double>(transfers.boundary[z]), static_cast<double>(transfers.exchange[z])});
        if (!balances(step.back())) {
            throw std::runtime_error("step energy imbalance in zone " + plan.zones[z].name);
        }
    }
    for (std::size_t z = 0; z < step.size(); ++z) {
        auto& total = phase.zones[z].heat;
        total.end = step[z].end;
        total.generated += step[z].generated;
        total.boundary += step[z].boundary;
        total.exchange += step[z].exchange;
    }
    for (std::size_t p = 0; p < phase.patch_heat.size(); ++p) {
        phase.patch_heat[p] += static_cast<double>(transfers.patches[p]);
    }
    sample(plan, field, end, elapsed, phase.zones);
    phase.end = end;
    ++phase.steps;
    phase.max_iterations = std::max(phase.max_iterations, result.iterations);
    phase.max_residual = std::max(phase.max_residual, result.residual_watts);
}

void record_coupled_step(const Plan& plan, const Mesh& mesh, const Loads& loads,
                         const FluidCircuit& circuit, Tick end,
                         const std::vector<double>& old_solid,
                         const std::vector<double>& old_fluid,
                         const StepResult& result, PhaseSummary& phase) {
    if (end <= phase.end || old_solid.size() != plan.grid.size() ||
        result.temperatures.size() != plan.grid.size() ||
        old_fluid.size() != plan.fluids.size() ||
        result.fluid_temperatures.size() != plan.fluids.size() ||
        phase.zones.size() != plan.zones.size() ||
        phase.patch_heat.size() != plan.patches.size() ||
        phase.fluids.size() != plan.fluids.size() ||
        phase.loops.size() != plan.loops.size() ||
        circuit.wall_fluid.size() != mesh.walls.size()) {
        throw std::logic_error("invalid coupled ledger step");
    }
    const auto elapsed = end - phase.end;
    const double dt = seconds(elapsed);
    const auto& field = result.temperatures;
    const auto& fluid = result.fluid_temperatures;

    const auto before = zone_inventory(plan, mesh, old_solid);
    const auto after = zone_inventory(plan, mesh, field);
    const auto fluid_before = fluid_inventory(plan, old_fluid);
    const auto fluid_after = fluid_inventory(plan, fluid);

    std::vector<long double> generated(plan.zones.size(), 0);
    std::vector<long double> boundary(plan.zones.size(), 0);
    std::vector<long double> exchange(plan.zones.size(), 0);
    std::vector<long double> patches(plan.patches.size(), 0);
    std::vector<long double> solid_exchange(plan.fluids.size(), 0);
    std::vector<long double> adv_in(plan.fluids.size(), 0);
    std::vector<long double> adv_out(plan.fluids.size(), 0);
    std::vector<long double> loop_flow_in(plan.loops.size(), 0);
    std::vector<long double> loop_flow_out(plan.loops.size(), 0);

    for (std::size_t i = 0; i < field.size(); ++i) {
        generated[plan.cell_zones[i]] += dt * loads.source_watts[i];
    }
    for (const auto& link : mesh.contacts) {
        const auto a = plan.cell_zones[link.a];
        const auto b = plan.cell_zones[link.b];
        if (a != b) {
            const auto into_a = dt * link.conductance * (field[link.b] - field[link.a]);
            exchange[a] += into_a;
            exchange[b] -= into_a;
        }
    }
    for (std::size_t w = 0; w < mesh.walls.size(); ++w) {
        const auto& face = mesh.walls[w];
        const auto zone = plan.cell_zones[face.cell];
        const auto node = circuit.wall_fluid[w];
        if (node == no_fluid_node) {
            const auto energy = dt * loads.wall_laws[w].incoming(field[face.cell]);
            boundary[zone] += energy;
            patches[face.patch] += energy;
        } else {
            const double g = circuit.wall_conductance[w];
            // Energy into the solid face; the fluid receives the opposite.
            const auto into_solid = dt * g * (fluid[node] - field[face.cell]);
            boundary[zone] += into_solid;
            patches[face.patch] += into_solid;
            solid_exchange[node] -= into_solid;
        }
    }
    for (const FlowEdge& edge : circuit.edges) {
        switch (edge.kind) {
        case FlowEdgeKind::inlet: {
            const auto energy = dt * edge.k * edge.temperature;
            adv_in[edge.to] += energy;
            loop_flow_in[edge.loop] += energy;
            break;
        }
        case FlowEdgeKind::internal: {
            const auto energy = dt * edge.k * fluid[edge.from];
            adv_out[edge.from] += energy;
            adv_in[edge.to] += energy;
            break;
        }
        case FlowEdgeKind::outlet: {
            const auto energy = dt * edge.k * fluid[edge.from];
            adv_out[edge.from] += energy;
            loop_flow_out[edge.loop] += energy;
            break;
        }
        }
    }

    std::vector<HeatBalance> step;
    step.reserve(plan.zones.size());
    for (std::size_t z = 0; z < plan.zones.size(); ++z) {
        step.push_back({before[z], after[z], static_cast<double>(generated[z]),
                        static_cast<double>(boundary[z]), static_cast<double>(exchange[z])});
        if (!balances(step.back())) {
            throw std::runtime_error("step energy imbalance in zone " + plan.zones[z].name);
        }
    }
    for (std::size_t z = 0; z < step.size(); ++z) {
        auto& total = phase.zones[z].heat;
        total.end = step[z].end;
        total.generated += step[z].generated;
        total.boundary += step[z].boundary;
        total.exchange += step[z].exchange;
    }
    for (std::size_t p = 0; p < phase.patch_heat.size(); ++p) {
        phase.patch_heat[p] += static_cast<double>(patches[p]);
    }
    for (std::size_t f = 0; f < plan.fluids.size(); ++f) {
        const FluidBalance step_balance{fluid_before[f], fluid_after[f],
                                        static_cast<double>(solid_exchange[f]),
                                        static_cast<double>(adv_in[f]),
                                        static_cast<double>(adv_out[f])};
        if (!fluid_balances(step_balance)) {
            throw std::runtime_error("step energy imbalance in fluid segment " + plan.fluids[f].name);
        }
        auto& total = phase.fluids[f].heat;
        total.end = step_balance.end;
        total.solid_exchange += step_balance.solid_exchange;
        total.flow_in += step_balance.flow_in;
        total.flow_out += step_balance.flow_out;
    }
    for (std::size_t l = 0; l < plan.loops.size(); ++l) {
        phase.loops[l].flow_in_J += static_cast<double>(loop_flow_in[l]);
        phase.loops[l].flow_out_J += static_cast<double>(loop_flow_out[l]);
    }
    for (const LoopPort& port : circuit.ports) {
        if (port.q != 0.0) {
            phase.loops[port.loop].outlet_K = fluid[port.outlet_node];
        }
    }

    sample(plan, field, end, elapsed, phase.zones);
    sample_fluids(fluid, end, phase.fluids);
    phase.end = end;
    ++phase.steps;
    phase.max_iterations = std::max(phase.max_iterations, result.iterations);
    phase.max_residual = std::max(phase.max_residual, result.residual_watts);
}

SystemTotals system_totals(const Plan& plan, std::size_t phase_index, const PhaseSummary& frame) {
    SystemTotals totals;
    for (const auto& zone : frame.zones) {
        totals.solid_start += zone.heat.start;
        totals.solid_end += zone.heat.end;
        totals.generated += zone.heat.generated;
    }
    for (const auto& fluid : frame.fluids) {
        totals.fluid_start += fluid.heat.start;
        totals.fluid_end += fluid.heat.end;
        totals.solid_fluid_exchange += fluid.heat.solid_exchange;
    }
    for (const auto& loop : frame.loops) {
        totals.flow_in += loop.flow_in_J;
        totals.flow_out += loop.flow_out_J;
    }
    for (std::size_t p = 0; p < frame.patch_heat.size(); ++p) {
        if (plan.phases[phase_index].boundaries[p].kind != BoundaryKind::fluid) {
            totals.external_boundary += frame.patch_heat[p];
        }
    }
    totals.error = (totals.solid_end - totals.solid_start)
                 + (totals.fluid_end - totals.fluid_start)
                 - totals.generated - totals.external_boundary
                 - (totals.flow_in - totals.flow_out);
    return totals;
}

void validate_completed_phase(const Plan& plan, std::size_t index, const PhaseSummary& frame) {
    const auto& phase = plan.phases.at(index);
    const auto duration = phase.duration;
    const auto steps = static_cast<std::uint64_t>((duration + plan.step - 1) / plan.step);
    if (frame.end != plan.phase_ends[index] || frame.begin != frame.end - duration ||
        frame.steps != steps || frame.max_iterations > 4000 || frame.max_residual < 0 ||
        !std::isfinite(frame.max_residual) || frame.zones.size() != plan.zones.size() ||
        frame.patch_heat.size() != plan.patches.size() ||
        frame.fluids.size() != plan.fluids.size() || frame.loops.size() != plan.loops.size()) {
        throw std::runtime_error("invalid completed phase in history");
    }
    check_totals(frame);
    for (std::size_t z = 0; z < plan.zones.size(); ++z) {
        const auto& bounds = plan.zones[z];
        const auto cells = (bounds.x1 - bounds.x0) * (bounds.y1 - bounds.y0);
        validate_zone(plan, frame, z, cells);
        const double expected = phase.sources[z] * plan.grid.volume() *
                                static_cast<double>(cells) * seconds(duration);
        verify_inventory(frame.zones[z].heat.generated, expected);
    }
    for (std::size_t p = 0; p < phase.boundaries.size(); ++p) {
        verify_prescribed_patch(plan, p, phase.boundaries[p], duration, frame.patch_heat[p]);
    }

    for (std::size_t f = 0; f < plan.fluids.size(); ++f) {
        const auto& summary = frame.fluids[f];
        if (!fluid_balances(summary.heat) || !std::isfinite(summary.maximum) || summary.maximum <= 0 ||
            summary.maximum_at < frame.begin || summary.maximum_at > frame.end) {
            throw std::runtime_error("fluid segment ledger does not reconcile: " + plan.fluids[f].name);
        }
        const auto patch_id = plan.fluids[f].patch_id;
        const double scale = std::abs(frame.patch_heat[patch_id]) + std::abs(summary.heat.solid_exchange);
        if (!close(frame.patch_heat[patch_id] + summary.heat.solid_exchange, 0.0, scale)) {
            throw std::runtime_error("solid-liquid exchange does not cancel at patch " +
                                     plan.patches[patch_id].name);
        }
    }
    for (std::size_t l = 0; l < plan.loops.size(); ++l) {
        const auto& loop = frame.loops[l];
        const auto& schedule = phase.flows[l];
        if (loop.loop_id != l || loop.direction != flow_direction_name(schedule.q) ||
            std::abs(loop.q - schedule.q) > 1e-12 * std::max(1.0, std::abs(schedule.q)) ||
            std::abs(loop.inlet - schedule.inlet) > 1e-12 * std::max(1.0, schedule.inlet) ||
            loop.flow_in_J < 0 || loop.flow_out_J < 0 ||
            !std::isfinite(loop.flow_in_J) || !std::isfinite(loop.flow_out_J)) {
            throw std::runtime_error("loop schedule or flow ledger disagrees with plan: " +
                                     plan.loops[l].name);
        }
        if (schedule.q == 0.0 && (loop.flow_in_J != 0.0 || loop.flow_out_J != 0.0 || loop.outlet_K != 0.0)) {
            throw std::runtime_error("stopped loop must have zero flow energy: " + plan.loops[l].name);
        }
    }
    const auto system = system_totals(plan, index, frame);
    const double system_scale = std::abs(system.solid_start) + std::abs(system.solid_end)
                             + std::abs(system.fluid_start) + std::abs(system.fluid_end)
                             + std::abs(system.generated) + std::abs(system.external_boundary)
                             + std::abs(system.solid_fluid_exchange)
                             + std::abs(system.flow_in) + std::abs(system.flow_out);
    if (!close(system.error, 0.0, system_scale)) {
        throw std::runtime_error("whole-system energy ledger does not reconcile");
    }
}

void validate_history(const Plan& plan, const Mesh& mesh, const std::vector<double>& field,
                      const std::vector<double>& fluid,
                      std::size_t next_phase, const std::vector<PhaseSummary>& history) {
    if (history.size() != next_phase || next_phase > plan.phases.size() || field.size() != plan.grid.size() ||
        fluid.size() != plan.fluids.size()) {
        throw std::runtime_error("history and phase cursor disagree");
    }
    for (double value : field) {
        if (!std::isfinite(value) || value <= 0) {
            throw std::runtime_error("invalid checkpoint temperature");
        }
    }
    for (double value : fluid) {
        if (!std::isfinite(value) || value <= 0) {
            throw std::runtime_error("invalid checkpoint fluid temperature");
        }
    }
    auto prior = zone_inventory(plan, mesh, initial_field(plan));
    auto prior_fluid = fluid_inventory(plan, initial_fluid(plan));
    for (std::size_t p = 0; p < next_phase; ++p) {
        const auto& frame = history[p];
        validate_completed_phase(plan, p, frame);
        for (std::size_t z = 0; z < plan.zones.size(); ++z) {
            verify_inventory(frame.zones[z].heat.start, prior[z]);
            prior[z] = frame.zones[z].heat.end;
        }
        for (std::size_t f = 0; f < plan.fluids.size(); ++f) {
            verify_inventory(frame.fluids[f].heat.start, prior_fluid[f]);
            prior_fluid[f] = frame.fluids[f].heat.end;
        }
    }
    const auto final = zone_inventory(plan, mesh, field);
    for (std::size_t z = 0; z < final.size(); ++z) {
        verify_inventory(final[z], prior[z]);
    }
    const auto final_fluid = fluid_inventory(plan, fluid);
    for (std::size_t f = 0; f < final_fluid.size(); ++f) {
        verify_inventory(final_fluid[f], prior_fluid[f]);
    }
    if (history.empty() && field != initial_field(plan)) {
        throw std::runtime_error("noninitial field at beginning of calendar");
    }
    if (history.empty() && fluid != initial_fluid(plan)) {
        throw std::runtime_error("noninitial fluid state at beginning of calendar");
    }
    if (!history.empty()) {
        verify_terminal_sample(plan, field, history.back());
    }
}

}

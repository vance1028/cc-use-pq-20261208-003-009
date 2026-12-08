#include "replay/run.hpp"

#include "physics/coupled.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace thermal {

ReplayState start(const Plan& plan) {
    return {0, initial_field(plan), initial_fluid(plan), {}};
}

std::size_t find_stop(const Plan& plan, const std::string& phase) {
    const auto found = std::find_if(plan.phases.begin(), plan.phases.end(),
        [&](const Phase& entry) { return entry.name == phase; });
    if (found == plan.phases.end()) {
        throw std::runtime_error("unknown stop phase: " + phase);
    }
    return static_cast<std::size_t>(found - plan.phases.begin()) + 1;
}

void replay_until(const Plan& plan, const Mesh& mesh, ReplayState& state, std::size_t stop_after) {
    validate_history(plan, mesh, state.field, state.fluid, state.next_phase, state.history);
    if (stop_after < state.next_phase || stop_after > plan.phases.size()) {
        throw std::runtime_error("stop phase precedes the checkpoint or is outside the calendar");
    }
    // Reserve before computing so committing a completed phase cannot fall
    // between updating the field and recording the phase summary.
    state.history.reserve(stop_after);
    const bool has_fluids = !plan.fluids.empty();
    while (state.next_phase < stop_after) {
        const auto phase = state.next_phase;
        const auto begin = phase == 0 ? 0 : plan.phase_ends[phase - 1];
        const auto end = plan.phase_ends[phase];
        const auto loads = build_loads(plan, mesh, phase);
        const auto circuit = has_fluids ? build_fluid_circuit(plan, mesh, phase) : FluidCircuit{};
        auto field = state.field;
        auto fluid = state.fluid;
        auto summary = open_phase(plan, mesh, phase, begin, field, fluid);
        for (Tick clock = begin; clock < end;) {
            const auto elapsed = std::min(plan.step, end - clock);
            try {
                if (has_fluids) {
                    auto result = advance_coupled(mesh, loads, circuit, field, fluid, elapsed);
                    record_coupled_step(plan, mesh, loads, circuit, clock + elapsed,
                                        field, fluid, result, summary);
                    field = std::move(result.temperatures);
                    fluid = std::move(result.fluid_temperatures);
                } else {
                    auto result = advance_field(mesh, loads, field, elapsed);
                    record_step(plan, mesh, loads, clock + elapsed, field, result, summary);
                    field = std::move(result.temperatures);
                }
            } catch (const std::runtime_error& error) {
                throw std::runtime_error("phase " + plan.phases[phase].name + " at " +
                    std::to_string(clock) + " ms: " + error.what());
            }
            clock += elapsed;
        }
        validate_completed_phase(plan, phase, summary);
        state.history.push_back(std::move(summary));
        state.field = std::move(field);
        state.fluid = std::move(fluid);
        ++state.next_phase;
    }
    validate_history(plan, mesh, state.field, state.fluid, state.next_phase, state.history);
}

} // namespace thermal

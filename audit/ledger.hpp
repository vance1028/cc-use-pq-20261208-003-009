#pragma once

#include "physics/advance.hpp"
#include "physics/fluid.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace thermal {

struct HeatBalance {
    double start{};
    double end{};
    double generated{};
    double boundary{};
    double exchange{};

    double change() const noexcept { return end - start; }
    double error() const noexcept { return change() - generated - boundary - exchange; }
};

struct ZoneSummary {
    HeatBalance heat;
    double maximum{};
    std::size_t hottest_cell{};
    Tick maximum_at{};
    Tick first_over{-1};
    std::uint64_t cell_ms_over{};
};

// Inventory and energy audit for one well-mixed liquid segment. All energies
// are cumulative over the phase in joules and use the same sign convention
// as the solid ledger: positive gains into the segment.
struct FluidBalance {
    double start{};       // inventory relative to reference_temperature at phase start
    double end{};         // inventory at phase end
    double solid_exchange{}; // heat received from contacted solid faces
    double flow_in{};     // advective enthalpy entering this segment
    double flow_out{};    // advective enthalpy leaving this segment

    double change() const noexcept { return end - start; }
    double error() const noexcept { return change() - solid_exchange - flow_in + flow_out; }
};

struct FluidSummary {
    FluidBalance heat;
    double maximum{};
    Tick maximum_at{};
};

struct LoopSummary {
    std::size_t loop_id{};
    double q{};               // scheduled signed flow, m^3/s
    double inlet{};           // scheduled inlet temperature, K
    std::string direction;    // forward | reverse | stopped
    double flow_in_J{};       // enthalpy crossing the system inlet into the loop
    double flow_out_J{};      // enthalpy crossing the system outlet out of the loop
    double outlet_K{};        // exit-segment temperature at phase end (0 when stopped)
};

struct PhaseSummary {
    Tick begin{};
    Tick end{};
    std::uint64_t steps{};
    unsigned max_iterations{};
    double max_residual{};
    std::vector<ZoneSummary> zones;
    std::vector<double> patch_heat;
    std::vector<FluidSummary> fluids;
    std::vector<LoopSummary> loops;
};

// Aggregated whole-system audit for one phase. solid_fluid_exchange is an
// internal transfer shown for reconciliation only and never part of the
// external balance.
struct SystemTotals {
    double solid_start{};
    double solid_end{};
    double fluid_start{};
    double fluid_end{};
    double generated{};
    double external_boundary{};
    double solid_fluid_exchange{};
    double flow_in{};
    double flow_out{};
    double error{};
};

bool balances(const HeatBalance& tally) noexcept;
bool fluid_balances(const FluidBalance& tally) noexcept;
std::vector<double> zone_inventory(const Plan& plan, const Mesh& mesh, const std::vector<double>& field);
PhaseSummary open_phase(const Plan& plan, const Mesh& mesh, std::size_t phase_index,
                        Tick begin, const std::vector<double>& field,
                        const std::vector<double>& fluid = {});
void record_step(const Plan& plan, const Mesh& mesh, const Loads& loads, Tick end,
                 const std::vector<double>& old, const StepResult& result, PhaseSummary& phase);
void record_coupled_step(const Plan& plan, const Mesh& mesh, const Loads& loads,
                         const FluidCircuit& circuit, Tick end,
                         const std::vector<double>& old_solid,
                         const std::vector<double>& old_fluid,
                         const StepResult& result, PhaseSummary& phase);
void validate_completed_phase(const Plan& plan, std::size_t index, const PhaseSummary& frame);
void validate_history(const Plan& plan, const Mesh& mesh, const std::vector<double>& field,
                      const std::vector<double>& fluid,
                      std::size_t next_phase, const std::vector<PhaseSummary>& history);
SystemTotals system_totals(const Plan& plan, std::size_t phase_index, const PhaseSummary& frame);

} // namespace thermal

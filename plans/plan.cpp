#include "plans/plan.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

namespace thermal {
namespace {

constexpr auto unassigned = std::numeric_limits<std::size_t>::max();
constexpr Tick max_time = 7 * 24 * 60 * 60 * 1000LL;
constexpr std::uint64_t max_work = 1000000000;

bool within(double value, double low, double high) {
    return std::isfinite(value) && value >= low && value <= high;
}

template<typename Records>
void unique_names(const Records& records, const char* kind) {
    std::set<std::string> names;
    for (const auto& record : records) {
        if (record.name.empty() || !names.insert(record.name).second) {
            throw std::runtime_error(std::string("missing or duplicate ") + kind + " name: " + record.name);
        }
    }
}

void assign_zones(Plan& plan) {
    const auto& grid = plan.grid;
    auto& cells = plan.cell_zones;
    cells.assign(grid.size(), unassigned);
    for (std::size_t id = 0; id < plan.zones.size(); ++id) {
        const auto& z = plan.zones[id];
        if (z.x0 >= z.x1 || z.x1 > grid.nx || z.y0 >= z.y1 || z.y1 > grid.ny) {
            throw std::runtime_error("empty or out-of-grid zone: " + z.name);
        }
        if (!within(z.kx, 0.001, 10000) || !within(z.ky, 0.001, 10000)
            || !within(z.capacity, 1, 1e9) || !within(z.initial, 1, 3000)
            || !within(z.limit, 1, 3000)) {
            throw std::runtime_error("zone properties outside supported range: " + z.name);
        }
        for (auto y = z.y0; y < z.y1; ++y) {
            for (auto x = z.x0; x < z.x1; ++x) {
                auto& owner = cells[grid.index(x, y)];
                if (owner != unassigned) {
                    throw std::runtime_error("overlapping zone: " + z.name);
                }
                owner = id;
            }
        }
    }
    if (std::find(cells.begin(), cells.end(), unassigned) != cells.end()) {
        throw std::runtime_error("zones do not cover the grid");
    }
}

void check_patches(const Plan& plan) {
    std::array<std::vector<bool>, 4> coverage;
    for (auto side : sides) {
        coverage[static_cast<std::size_t>(side)].resize(plan.grid.length(side));
    }
    for (const auto& patch : plan.patches) {
        auto& covered = coverage.at(static_cast<std::size_t>(patch.side));
        if (patch.begin >= patch.end || patch.end > covered.size()) {
            throw std::runtime_error("empty or out-of-grid patch: " + patch.name);
        }
        for (auto i = patch.begin; i < patch.end; ++i) {
            if (covered[i]) {
                throw std::runtime_error("overlapping boundary patch: " + patch.name);
            }
            covered[i] = true;
        }
    }
    for (auto side : sides) {
        const auto& covered = coverage[static_cast<std::size_t>(side)];
        if (std::find(covered.begin(), covered.end(), false) != covered.end()) {
            throw std::runtime_error(std::string("uncovered boundary: ") + side_name(side));
        }
    }
}

bool valid_boundary(const Boundary& bc) {
    switch (bc.kind) {
    case BoundaryKind::insulated:
        return bc.value == 0 && bc.coefficient == 0;
    case BoundaryKind::temperature:
        return within(bc.value, 1, 3000) && bc.coefficient == 0;
    case BoundaryKind::flux:
        return within(bc.value, -1e7, 1e7) && bc.coefficient == 0;
    case BoundaryKind::convection:
        return within(bc.value, 1, 3000) && within(bc.coefficient, 0.001, 1e6);
    case BoundaryKind::fluid:
        return bc.value == 0 && bc.coefficient == 0;
    }
    return false;
}

void check_fluids_and_loops(Plan& plan) {
    unique_names(plan.fluids, "fluid");
    unique_names(plan.loops, "loop");
    std::map<std::string, std::size_t> patch_ids;
    for (std::size_t p = 0; p < plan.patches.size(); ++p) {
        if (!patch_ids.emplace(plan.patches[p].name, p).second) {
            throw std::runtime_error("duplicate patch name: " + plan.patches[p].name);
        }
    }
    std::vector<std::size_t> patch_owner(plan.patches.size(), unassigned);
    for (std::size_t f = 0; f < plan.fluids.size(); ++f) {
        auto& fluid = plan.fluids[f];
        if (!within(fluid.volume, 1e-12, 1e9)
            || !within(fluid.volumetric_capacity, 1, 1e9)
            || !within(fluid.initial, 1, 3000)
            || !within(fluid.film, 0.001, 1e6)) {
            throw std::runtime_error("fluid properties outside supported range: " + fluid.name);
        }
        auto patch = patch_ids.find(fluid.patch);
        if (patch == patch_ids.end()) {
            throw std::runtime_error("fluid " + fluid.name + " references undeclared patch: " + fluid.patch);
        }
        fluid.patch_id = patch->second;
        if (patch_owner[fluid.patch_id] != unassigned) {
            throw std::runtime_error("patch " + fluid.patch + " is linked to more than one fluid");
        }
        patch_owner[fluid.patch_id] = f;
    }
    std::vector<std::size_t> fluid_owner(plan.fluids.size(), unassigned);
    for (std::size_t l = 0; l < plan.loops.size(); ++l) {
        auto& loop = plan.loops[l];
        if (loop.fluids.empty()) {
            throw std::runtime_error("loop " + loop.name + " must list at least one fluid");
        }
        loop.fluid_ids.clear();
        loop.fluid_ids.reserve(loop.fluids.size());
        for (const auto& name : loop.fluids) {
            auto it = std::find_if(plan.fluids.begin(), plan.fluids.end(),
                                   [&](const FluidDecl& fluid) { return fluid.name == name; });
            if (it == plan.fluids.end()) {
                throw std::runtime_error("loop " + loop.name + " references undeclared fluid: " + name);
            }
            const auto id = static_cast<std::size_t>(it - plan.fluids.begin());
            if (std::find(loop.fluid_ids.begin(), loop.fluid_ids.end(), id) != loop.fluid_ids.end()) {
                throw std::runtime_error("loop " + loop.name + " lists fluid twice: " + name);
            }
            if (fluid_owner[id] != unassigned) {
                throw std::runtime_error("fluid " + name + " belongs to more than one loop");
            }
            fluid_owner[id] = l;
            loop.fluid_ids.push_back(id);
        }
    }
    for (std::size_t f = 0; f < plan.fluids.size(); ++f) {
        if (fluid_owner[f] == unassigned) {
            throw std::runtime_error("fluid " + plan.fluids[f].name + " is not part of any loop");
        }
    }
}

void compile_calendar(Plan& plan) {
    plan.phase_ends.clear();
    Tick end = 0;
    std::uint64_t steps = 0;
    std::vector<std::size_t> patch_fluid(plan.patches.size(), unassigned);
    for (std::size_t f = 0; f < plan.fluids.size(); ++f) {
        patch_fluid[plan.fluids[f].patch_id] = f;
    }
    for (const auto& phase : plan.phases) {
        if (phase.duration <= 0 || phase.duration > max_time - end) {
            throw std::runtime_error("invalid phase duration: " + phase.name);
        }
        if (phase.sources.size() != plan.zones.size() || phase.boundaries.size() != plan.patches.size()) {
            throw std::runtime_error("phase does not describe every zone and patch: " + phase.name);
        }
        if (phase.flows.size() != plan.loops.size()) {
            throw std::runtime_error("phase does not schedule every loop: " + phase.name);
        }
        for (auto source : phase.sources) {
            if (!within(source, 0, 1e9)) {
                throw std::runtime_error("invalid heat source in phase: " + phase.name);
            }
        }
        for (const auto& boundary : phase.boundaries) {
            if (!valid_boundary(boundary)) {
                throw std::runtime_error("invalid boundary value in phase: " + phase.name);
            }
        }
        for (std::size_t p = 0; p < plan.patches.size(); ++p) {
            const bool linked = patch_fluid[p] != unassigned;
            const bool fluid_edge = phase.boundaries[p].kind == BoundaryKind::fluid;
            if (linked != fluid_edge) {
                throw std::runtime_error("phase " + phase.name + " must bind patch " +
                    plan.patches[p].name + " with the fluid boundary kind");
            }
        }
        for (std::size_t l = 0; l < plan.loops.size(); ++l) {
            const auto& flow = phase.flows[l];
            if (!within(flow.q, -1000.0, 1000.0) || !within(flow.inlet, 1, 3000)) {
                throw std::runtime_error("invalid flow schedule for loop " + plan.loops[l].name +
                                         " in phase " + phase.name);
            }
        }
        end += phase.duration;
        steps += (phase.duration + plan.step - 1) / plan.step;
        if (steps > max_work / plan.grid.size()) {
            throw std::runtime_error("planned cell-step budget exceeded");
        }
        plan.phase_ends.push_back(end);
    }
}

}

std::size_t Grid::length(Side side) const noexcept {
    return (side == Side::west || side == Side::east) ? ny : nx;
}

double seconds(Tick duration) noexcept {
    return static_cast<double>(duration) / 1000.0;
}

const char* side_name(Side side) noexcept {
    switch (side) {
    case Side::west: return "west";
    case Side::east: return "east";
    case Side::south: return "south";
    case Side::north: return "north";
    }
    return "unknown";
}

const char* boundary_name(BoundaryKind kind) noexcept {
    switch (kind) {
    case BoundaryKind::insulated: return "insulated";
    case BoundaryKind::temperature: return "temperature";
    case BoundaryKind::flux: return "flux";
    case BoundaryKind::convection: return "convection";
    case BoundaryKind::fluid: return "fluid";
    }
    return "unknown";
}

std::uint64_t checksum(const std::string& bytes) noexcept {
    std::uint64_t hash = 14695981039346656037ULL;
    for (unsigned char c : bytes) {
        hash ^= c;
        hash *= 1099511628211ULL;
    }
    return hash;
}

std::size_t Plan::phase_at(Tick clock) const {
    if (clock < 0 || clock >= duration()) {
        throw std::out_of_range("time outside run calendar");
    }
    return static_cast<std::size_t>(std::upper_bound(phase_ends.begin(), phase_ends.end(), clock)
                                    - phase_ends.begin());
}

void validate_plan(Plan& plan) {
    const auto& g = plan.grid;
    if (g.nx == 0 || g.ny == 0 || g.nx > max_cells / g.ny
        || !within(g.width, 0.001, 100) || !within(g.height, 0.001, 100)
        || !within(g.depth, 0.0001, 10)) {
        throw std::runtime_error("invalid grid dimensions");
    }
    if (plan.step < 1 || plan.step > max_time) {
        throw std::runtime_error("step must be positive and within run horizon limit");
    }
    if (plan.zones.empty() || plan.patches.empty() || plan.phases.empty()
        || plan.zones.size() > 256 || plan.patches.size() > 256 || plan.phases.size() > 256
        || plan.fluids.size() > 256 || plan.loops.size() > 256) {
        throw std::runtime_error("expected 1 to 256 zones, patches and phases; at most 256 fluids and loops");
    }
    unique_names(plan.zones, "zone");
    unique_names(plan.patches, "patch");
    unique_names(plan.phases, "phase");
    assign_zones(plan);
    check_patches(plan);
    check_fluids_and_loops(plan);
    compile_calendar(plan);
}

}

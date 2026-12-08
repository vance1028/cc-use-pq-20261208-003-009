#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <istream>
#include <string>
#include <vector>

namespace thermal {

using Tick = std::int64_t;

enum class Side : std::size_t { west, east, south, north };
enum class BoundaryKind { insulated, temperature, flux, convection, fluid };

constexpr std::array<Side, 4> sides{Side::west, Side::east, Side::south, Side::north};
constexpr double reference_temperature = 273.15;

struct Grid {
    std::size_t nx{};
    std::size_t ny{};
    double width{};
    double height{};
    double depth{};
    std::size_t size() const noexcept { return nx * ny; }
    std::size_t index(std::size_t i, std::size_t j) const noexcept { return j * nx + i; }
    double dx() const noexcept { return width / nx; }
    double dy() const noexcept { return height / ny; }
    double volume() const noexcept { return dx() * dy() * depth; }
    std::size_t length(Side side) const noexcept;
};

struct Zone {
    std::string name;
    std::size_t x0{}, x1{}, y0{}, y1{};
    double kx{}, ky{}, capacity{};
    double initial{}, limit{};
};

struct Patch {
    std::string name;
    Side side{};
    std::size_t begin{}, end{};
};

struct Boundary {
    BoundaryKind kind{};
    double value{};
    double coefficient{};
};

// One well-mixed liquid segment of the shared loop. Its total heat capacity
// is volume * volumetric_capacity. It exchanges heat through exactly one
// boundary patch with the liquid-side film coefficient film (W/m^2/K).
struct FluidDecl {
    std::string name;
    double volume{};              // m^3
    double volumetric_capacity{}; // J/m^3/K
    double initial{};              // K
    std::string patch;            // linked patch name
    double film{};                // W/m^2/K
    std::size_t patch_id{};       // resolved during validation
};

// Ordered chain of fluid segments in the positive flow direction:
// system inlet -> fluids[0] -> fluids[1] -> ... -> system outlet.
struct LoopDecl {
    std::string name;
    std::vector<std::string> fluids;
    std::vector<std::size_t> fluid_ids; // resolved during validation
};

// Per-phase loop duty. q is signed volumetric flow in m^3/s: q > 0 follows
// the declared chain order, q < 0 reverses it, q == 0 stops the pump while
// each segment keeps its inventory and keeps exchanging heat with its solid.
struct FlowSchedule {
    double q{};
    double inlet{}; // prescribed supply temperature at the loop inlet, K
};

struct Phase {
    std::string name;
    Tick duration{};
    std::vector<double> sources;
    std::vector<Boundary> boundaries;
    std::vector<FlowSchedule> flows{};
};

struct Plan {
    Grid grid;
    Tick step{};
    std::vector<Zone> zones;
    std::vector<Patch> patches;
    std::vector<FluidDecl> fluids;
    std::vector<LoopDecl> loops;
    std::vector<Phase> phases;
    std::vector<std::size_t> cell_zones;
    std::vector<Tick> phase_ends;
    std::uint64_t identity{};
    Tick duration() const noexcept { return phase_ends.back(); }
    std::size_t phase_at(Tick clock) const;
};

constexpr std::size_t max_cells = 262144;

double seconds(Tick duration) noexcept;
const char* side_name(Side side) noexcept;
const char* boundary_name(BoundaryKind kind) noexcept;
std::uint64_t checksum(const std::string& bytes) noexcept;
void validate_plan(Plan& plan);
Plan read_plan(std::istream& input);
Plan load_plan(const std::filesystem::path& path);

}

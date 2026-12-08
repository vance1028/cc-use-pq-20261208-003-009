#include "physics/coupled.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <stdexcept>
#include <string>

namespace thermal {
namespace {

using Vector = std::vector<double>;

long double inner_product(const Vector& left, const Vector& right) {
    long double sum = 0;
    for (std::size_t i = 0; i < left.size(); ++i) {
        sum += static_cast<long double>(left[i]) * right[i];
    }
    return sum;
}

double norm(const Vector& values) {
    return std::sqrt(static_cast<double>(inner_product(values, values)));
}

// Matrix-free BiCGSTAB with Jacobi row scaling. The coupled operator is
// non-symmetric whenever a loop has nonzero flow (directed upwind transport),
// so CG does not apply. The operator is a strictly diagonally dominant
// backward-Euler M-matrix because every node carries C/dt > 0 storage.
struct BiCgResult {
    Vector x;
    unsigned iterations{};
    double residual{};
};

BiCgResult solve_bicgstab(std::size_t n, const Vector& diagonal, const Vector& rhs,
                          const std::function<void(const Vector&, Vector&)>& apply) {
    for (double d : diagonal) {
        if (!std::isfinite(d) || d <= 0.0) {
            throw std::runtime_error("coupled solve lost positive diagonal");
        }
    }
    const double rhs_norm = norm(rhs);
    const double tolerance = std::max(1e-13, 1e-12 * rhs_norm);
    if (rhs_norm <= tolerance) {
        return {Vector(n, 0.0), 0, rhs_norm};
    }

    // Row scaling B = D^-1 A, c = D^-1 b; the unknown increments are unchanged.
    Vector scaled_rhs(n);
    for (std::size_t i = 0; i < n; ++i) {
        scaled_rhs[i] = rhs[i] / diagonal[i];
    }
    auto apply_scaled = [&](const Vector& x, Vector& out) {
        Vector raw(n);
        apply(x, raw);
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = raw[i] / diagonal[i];
        }
    };

    Vector x(n, 0.0), r(scaled_rhs), r_hat(scaled_rhs), p(scaled_rhs), v(n), s(n), t(n);
    const auto max_iterations = static_cast<unsigned>(std::min<std::size_t>(4000, 4 * n + 16));
    double rho = inner_product(r_hat, r);
    const double scaled_tolerance = std::max(1e-13, 1e-12 * norm(scaled_rhs));
    const double true_tolerance = std::max(1e-12, 1e-12 * rhs_norm);

    auto true_residual = [&](const Vector& candidate) {
        Vector ax(n);
        apply(candidate, ax);
        Vector residual(n);
        for (std::size_t i = 0; i < n; ++i) {
            residual[i] = rhs[i] - ax[i];
        }
        return norm(residual);
    };

    for (unsigned iteration = 1; iteration <= max_iterations; ++iteration) {
        apply_scaled(p, v);
        const double rho_hat_v = inner_product(r_hat, v);
        if (!std::isfinite(rho) || rho == 0.0 ||
            !std::isfinite(rho_hat_v) || rho_hat_v == 0.0) {
            throw std::runtime_error("coupled solve lost BiCGSTAB direction at iteration " +
                                    std::to_string(iteration));
        }
        const double alpha = rho / rho_hat_v;
        if (!std::isfinite(alpha)) {
            throw std::runtime_error("coupled solve produced non-finite step at iteration " +
                                    std::to_string(iteration));
        }
        for (std::size_t i = 0; i < n; ++i) {
            s[i] = r[i] - alpha * v[i];
        }
        if (norm(s) <= scaled_tolerance) {
            // The BiCG alpha step already reached the scaled residual target.
            Vector candidate = x;
            for (std::size_t i = 0; i < n; ++i) {
                candidate[i] += alpha * p[i];
            }
            const double residual = true_residual(candidate);
            if (residual <= true_tolerance) {
                return {std::move(candidate), iteration, residual};
            }
        }

        apply_scaled(s, t);
        const double t_dot_t = inner_product(t, t);
        const double t_dot_s = inner_product(t, s);
        if (!(t_dot_t > 0.0 && std::isfinite(t_dot_t) && std::isfinite(t_dot_s))) {
            // The smoothing direction vanished; the alpha-only step is the
            // only available update, so accept it when the true residual agrees.
            Vector candidate = x;
            for (std::size_t i = 0; i < n; ++i) {
                candidate[i] += alpha * p[i];
            }
            const double residual = true_residual(candidate);
            if (std::isfinite(residual) && residual <= std::max(1e-10, 1e-9 * rhs_norm)) {
                return {std::move(candidate), iteration, residual};
            }
            throw std::runtime_error("coupled solve lost BiCGSTAB smoothing at iteration " +
                                    std::to_string(iteration));
        }
        const double omega = t_dot_s / t_dot_t;
        if (!std::isfinite(omega)) {
            throw std::runtime_error("coupled solve produced non-finite smoothing at iteration " +
                                    std::to_string(iteration));
        }
        for (std::size_t i = 0; i < n; ++i) {
            x[i] += alpha * p[i] + omega * s[i];
            r[i] = s[i] - omega * t[i];
        }
        if (norm(r) <= scaled_tolerance) {
            const double residual = true_residual(x);
            if (residual <= true_tolerance) {
                return {std::move(x), iteration, residual};
            }
        }

        const double rho_new = inner_product(r_hat, r);
        if (!(std::isfinite(rho_new) && rho != 0.0)) {
            throw std::runtime_error("coupled solve lost BiCGSTAB recurrence");
        }
        const double beta = (rho_new / rho) * (alpha / omega);
        for (std::size_t i = 0; i < n; ++i) {
            p[i] = r[i] + beta * (p[i] - omega * v[i]);
        }
        rho = rho_new;
    }

    const double residual = true_residual(x);
    if (residual <= std::max(1e-10, 1e-9 * rhs_norm)) {
        return {std::move(x), max_iterations, residual};
    }
    throw std::runtime_error("coupled solve exceeded its iteration budget");
}

} // namespace

StepResult advance_coupled(const Mesh& mesh, const Loads& loads,
                           const FluidCircuit& circuit,
                           const std::vector<double>& previous_solid,
                           const std::vector<double>& previous_fluid,
                           Tick duration) {
    const auto solid_count = mesh.capacities.size();
    const auto fluid_count = circuit.heat_capacity.size();
    if (previous_solid.size() != solid_count || previous_fluid.size() != fluid_count ||
        loads.source_watts.size() != solid_count ||
        loads.wall_laws.size() != mesh.walls.size() ||
        circuit.wall_fluid.size() != mesh.walls.size() ||
        circuit.wall_conductance.size() != mesh.walls.size() || duration <= 0 ||
        fluid_count == 0) {
        throw std::logic_error("inconsistent coupled field, circuit or step");
    }

    const double dt = seconds(duration);
    const std::size_t n = solid_count + fluid_count;
    const auto fluid_index = [solid_count](std::size_t f) { return solid_count + f; };

    Vector storage(n), diagonal(n), rhs(n, 0.0);
    for (std::size_t i = 0; i < solid_count; ++i) {
        storage[i] = mesh.capacities[i] / dt;
        diagonal[i] = storage[i];
        rhs[i] = loads.source_watts[i];
    }
    for (std::size_t f = 0; f < fluid_count; ++f) {
        storage[fluid_index(f)] = circuit.heat_capacity[f] / dt;
        diagonal[fluid_index(f)] = storage[fluid_index(f)];
    }

    // Solid-solid material contacts: equal and opposite conductance links.
    for (const auto& contact : mesh.contacts) {
        const double power = contact.conductance *
                              (previous_solid[contact.b] - previous_solid[contact.a]);
        diagonal[contact.a] += contact.conductance;
        diagonal[contact.b] += contact.conductance;
        rhs[contact.a] += power;
        rhs[contact.b] -= power;
    }

    // Boundary faces: fixed external laws or solid-fluid coupling links.
    for (std::size_t w = 0; w < mesh.walls.size(); ++w) {
        const auto& face = mesh.walls[w];
        const auto cell = face.cell;
        const auto node = circuit.wall_fluid[w];
        if (node == no_fluid_node) {
            const auto& law = loads.wall_laws[w];
            diagonal[cell] += law.conductance;
            rhs[cell] += law.incoming(previous_solid[cell]);
        } else {
            const double g = circuit.wall_conductance[w];
            const auto f = fluid_index(node);
            diagonal[cell] += g;
            diagonal[f] += g;
            rhs[cell] += g * (previous_fluid[node] - previous_solid[cell]);
            rhs[f] += g * (previous_solid[cell] - previous_fluid[node]);
        }
    }

    // Directed upwind advection. Every edge contributes its old-state power
    // to the RHS and its increment derivative to the operator below.
    for (const FlowEdge& edge : circuit.edges) {
        switch (edge.kind) {
        case FlowEdgeKind::inlet:
            rhs[fluid_index(edge.to)] += edge.k * edge.temperature;
            break;
        case FlowEdgeKind::internal: {
            const auto from = fluid_index(edge.from);
            const auto to = fluid_index(edge.to);
            diagonal[from] += edge.k;
            rhs[from] -= edge.k * previous_fluid[edge.from];
            rhs[to] += edge.k * previous_fluid[edge.from];
            break;
        }
        case FlowEdgeKind::outlet: {
            const auto from = fluid_index(edge.from);
            diagonal[from] += edge.k;
            rhs[from] -= edge.k * previous_fluid[edge.from];
            break;
        }
        }
    }

    auto apply = [&](const Vector& x, Vector& out) {
        for (std::size_t i = 0; i < n; ++i) {
            out[i] = storage[i] * x[i];
        }
        for (const auto& contact : mesh.contacts) {
            const double term = contact.conductance * (x[contact.a] - x[contact.b]);
            out[contact.a] += term;
            out[contact.b] -= term;
        }
        for (std::size_t w = 0; w < mesh.walls.size(); ++w) {
            const auto& face = mesh.walls[w];
            const auto cell = face.cell;
            const auto node = circuit.wall_fluid[w];
            if (node == no_fluid_node) {
                out[cell] += loads.wall_laws[w].conductance * x[cell];
            } else {
                const double g = circuit.wall_conductance[w];
                const auto f = fluid_index(node);
                const double term = g * (x[cell] - x[f]);
                out[cell] += term;
                out[f] -= term;
            }
        }
        for (const FlowEdge& edge : circuit.edges) {
            switch (edge.kind) {
            case FlowEdgeKind::inlet:
                break; // fixed supply temperature: no increment derivative
            case FlowEdgeKind::internal:
                out[fluid_index(edge.from)] += edge.k * x[fluid_index(edge.from)];
                out[fluid_index(edge.to)] -= edge.k * x[fluid_index(edge.from)];
                break;
            case FlowEdgeKind::outlet:
                out[fluid_index(edge.from)] += edge.k * x[fluid_index(edge.from)];
                break;
            }
        }
    };

    auto solved = solve_bicgstab(n, diagonal, rhs, apply);

    StepResult result;
    result.temperatures.resize(solid_count);
    result.fluid_temperatures.resize(fluid_count);
    result.iterations = solved.iterations;
    result.residual_watts = solved.residual;
    for (std::size_t i = 0; i < solid_count; ++i) {
        result.temperatures[i] = previous_solid[i] + solved.x[i];
        if (!std::isfinite(result.temperatures[i]) || result.temperatures[i] <= 0.0) {
            throw std::runtime_error("computed non-physical solid temperature at cell " +
                                    std::to_string(i));
        }
    }
    for (std::size_t f = 0; f < fluid_count; ++f) {
        result.fluid_temperatures[f] = previous_fluid[f] + solved.x[fluid_index(f)];
        if (!std::isfinite(result.fluid_temperatures[f]) || result.fluid_temperatures[f] <= 0.0) {
            throw std::runtime_error("computed non-physical fluid temperature at segment " +
                                    std::to_string(f));
        }
    }
    return result;
}

} // namespace thermal

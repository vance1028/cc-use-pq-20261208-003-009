#include "tests/support.hpp"

#include "audit/report.hpp"
#include "replay/checkpoint.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifndef FIXTURE_DIR
#define FIXTURE_DIR "/workspace/fixtures"
#endif

namespace {
using namespace fixture;
using namespace thermal;

using DenseVector = std::vector<double>;

// Independent dense Gaussian elimination used only as a separate reference
// for the four-node (two solid cells + two fluid segments) one-step network.
DenseVector dense_solve(DenseVector matrix, DenseVector rhs) {
    const int n = static_cast<int>(rhs.size());
    for (int col = 0; col < n; ++col) {
        int pivot = col;
        for (int row = col + 1; row < n; ++row) {
            if (std::abs(matrix[row * n + col]) > std::abs(matrix[pivot * n + col])) {
                pivot = row;
            }
        }
        if (std::abs(matrix[pivot * n + col]) < 1e-14) {
            throw std::runtime_error("dense reference matrix is singular");
        }
        if (pivot != col) {
            for (int k = 0; k < n; ++k) {
                std::swap(matrix[col * n + k], matrix[pivot * n + k]);
            }
            std::swap(rhs[col], rhs[pivot]);
        }
        for (int row = col + 1; row < n; ++row) {
            const double factor = matrix[row * n + col] / matrix[col * n + col];
            for (int k = col; k < n; ++k) {
                matrix[row * n + k] -= factor * matrix[col * n + k];
            }
            rhs[row] -= factor * rhs[col];
        }
    }
    DenseVector x(n);
    for (int row = n - 1; row >= 0; --row) {
        double value = rhs[row];
        for (int k = row + 1; k < n; ++k) {
            value -= matrix[row * n + k] * x[k];
        }
        x[row] = value / matrix[row * n + row];
    }
    return x;
}

// 2x1 grid: cell a (west) and cell b (east), each 1 m^3. The west/east
// patches are wetted by fa/fb; the other two sides are insulated. With
// k=4 and film h=8 the series solid+film conductance of each cooling face
// is exactly 4 W/K, and the a-b material link is also 4 W/K.
std::string two_segment_plan(double q, double inlet, double ta0 = 340.0,
                             double tb0 = 310.0, double fa0 = 300.0,
                             double fb0 = 305.0, double source_a = 100.0) {
    std::ostringstream text;
    text << "thermal-plan 1\n"
            "mesh 2 1 2 1 1\n"
            "step 1000\n"
            "zone a 0 1 0 1 4 4 20 " << ta0 << " 400\n"
            "zone b 1 2 0 1 4 4 20 " << tb0 << " 400\n"
            "patch pa west 0 1\n"
            "patch pb east 0 1\n"
            "patch south south 0 2\n"
            "patch north north 0 2\n"
            "fluid fa 1 10 " << fa0 << " pa 8\n"
            "fluid fb 1 10 " << fb0 << " pb 8\n"
            "loop L fa fb\n"
            "phase one 1000\n"
            "power a " << source_a << "\n"
            "power b 0\n"
            "edge pa fluid\n"
            "edge pb fluid\n"
            "edge south insulated\n"
            "edge north insulated\n"
            "flow L " << q << ' ' << inlet << "\n"
            "end\n";
    return text.str();
}

// Independent backward-Euler reference for the same single step, assembled
// directly in absolute new temperatures. Unknown order: Ta, Tb, Fa, Fb.
DenseVector reference_one_step(double q, double inlet, double ta0, double tb0,
                               double fa0, double fb0, double source_a) {
    constexpr double dt = 1.0;
    const double ca = 20.0, cb = 20.0, cfa = 10.0, cfb = 10.0;
    const double gab = 4.0, ga = 4.0, gb = 4.0;
    DenseVector m(16, 0.0), b(4, 0.0);
    auto diagonal_storage = [&](int i, double capacity, double old_t) {
        m[i * 4 + i] += capacity / dt;
        b[i] += (capacity / dt) * old_t;
    };
    diagonal_storage(0, ca, ta0);
    diagonal_storage(1, cb, tb0);
    diagonal_storage(2, cfa, fa0);
    diagonal_storage(3, cfb, fb0);
    auto link = [&](int i, int j, double g) {
        m[i * 4 + i] += g;
        m[i * 4 + j] -= g;
    };
    link(0, 1, gab);
    link(1, 0, gab);
    link(0, 2, ga);
    link(2, 0, ga);
    link(1, 3, gb);
    link(3, 1, gb);
    b[0] += source_a; // cell volume is 1 m^3

    if (q > 0.0) {
        const double k = q * cfa; // equal segment capacities: every stream rate is K
        m[2 * 4 + 2] += k;
        b[2] += k * inlet;          // inlet supplies fa at prescribed T
        m[3 * 4 + 3] += k;          // fb own outflow
        m[3 * 4 + 2] -= k;          // fa warm inflow into fb
    } else if (q < 0.0) {
        const double k = -q * cfb;
        m[3 * 4 + 3] += k;
        b[3] += k * inlet;          // reversed inlet supplies fb
        m[2 * 4 + 2] += k;          // fa own outflow at the outlet end
        m[2 * 4 + 3] -= k;          // fb warm inflow into fa
    }
    return dense_solve(std::move(m), std::move(b));
}

void two_segment_single_step_matches_independent_matrix() {
    struct Case {
        double q;
        double inlet;
        const char* label;
    };
    const Case cases[] = {{0.5, 295.0, "forward"}, {-0.5, 295.0, "reverse"}, {0.0, 295.0, "stopped"}};
    DenseVector forward_ref, reverse_ref;
    for (const auto& c : cases) {
        const std::string label = c.label;
        auto plan = parse(two_segment_plan(c.q, c.inlet));
        const auto mesh = build_mesh(plan);
        auto state = start(plan);
        replay_until(plan, mesh, state, 1);
        const auto ref = reference_one_step(c.q, c.inlet, 340.0, 310.0, 300.0, 305.0, 100.0);
        std::cout << c.label << " library: " << state.field[0] << ' ' << state.field[1] << ' '
                  << state.fluid[0] << ' ' << state.fluid[1] << " reference: " << ref[0] << ' '
                  << ref[1] << ' ' << ref[2] << ' ' << ref[3] << '\n';
        near(state.field[0], ref[0], 1e-8, std::string(c.label) + " Ta");
        near(state.field[1], ref[1], 1e-8, std::string(c.label) + " Tb");
        near(state.fluid[0], ref[2], 1e-8, std::string(c.label) + " Fa");
        near(state.fluid[1], ref[3], 1e-8, std::string(c.label) + " Fb");

        const auto& frame = state.history[0];
        near(frame.zones[0].heat.error(), 0.0, 1e-8, label + " zone balance");
        near(frame.zones[1].heat.error(), 0.0, 1e-8, label + " zone b balance");
        near(frame.fluids[0].heat.error(), 0.0, 1e-8, label + " fluid a balance");
        near(frame.fluids[1].heat.error(), 0.0, 1e-8, label + " fluid b balance");
        near(frame.patch_heat[0] + frame.fluids[0].heat.solid_exchange, 0.0, 1e-8,
             label + " pa cancellation");
        near(frame.patch_heat[1] + frame.fluids[1].heat.solid_exchange, 0.0, 1e-8,
             label + " pb cancellation");

        const double k = std::abs(c.q) * 10.0;
        const double expected_in = c.q == 0.0 ? 0.0 : k * c.inlet;
        const double expected_out = c.q > 0.0 ? k * ref[3]
                                  : c.q < 0.0 ? k * ref[2] : 0.0;
        near(frame.loops[0].flow_in_J, expected_in, 1e-7, label + " flow-in energy");
        near(frame.loops[0].flow_out_J, expected_out, 1e-7, label + " flow-out energy");
        const double expected_sx_a = 4.0 * (ref[0] - ref[2]);
        const double expected_sx_b = 4.0 * (ref[1] - ref[3]);
        near(frame.fluids[0].heat.solid_exchange, expected_sx_a, 1e-7, label + " sx a");
        near(frame.fluids[1].heat.solid_exchange, expected_sx_b, 1e-7, label + " sx b");
        const auto totals = system_totals(plan, 0, frame);
        near(totals.error, 0.0, 1e-7, label + " system closure");

        if (c.q > 0.0) {
            forward_ref = ref;
            check(frame.loops[0].direction == "forward", "forward direction label");
        }
        if (c.q < 0.0) {
            reverse_ref = ref;
            check(frame.loops[0].direction == "reverse", "reverse direction label");
        }
        if (c.q == 0.0) {
            check(frame.loops[0].direction == "stopped", "stopped direction label");
            near(frame.loops[0].flow_in_J, 0.0, 0.0, "stopped has no inlet energy");
            near(frame.loops[0].flow_out_J, 0.0, 0.0, "stopped has no outlet energy");
            check(frame.fluids[0].heat.solid_exchange > 0.0,
                  "stopped segment still absorbs heat from its solid");
        }
    }

    // Directional ordering with the heat source on segment a: forward flushes
    // the heated segment fa with cold inlet first; reverse feeds cold liquid
    // to fb and carries fa's heat toward the outlet, so fa is warmer and fb
    // colder under reversal than under forward flow.
    check(reverse_ref[2] > forward_ref[2] + 0.25, "reverse keeps heated fa warmer");
    check(reverse_ref[3] < forward_ref[3] - 0.25, "reverse makes inlet-fed fb colder");
}

std::string pair_decay_plan(Tick step_ms) {
    std::ostringstream text;
    text << "thermal-plan 1\n"
            "mesh 1 1 1 1 1\n"
            "step " << step_ms << "\n"
            "zone solid 0 1 0 1 4 4 20 350 400\n"
            "patch west west 0 1\n"
            "patch east east 0 1\n"
            "patch south south 0 1\n"
            "patch north north 0 1\n"
            "fluid mix 1 10 300 west 8\n"
            "loop loop1 mix\n"
            "phase decay 4000\n"
            "power solid 0\n"
            "edge west fluid\n"
            "edge east insulated\n"
            "edge south insulated\n"
            "edge north insulated\n"
            "flow loop1 0 300\n"
            "end\n";
    return text.str();
}

double pair_solid_error(Tick step_ms) {
    auto plan = parse(pair_decay_plan(step_ms));
    const auto result = simulate(plan);
    const double t = 4.0;
    const double h = static_cast<double>(step_ms) / 1000.0;
    const double lambda = 4.0 * (1.0 / 20.0 + 1.0 / 10.0); // 0.6 1/s
    const double equilibrium = (20.0 * 350.0 + 10.0 * 300.0) / 30.0;
    const double exact_delta = 50.0 * std::exp(-lambda * t);
    const double exact_solid = equilibrium + (10.0 / 30.0) * exact_delta;
    // The monolithic backward-Euler pair diagonalizes into the conserved mode
    // and one decay mode with factor 1/(1+lambda*h) per step.
    const auto steps = static_cast<int>(t / h);
    const double be_delta = 50.0 * std::pow(1.0 / (1.0 + lambda * h), steps);
    const double be_solid = equilibrium + (10.0 / 30.0) * be_delta;
    const double be_fluid = equilibrium - (20.0 / 30.0) * be_delta;
    const auto& frame = result.history[0];
    near(result.field[0], be_solid, 1e-9, "pair solid matches exact BE two-mode");
    near(result.fluid[0], be_fluid, 1e-9, "pair fluid matches exact BE two-mode");
    near(frame.zones[0].heat.change() + frame.fluids[0].heat.change(), 0.0, 1e-7,
         "closed solid-fluid pair conserves inventory");
    near(frame.zones[0].heat.boundary + frame.fluids[0].heat.solid_exchange, 0.0, 1e-7,
         "pair exchange cancels");
    return result.field[0] - exact_solid;
}

void coupled_pair_time_converges() {
    const auto e1 = pair_solid_error(200);
    const auto e2 = pair_solid_error(100);
    const auto e3 = pair_solid_error(50);
    const auto e4 = pair_solid_error(25);
    std::cout << "coupled pair temporal errors K: " << e1 << ' ' << e2 << ' ' << e3 << ' '
              << e4 << '\n';
    check(e1 > 0 && e2 > 0 && e3 > 0 && e4 > 0, "backward Euler stays above the exact decay");
    check(e1 / e2 > 1.8 && e1 / e2 < 2.2, "coupled first-order convergence (200->100)");
    check(e2 / e3 > 1.8 && e2 / e3 < 2.2, "coupled first-order convergence (100->50)");
    check(e3 / e4 > 1.8 && e3 / e4 < 2.2, "coupled first-order convergence (50->25)");
    check(e4 < 0.05, "fine coupled timestep absolute temperature error");
}

std::string checkpoint_text(const Plan& plan, const ReplayState& state) {
    std::ostringstream out;
    write_checkpoint(out, plan, state);
    return out.str();
}

ReplayState restore_text(const Plan& plan, const Mesh& mesh, const std::string& data) {
    std::istringstream input(data);
    return read_checkpoint(input, plan, mesh);
}

std::string report_text(void (*writer)(std::ostream&, const Plan&, const ReplayState&),
                        const Plan& plan, const ReplayState& state) {
    std::ostringstream out;
    writer(out, plan, state);
    return out.str();
}

void fixture_cycle_audits_stop_recovery_and_resume() {
    const auto path = std::string(FIXTURE_DIR) + "/loop.plan";
    std::ifstream probe(path);
    check(probe.good(), "loop fixture exists at " + path);
    const auto plan = load_plan(path);
    check(plan.fluids.size() == 2 && plan.loops.size() == 1, "fixture declares two segments one loop");
    check(plan.phases.size() == 4 && plan.phase_ends == std::vector<Tick>{4000, 7000, 11000, 13000},
          "fixture calendar");
    const auto mesh = build_mesh(plan);

    auto direct = start(plan);
    replay_until(plan, mesh, direct, 4);
    check(direct.field.size() == 72 && direct.fluid.size() == 2, "fixture state dimensions");

    for (std::size_t p = 0; p < direct.history.size(); ++p) {
        const auto& frame = direct.history[p];
        for (const auto& zone : frame.zones) {
            near(zone.heat.error(), 0.0, 1e-6, "fixture zone balance");
        }
        for (const auto& fluid : frame.fluids) {
            near(fluid.heat.error(), 0.0, 1e-6, "fixture fluid balance");
        }
        const auto totals = system_totals(plan, p, frame);
        const double scale = std::abs(totals.generated) + std::abs(totals.external_boundary)
                           + std::abs(totals.flow_in) + std::abs(totals.flow_out) + 1.0;
        check(std::abs(totals.error) <= 1e-7 * scale + 1e-6, "fixture whole-system closure");
        std::cout << "phase " << plan.phases[p].name << " dir=" << frame.loops[0].direction
                  << " flow_in=" << frame.loops[0].flow_in_J
                  << " flow_out=" << frame.loops[0].flow_out_J
                  << " sx_a=" << frame.fluids[0].heat.solid_exchange
                  << " sx_b=" << frame.fluids[1].heat.solid_exchange
                  << " sys_err=" << totals.error << '\n';
    }

    const auto& forward = direct.history[0];
    check(forward.loops[0].direction == "forward", "fixture starts forward");
    // 16 steps of 250 ms; inlet heat-capacity rate is q*c = 304 W/K at 298 K.
    near(forward.loops[0].flow_in_J, 4.0 * 304.0 * 298.0, 1e-3, "forward inlet flow energy");
    check(forward.loops[0].flow_out_J > forward.loops[0].flow_in_J,
          "forward loop returns warmer than supply");
    check(forward.fluids[0].heat.solid_exchange > 0.0 && forward.fluids[1].heat.solid_exchange > 0.0,
          "both segments absorb solid heat while flowing");

    const auto& stopped = direct.history[1];
    check(stopped.loops[0].direction == "stopped" && stopped.loops[0].q == 0.0, "stop schedule");
    near(stopped.loops[0].flow_in_J, 0.0, 0.0, "stop flow-in zero");
    near(stopped.loops[0].flow_out_J, 0.0, 0.0, "stop flow-out zero");
    check(stopped.fluids[0].heat.solid_exchange > 1.0 && stopped.fluids[1].heat.solid_exchange > 1.0,
          "stopped segments keep exchanging heat with solids");
    // Each stopped segment retains its own inventory; the two ledgers are independent.
    check(stopped.fluids[0].heat.end != stopped.fluids[1].heat.end ||
          stopped.fluids[0].heat.start != stopped.fluids[1].heat.start,
          "segment inventories are separately tracked");

    const auto& reverse = direct.history[2];
    check(reverse.loops[0].direction == "reverse" && reverse.loops[0].q < 0.0, "reverse schedule");
    near(reverse.loops[0].flow_in_J, 4.0 * 304.0 * 296.0, 1e-3, "reverse inlet flow energy");

    // Stop after the stopped phase, persist the whole solid+fluid state, and resume.
    auto partial = start(plan);
    replay_until(plan, mesh, partial, find_stop(plan, "stopped"));
    check(partial.next_phase == 2 && partial.fluid.size() == 2, "stop boundary carries fluid state");
    const auto bytes = checkpoint_text(plan, partial);
    auto restored = restore_text(plan, mesh, bytes);
    check(restored.field == partial.field, "solid field round trips");
    check(restored.fluid == partial.fluid, "fluid state round trips");
    check(checkpoint_text(plan, restored) == bytes, "checkpoint bytes round trip");
    replay_until(plan, mesh, restored, 4);
    check(checkpoint_text(plan, restored) == checkpoint_text(plan, direct),
          "resume after pump stop reproduces the uninterrupted cycle");
    for (auto writer : {write_summary, write_wall_report, write_field, write_fluid_report,
                        write_flow_report, write_system_report}) {
        check(report_text(writer, plan, restored) == report_text(writer, plan, direct),
              "all reports match after resume");
    }
}

void loop_plan_records_parse_and_validate() {
    const auto base = two_segment_plan(0.00008, 298.0);
    const auto p = parse(base);
    check(p.fluids.size() == 2 && p.loops.size() == 1, "loop records parsed");
    check(p.fluids[0].name == "fa" && p.fluids[0].patch_id == 0 && p.fluids[0].film == 8.0,
          "fluid resolves its patch and film");
    near(p.fluids[0].volume * p.fluids[0].volumetric_capacity, 10.0, 1e-12, "fluid total capacity");
    check(p.loops[0].fluid_ids == std::vector<std::size_t>{0, 1}, "loop order resolved");
    check(p.phases[0].flows[0].q == 0.00008 && p.phases[0].flows[0].inlet == 298.0,
          "phase flow schedule parsed");
    check(p.phases[0].boundaries[0].kind == BoundaryKind::fluid, "fluid edge kind parsed");

    rejects([&] { parse(replace_once(base, "fa 1 10 300 pa 8", "fa 1 10 300 missing 8")); },
            "references undeclared patch");
    rejects([&] { parse(replace_once(base, "loop L fa fb", "loop L fa ghost")); },
            "references undeclared fluid");
    rejects([&] { parse(two_segment_plan(2000.0, 298.0)); }, "invalid flow schedule");
    rejects([&] { parse(two_segment_plan(-2000.0, 298.0)); }, "invalid flow schedule");
    rejects([&] { parse(replace_once(base, "edge pa fluid", "edge pa insulated")); },
            "must bind patch");
    rejects([&] { parse(replace_once(base, "edge south insulated", "edge south fluid")); },
            "must bind patch");

    auto without_flow = base;
    const auto flow_pos = without_flow.find("flow L");
    check(flow_pos != std::string::npos, "flow record present");
    without_flow.erase(flow_pos, without_flow.find('\n', flow_pos) + 1 - flow_pos);
    rejects([&] { parse(without_flow); }, "missing flow for loop");

    auto duplicate_flow = replace_once(base, "end\n", "flow L 0 298\nend\n");
    rejects([&] { parse(duplicate_flow); }, "duplicate phase assignment");

    rejects([&] {
        std::string text = R"(thermal-plan 1
mesh 1 1 1 1 1
step 1000
zone z 0 1 0 1 1 1 10 300 400
patch w west 0 1
patch e east 0 1
patch s south 0 1
patch n north 0 1
fluid f 1 10 300 w 8
phase p 1000
power z 0
edge w fluid
edge e insulated
edge s insulated
edge n insulated
end
)";
        parse(text);
    }, "is not part of any loop");
}

} // namespace

int main() {
    return fixture::run([] {
        two_segment_single_step_matches_independent_matrix();
        coupled_pair_time_converges();
        fixture_cycle_audits_stop_recovery_and_resume();
        loop_plan_records_parse_and_validate();
    });
}

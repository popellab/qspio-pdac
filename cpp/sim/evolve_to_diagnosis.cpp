#include "qsp_sim_core/model_hooks.h"
#include "set_healthy_populations.h"

#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include <yaml-cpp/yaml.h>

#include "ODE_system.h"
#include "QSP_enum.h"

namespace CancerVCT {

static double current_vt_diameter_cm(const ODE_system& ode) {
    const double V_T_mL = ode.get_compartment_volume("V_T");  // mL = cm³
    return 2.0 * std::cbrt(3.0 * V_T_mL / (4.0 * M_PI));
}

// Binary v3 layout — must match the post-scenario writer in
// qsp_sim_main.cpp so a single reader (qsp_hpc.cpp.runner.read_binary_trajectory)
// handles both files. Header is 80 bytes; body is n_t × (1 + n_cols) doubles
// in row-major order with the leading column = per-row sample time (days,
// user-relative) and remaining cols laid out as species, compartments, rules.
static constexpr uint32_t QSPB_MAGIC = 0x51535042u;  // "QSPB"
static constexpr uint32_t QSPB_VERSION = 3u;
static constexpr size_t QSPB_HEADER_SIZE = 80;

EvolveResult evolve_to_diagnosis(ODE_system& ode, const EvolveOpts& opts) {
    EvolveResult r;
    if (opts.yaml_path.empty()) {
        throw std::runtime_error("evolve_to_diagnosis: yaml_path is required");
    }
    YAML::Node y = YAML::LoadFile(opts.yaml_path);
    const auto& ev = y["evolve"];
    const double min_days = ev["min_days"].as<double>();
    const double max_days = ev["max_days"].as<double>();
    const double step_days = ev["step_days"].as<double>();

    // Target diameter: explicit arg, else read from model parameter
    // initial_tumour_diameter (stored in SI meters; convert to cm).
    double target_cm = opts.target_diameter_cm;
    if (target_cm <= 0.0) {
        const double init_diam_m = ODE_system::get_class_param(P_initial_tumour_diameter);
        target_cm = init_diam_m * 1e2;  // m → cm
    }

    // Lay down healthy IC.
    HealthyPopulationOpts hp;
    hp.yaml_path = opts.yaml_path;
    hp.tumor_cells = opts.tumor_cells;
    hp.verbose = opts.verbose;
    set_healthy_populations(ode, hp);

    const double d0 = current_vt_diameter_cm(ode);
    if (opts.verbose) {
        std::cerr << "[evolve] target diameter = " << target_cm
                  << " cm; initial V_T diameter = " << d0 << " cm\n";
    }
    if (d0 >= target_cm) {
        r.reject_reason = "initial diameter already >= target";
        r.diameter_cm = d0;
        return r;
    }

    // Integrate in step_days chunks until crossing, capped at max_days.
    const double dt = step_days * opts.time_factor;
    const double t_max = max_days * opts.time_factor;

    // Optional burn-in trajectory dump. When opts.trajectory_path is set,
    // open a binary v3 file (80-byte header, leading time column per row;
    // matches the post-scenario --binary-out writer in qsp-codegen's
    // qsp_sim_main.cpp) and append a row of (t_days, species,
    // extra_comps, extra_rules) every dump_dt_days of model time.
    // dump_dt_days defaults to step_days when opts.trajectory_dt_days is 0.
    std::ofstream traj;
    const double dump_dt_days = opts.trajectory_dt_days > 0.0
        ? opts.trajectory_dt_days : step_days;
    const size_t n_species = static_cast<size_t>(ode.getNumOutputSpecies());
    const size_t n_comp = opts.trajectory_extra_comps.size();
    const size_t n_rules = opts.trajectory_extra_rules.size();
    const size_t n_state_cols = n_species + n_comp + n_rules;
    std::vector<double> traj_row;  // size = 1 (time) + n_state_cols
    uint64_t traj_n_t = 0;
    if (!opts.trajectory_path.empty()) {
        traj.open(opts.trajectory_path, std::ios::binary);
        if (!traj) {
            throw std::runtime_error(
                "evolve_to_diagnosis: failed to open --evolve-trajectory-out "
                "path: " + opts.trajectory_path);
        }
        // v3 header (80 bytes):
        //   uint32 magic, uint32 version, uint64 n_t, uint64 n_sp,
        //   uint64 n_comp, uint64 n_rules, double min_cadence_hours,
        //   double t_end_days, double t_offset_days, uint64 n_cvode_steps,
        //   uint64 reserved.
        // n_t and t_end_days are placeholders patched at finalize.
        // min_cadence_hours = dump_dt_days * 24 (the dump cadence
        // is the effective row-spacing floor for the burn-in writer).
        // t_offset_days = 0 (evolve starts from t=0).
        // n_cvode_steps is patched at finalize with the actual step count.
        uint64_t n_t_placeholder = 0;
        uint64_t n_sp64 = static_cast<uint64_t>(n_species);
        uint64_t n_comp64 = static_cast<uint64_t>(n_comp);
        uint64_t n_rules64 = static_cast<uint64_t>(n_rules);
        double min_cadence_hours = dump_dt_days * 24.0;
        double t_end_placeholder = max_days;
        double t_offset_days = 0.0;
        uint64_t n_cvode_steps_placeholder = 0;
        uint64_t reserved = 0;
        traj.write(reinterpret_cast<const char*>(&QSPB_MAGIC), sizeof(QSPB_MAGIC));
        traj.write(reinterpret_cast<const char*>(&QSPB_VERSION), sizeof(QSPB_VERSION));
        traj.write(reinterpret_cast<const char*>(&n_t_placeholder), sizeof(uint64_t));
        traj.write(reinterpret_cast<const char*>(&n_sp64), sizeof(uint64_t));
        traj.write(reinterpret_cast<const char*>(&n_comp64), sizeof(uint64_t));
        traj.write(reinterpret_cast<const char*>(&n_rules64), sizeof(uint64_t));
        traj.write(reinterpret_cast<const char*>(&min_cadence_hours), sizeof(double));
        traj.write(reinterpret_cast<const char*>(&t_end_placeholder), sizeof(double));
        traj.write(reinterpret_cast<const char*>(&t_offset_days), sizeof(double));
        traj.write(reinterpret_cast<const char*>(&n_cvode_steps_placeholder),
                   sizeof(uint64_t));
        traj.write(reinterpret_cast<const char*>(&reserved), sizeof(uint64_t));
        traj_row.resize(1 + n_state_cols);
    }
    auto write_traj_row = [&](double t_now) {
        if (!traj.is_open()) return;
        traj_row[0] = t_now;
        for (size_t i = 0; i < n_species; ++i) {
            traj_row[1 + i] = ode.getSpeciesOutputValue(static_cast<int>(i));
        }
        for (size_t i = 0; i < n_comp; ++i) {
            traj_row[1 + n_species + i] =
                ode.get_compartment_volume(opts.trajectory_extra_comps[i]);
        }
        for (size_t i = 0; i < n_rules; ++i) {
            traj_row[1 + n_species + n_comp + i] =
                ode.get_assignment_rule_value(opts.trajectory_extra_rules[i]);
        }
        traj.write(reinterpret_cast<const char*>(traj_row.data()),
                   sizeof(double) * traj_row.size());
        ++traj_n_t;
    };
    auto finalize_traj = [&](double t_evolve_days, uint64_t n_cvode_steps) {
        if (!traj.is_open()) return;
        // Patch n_t (offset 8), t_end_days (offset 48), n_cvode_steps (offset 64).
        traj.seekp(8, std::ios::beg);
        traj.write(reinterpret_cast<const char*>(&traj_n_t), sizeof(uint64_t));
        traj.seekp(48, std::ios::beg);
        traj.write(reinterpret_cast<const char*>(&t_evolve_days), sizeof(double));
        traj.seekp(64, std::ios::beg);
        traj.write(reinterpret_cast<const char*>(&n_cvode_steps), sizeof(uint64_t));
        traj.close();
    };
    // Initial (healthy IC) row at t=0.
    write_traj_row(0.0);
    double t_next_dump = dump_dt_days;

    double t = 0.0;
    int steps = 0;
    double prev_d = d0;
    while (t < t_max) {
        ode.simOdeStep(t, dt);
        t += dt;
        steps++;
        const double t_days = t / opts.time_factor;
        const double d = current_vt_diameter_cm(ode);
        // Dump trajectory rows whenever cumulative time crosses the next
        // multiple of dump_dt_days. Float drift is fine here — the header
        // records the actual t_end_days at finalize.
        while (t_days + 1e-9 >= t_next_dump) {
            write_traj_row(t_next_dump);
            t_next_dump += dump_dt_days;
        }
        if (d >= target_cm) {
            if (t_days < min_days) {
                std::ostringstream os;
                os << "target reached too fast (" << t_days << " d < "
                   << min_days << " d min)";
                r.reject_reason = os.str();
                r.diameter_cm = d;
                r.t_diagnosis_days = t_days;
                finalize_traj(t_days, static_cast<uint64_t>(steps));
                return r;
            }
            r.success = true;
            r.t_diagnosis_days = t_days;
            r.diameter_cm = d;
            if (opts.verbose) {
                std::cerr << "[evolve] diagnosis at t=" << t_days
                          << " d; diameter=" << d << " cm\n";
            }
            finalize_traj(t_days, static_cast<uint64_t>(steps));
            return r;
        }
        prev_d = d;
        if (opts.verbose && steps % 365 == 0) {
            std::cerr << "[evolve] t=" << t / opts.time_factor
                      << " d; diameter=" << d << " cm\n";
        }
    }

    std::ostringstream os;
    os << "target diameter " << target_cm << " cm not reached by "
       << max_days << " d (max=" << prev_d << " cm)";
    r.reject_reason = os.str();
    r.diameter_cm = prev_d;
    finalize_traj(max_days, static_cast<uint64_t>(steps));
    return r;
}

}  // namespace CancerVCT
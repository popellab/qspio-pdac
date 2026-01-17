# Bayesian calibration of isolated system targets using Turing.jl
# Proof of concept demonstrating ODE-based inference with HMC/NUTS
#
# This script calibrates PSC (Pancreatic Stellate Cell) parameters from
# in vitro experimental data using proper Bayesian inference with autodiff
# through ODE solutions.

using Turing
using DifferentialEquations
using Distributions
using StatsPlots
using DataFrames
using Random
using Printf
using Statistics

Random.seed!(42)

# =============================================================================
# OBSERVED DATA (from isolated system target YAMLs)
# =============================================================================

# Target 1: PSC Proliferation (exponential growth under PDGF stimulation)
# Source: Schneider et al. 2001 - PDGF-induced PSC proliferation
# Observable: fold-change in aPSC population after 1 day
const PROLIF_OBS_MEDIAN = 4.34
const PROLIF_OBS_SIGMA = (5.41 - 3.49) / (2 * 1.96)  # from CI95
const PROLIF_T_SPAN = (0.0, 1.0)  # days
const PROLIF_Y0 = 1.0  # normalized initial condition

# Target 2: PSC Death (activated PSCs, exponential decay)
# Source: Masamune et al. 2003 - culture-induced apoptosis
# Observable: fraction remaining after 2 days (deriv002 target)
const DEATH_OBS_MEDIAN = 0.0861
const DEATH_OBS_SIGMA = (0.1857 - 0.02408) / (2 * 1.96)  # from CI95
const DEATH_T_SPAN = (0.0, 2.0)  # days
const DEATH_Y0 = 1.0  # normalized

# Target 3: PSC Recruitment (first-order approach to carrying capacity)
# Source: Tansi et al. 2024 - orthotopic Panc-1 xenografts
# Observable: naive PSC fraction at 8 and 10 weeks
const RECRUIT_OBS_MEDIANS = [0.2913, 0.438]  # at days 56 and 70
const RECRUIT_OBS_SIGMAS = [(0.4598 - 0.1855), (0.6769 - 0.2849)] ./ (2 * 1.96)
const RECRUIT_T_EVAL = [56.0, 70.0]  # days
const RECRUIT_T_SPAN = (28.0, 70.0)  # start from week 4
const RECRUIT_Y0 = 0.15  # initial fraction at t=28 days

# Target 4: Constitutive PSC density (direct mode - no ODE)
# Source: Apte et al. 1998 - normal rat pancreas PSC fraction
# Observable: k_psc_const directly (cell/mL)
const CONST_OBS_MEDIAN = 3.7e7  # cell/mL
const CONST_OBS_SIGMA = (7.81e7 - 1.75e7) / (2 * 1.96)  # from CI95

# =============================================================================
# ODE SUBMODELS
# =============================================================================

# Submodel 1: Exponential growth (PSC proliferation under saturating PDGF)
# d(aPSC)/dt = k_apsc_prolif * aPSC
function proliferation_ode!(du, u, p, t)
    k_apsc_prolif = p[1]
    du[1] = k_apsc_prolif * u[1]
end

# Submodel 2: Exponential decay (activated PSC death)
# d(aPSC)/dt = -k_psc_death_activated * aPSC
function death_ode!(du, u, p, t)
    k_psc_death_activated = p[1]
    du[1] = -k_psc_death_activated * u[1]
end

# Submodel 3: First-order approach (PSC recruitment into tumor)
# df_qPSC/dt = k_eff * (1 - f_qPSC), where k_eff = k_psc_encounter / k_psc_const
function recruitment_ode!(du, u, p, t)
    k_psc_encounter, k_psc_const = p
    k_eff = k_psc_encounter / k_psc_const
    du[1] = k_eff * (1.0 - u[1])
end

# =============================================================================
# SIMULATION FUNCTIONS
# =============================================================================

function simulate_proliferation(k_apsc_prolif)
    prob = ODEProblem(proliferation_ode!, [PROLIF_Y0], PROLIF_T_SPAN, [k_apsc_prolif])
    sol = solve(prob, AutoTsit5(Rosenbrock23());
                saveat=[PROLIF_T_SPAN[2]],
                abstol=1e-8, reltol=1e-6, maxiters=1e6)
    return sol[1, end]  # fold-change at final time
end

function simulate_death(k_psc_death_activated)
    prob = ODEProblem(death_ode!, [DEATH_Y0], DEATH_T_SPAN, [k_psc_death_activated])
    sol = solve(prob, AutoTsit5(Rosenbrock23());
                saveat=[DEATH_T_SPAN[2]],
                abstol=1e-8, reltol=1e-6, maxiters=1e6)
    return sol[1, end]  # fraction remaining at final time
end

function simulate_recruitment(k_psc_encounter, k_psc_const)
    prob = ODEProblem(recruitment_ode!, [RECRUIT_Y0], RECRUIT_T_SPAN, [k_psc_encounter, k_psc_const])
    # Use stiff-aware solver with high maxiters for potentially stiff dynamics
    sol = solve(prob, AutoTsit5(Rosenbrock23());
                saveat=RECRUIT_T_EVAL,
                abstol=1e-8, reltol=1e-6, maxiters=1e6)
    # Return values at evaluation times
    return [sol(t)[1] for t in RECRUIT_T_EVAL]
end

# =============================================================================
# TURING MODEL
# =============================================================================

@model function psc_calibration_model(
    prolif_obs, prolif_sigma,
    death_obs, death_sigma,
    recruit_obs, recruit_sigmas,
    const_obs, const_sigma
)
    # =========================
    # PRIORS (wide log-normal)
    # =========================

    # k_apsc_prolif: proliferation rate (1/day), expect ~1-2 for 4x fold-change in 1 day
    k_apsc_prolif ~ LogNormal(log(1.0), 1.0)

    # k_psc_death_activated: death rate (1/day), expect ~1-2 for decay to ~0.1 in 2 days
    k_psc_death_activated ~ LogNormal(log(1.0), 1.0)

    # k_psc_encounter: recruitment rate (cell/mL/day)
    k_psc_encounter ~ LogNormal(log(1e6), 2.0)

    # k_psc_const: constitutive PSC density (cell/mL)
    k_psc_const ~ LogNormal(log(3.7e7), 1.0)

    # =========================
    # LIKELIHOODS
    # =========================

    # Target 1: Proliferation (exponential growth)
    pred_prolif = simulate_proliferation(k_apsc_prolif)
    prolif_obs ~ Normal(pred_prolif, prolif_sigma)

    # Target 2: Death (exponential decay)
    pred_death = simulate_death(k_psc_death_activated)
    death_obs ~ Normal(pred_death, death_sigma)

    # Target 3: Recruitment (first-order approach) - multiple time points
    pred_recruit = simulate_recruitment(k_psc_encounter, k_psc_const)
    for i in eachindex(recruit_obs)
        recruit_obs[i] ~ Normal(pred_recruit[i], recruit_sigmas[i])
    end

    # Target 4: Constitutive density (direct - parameter IS the observable)
    const_obs ~ Normal(k_psc_const, const_sigma)

    return (k_apsc_prolif=k_apsc_prolif,
            k_psc_death_activated=k_psc_death_activated,
            k_psc_encounter=k_psc_encounter,
            k_psc_const=k_psc_const)
end

# =============================================================================
# RUN INFERENCE
# =============================================================================

println("=" ^ 60)
println("BAYESIAN CALIBRATION OF PSC PARAMETERS")
println("Using Turing.jl + DifferentialEquations.jl")
println("=" ^ 60)

println("\nObserved data:")
println("  Proliferation: $(PROLIF_OBS_MEDIAN) ± $(round(1.96*PROLIF_OBS_SIGMA, digits=3)) (fold-change at 1 day)")
println("  Death: $(DEATH_OBS_MEDIAN) ± $(round(1.96*DEATH_OBS_SIGMA, digits=3)) (fraction at 2 days)")
println("  Recruitment: $(RECRUIT_OBS_MEDIANS) at days $(RECRUIT_T_EVAL)")
println("  Constitutive density: $(CONST_OBS_MEDIAN) ± $(round(1.96*CONST_OBS_SIGMA, sigdigits=3)) cell/mL")

println("\n" * "=" ^ 60)
println("RUNNING NUTS SAMPLER")
println("=" ^ 60)

# Sample using NUTS (No U-Turn Sampler)
model = psc_calibration_model(
    PROLIF_OBS_MEDIAN, PROLIF_OBS_SIGMA,
    DEATH_OBS_MEDIAN, DEATH_OBS_SIGMA,
    RECRUIT_OBS_MEDIANS, RECRUIT_OBS_SIGMAS,
    CONST_OBS_MEDIAN, CONST_OBS_SIGMA
)

# Use NUTS with autodiff through ODEs
n_samples = 1000
n_chains = 4

println("\nSampling $n_samples iterations × $n_chains chains...")
chain = sample(model, NUTS(0.65), MCMCThreads(), n_samples, n_chains; progress=true)

# =============================================================================
# DIAGNOSTICS
# =============================================================================

println("\n" * "=" ^ 60)
println("MCMC DIAGNOSTICS")
println("=" ^ 60)

println("\nPosterior summary:")
display(chain)

# Check convergence
println("\nConvergence diagnostics:")
params = [:k_apsc_prolif, :k_psc_death_activated, :k_psc_encounter, :k_psc_const]
for p in params
    rhat_val = rhat(chain[p])[1]
    ess_val = ess(chain[p])[1]
    status = rhat_val < 1.01 ? "✓" : "⚠"
    println("  $p: R-hat=$(round(rhat_val, digits=3)) $status, ESS=$(round(ess_val, digits=0))")
end

# =============================================================================
# POSTERIOR PREDICTIVE
# =============================================================================

println("\n" * "=" ^ 60)
println("POSTERIOR PREDICTIVE CHECKS")
println("=" ^ 60)

# Extract posterior samples
k_apsc_prolif_samples = chain[:k_apsc_prolif][:]
k_psc_death_activated_samples = chain[:k_psc_death_activated][:]
k_psc_encounter_samples = chain[:k_psc_encounter][:]
k_psc_const_samples = chain[:k_psc_const][:]

# Posterior predictive for all targets
pred_prolif_samples = [simulate_proliferation(k) for k in k_apsc_prolif_samples]
pred_death_samples = [simulate_death(k) for k in k_psc_death_activated_samples]

n_post = min(500, length(k_psc_encounter_samples))
idx = rand(1:length(k_psc_encounter_samples), n_post)
pred_recruit_samples = [simulate_recruitment(k_psc_encounter_samples[i], k_psc_const_samples[i]) for i in idx]
pred_recruit_t1 = [p[1] for p in pred_recruit_samples]
pred_recruit_t2 = [p[2] for p in pred_recruit_samples]

# =============================================================================
# FIT METRICS FUNCTIONS
# =============================================================================

"""
Compute model fit metrics for a target.
Returns: (z_score, coverage, ppp, rel_error, pred_median, pred_lo, pred_hi)
"""
function compute_fit_metrics(pred_samples, obs_median, obs_sigma)
    pred_med = median(pred_samples)
    pred_std = std(pred_samples)
    pred_lo = quantile(pred_samples, 0.025)
    pred_hi = quantile(pred_samples, 0.975)
    obs_lo = obs_median - 1.96 * obs_sigma
    obs_hi = obs_median + 1.96 * obs_sigma

    # Z-score: how many posterior SDs is the observation from posterior mean
    z_score = pred_std > 0 ? (obs_median - pred_med) / pred_std : NaN

    # Coverage: is the observation within the 95% posterior predictive interval?
    coverage = (pred_lo <= obs_median <= pred_hi)

    # CI overlap: do the observed and predicted 95% CIs overlap?
    ci_overlap = (pred_lo <= obs_hi) && (obs_lo <= pred_hi)

    # PPP: posterior predictive p-value (fraction of predictions > observation)
    ppp = mean(pred_samples .> obs_median)

    # Relative error (median)
    rel_error = obs_median != 0 ? abs(pred_med - obs_median) / abs(obs_median) : NaN

    return (z_score=z_score, coverage=coverage, ci_overlap=ci_overlap, ppp=ppp,
            rel_error=rel_error, pred_median=pred_med, pred_lo=pred_lo, pred_hi=pred_hi)
end

"""
Print detailed fit metrics for a target.
"""
function print_target_metrics(name, obs_median, obs_sigma, pred_samples)
    m = compute_fit_metrics(pred_samples, obs_median, obs_sigma)
    obs_lo = obs_median - 1.96 * obs_sigma
    obs_hi = obs_median + 1.96 * obs_sigma

    println("\n$name:")
    println("  Observed:     $(round(obs_median, sigdigits=4)) [$(round(obs_lo, sigdigits=4)), $(round(obs_hi, sigdigits=4))]")
    println("  Predicted:    $(round(m.pred_median, sigdigits=4)) [$(round(m.pred_lo, sigdigits=4)), $(round(m.pred_hi, sigdigits=4))]")
    println("  Fit metrics:")
    println("    Z-score:    $(round(m.z_score, digits=2)) (ideal: 0)")
    println("    Coverage:   $(m.coverage ? "Yes" : "No") (obs in 95% pred CI)")
    println("    CI overlap: $(m.ci_overlap ? "Yes" : "No")")
    println("    PPP:        $(round(m.ppp, digits=2)) (ideal: 0.5)")
    println("    Rel error:  $(round(m.rel_error * 100, digits=1))%")

    return m
end

# Print detailed metrics for each target
m_prolif = print_target_metrics("Proliferation (fold-change at 1 day)",
                                 PROLIF_OBS_MEDIAN, PROLIF_OBS_SIGMA, pred_prolif_samples)
m_death = print_target_metrics("Death (fraction at 2 days)",
                                DEATH_OBS_MEDIAN, DEATH_OBS_SIGMA, pred_death_samples)
m_recruit1 = print_target_metrics("Recruitment day 56 (qPSC fraction)",
                                   RECRUIT_OBS_MEDIANS[1], RECRUIT_OBS_SIGMAS[1], pred_recruit_t1)
m_recruit2 = print_target_metrics("Recruitment day 70 (qPSC fraction)",
                                   RECRUIT_OBS_MEDIANS[2], RECRUIT_OBS_SIGMAS[2], pred_recruit_t2)
m_const = print_target_metrics("Constitutive density (cell/mL)",
                                CONST_OBS_MEDIAN, CONST_OBS_SIGMA, collect(k_psc_const_samples))

# =============================================================================
# SUMMARY TABLE
# =============================================================================

println("\n" * "=" ^ 80)
println("MODEL FIT SUMMARY")
println("=" ^ 80)

all_metrics = [
    ("Proliferation", m_prolif),
    ("Death", m_death),
    ("Recruitment d56", m_recruit1),
    ("Recruitment d70", m_recruit2),
    ("Constitutive density", m_const),
]

println("\n" * rpad("Target", 25) * rpad("Z-score", 10) * rpad("Coverage", 10) *
        rpad("CI Overlap", 12) * rpad("PPP", 8) * "Rel Err")
println("-" ^ 80)

for (name, m) in all_metrics
    z_str = @sprintf("%.2f", m.z_score)
    cov_str = m.coverage ? "Yes" : "No"
    overlap_str = m.ci_overlap ? "Yes" : "No"
    ppp_str = @sprintf("%.2f", m.ppp)
    err_str = @sprintf("%.1f%%", m.rel_error * 100)
    println(rpad(name, 25) * rpad(z_str, 10) * rpad(cov_str, 10) *
            rpad(overlap_str, 12) * rpad(ppp_str, 8) * err_str)
end
println("-" ^ 80)

# Overall metrics
all_z = [abs(m.z_score) for (_, m) in all_metrics]
all_coverage = [m.coverage for (_, m) in all_metrics]
all_ci_overlap = [m.ci_overlap for (_, m) in all_metrics]
all_ppp_dev = [abs(m.ppp - 0.5) for (_, m) in all_metrics]
all_rel_err = [m.rel_error for (_, m) in all_metrics]

mean_abs_z = mean(all_z)
coverage_rate = mean(all_coverage)
ci_overlap_rate = mean(all_ci_overlap)
mean_ppp_dev = mean(all_ppp_dev)
mare = mean(all_rel_err) * 100  # Mean Absolute Relative Error

println("\nOVERALL METRICS:")
println("  Mean |Z-score|:           $(round(mean_abs_z, digits=2)) (good: <2, ideal: ~0)")
println("  Coverage rate:            $(round(coverage_rate * 100, digits=0))% (expect ~95%)")
println("  CI overlap rate:          $(round(ci_overlap_rate * 100, digits=0))% (expect 100%)")
println("  Mean PPP deviation:       $(round(mean_ppp_dev, digits=2)) (good: <0.2)")
println("  MARE (Mean Abs Rel Err):  $(round(mare, digits=1))%")

# =============================================================================
# PLOTS
# =============================================================================

println("\n" * "=" ^ 60)
println("GENERATING PLOTS")
println("=" ^ 60)

# Trace plots
p1 = plot(chain; size=(900, 600))
savefig(p1, "figures/calibration/turing_trace.png")
println("Saved: figures/calibration/turing_trace.png")

# Corner plot (pairwise posteriors)
p2 = corner(chain, params)
savefig(p2, "figures/calibration/turing_corner.png")
println("Saved: figures/calibration/turing_corner.png")

# Posterior predictive trajectories for proliferation
t_fine = range(PROLIF_T_SPAN[1], PROLIF_T_SPAN[2], length=50)
p3 = plot(title="PSC Proliferation (PDGF-stimulated)", xlabel="Time (days)", ylabel="Fold-change")
for i in 1:min(100, length(k_apsc_prolif_samples))
    k = k_apsc_prolif_samples[i]
    y = PROLIF_Y0 .* exp.(k .* t_fine)
    plot!(p3, t_fine, y, alpha=0.1, color=:blue, label=nothing)
end
scatter!(p3, [PROLIF_T_SPAN[2]], [PROLIF_OBS_MEDIAN],
         yerror=[1.96*PROLIF_OBS_SIGMA], color=:red, markersize=8, label="Observed")
savefig(p3, "figures/calibration/turing_prolif_posterior.png")
println("Saved: figures/calibration/turing_prolif_posterior.png")

# Posterior predictive trajectories for death
t_fine_death = range(DEATH_T_SPAN[1], DEATH_T_SPAN[2], length=50)
p4 = plot(title="PSC Death (culture-induced)", xlabel="Time (days)", ylabel="Fraction remaining")
for i in 1:min(100, length(k_psc_death_activated_samples))
    k = k_psc_death_activated_samples[i]
    y = DEATH_Y0 .* exp.(-k .* t_fine_death)
    plot!(p4, t_fine_death, y, alpha=0.1, color=:blue, label=nothing)
end
scatter!(p4, [DEATH_T_SPAN[2]], [DEATH_OBS_MEDIAN],
         yerror=[1.96*DEATH_OBS_SIGMA], color=:red, markersize=8, label="Observed")
savefig(p4, "figures/calibration/turing_death_posterior.png")
println("Saved: figures/calibration/turing_death_posterior.png")

println("\n" * "=" ^ 60)
println("CALIBRATION COMPLETE")
println("=" ^ 60)
println("\nPosterior medians:")
println("  k_apsc_prolif:          $(round(median(k_apsc_prolif_samples), digits=4)) 1/day")
println("  k_psc_death_activated:  $(round(median(k_psc_death_activated_samples), digits=4)) 1/day")
println("  k_psc_encounter:        $(round(median(k_psc_encounter_samples), sigdigits=3)) cell/mL/day")
println("  k_psc_const:            $(round(median(k_psc_const_samples), sigdigits=3)) cell/mL")
println("\nOverall fit:")
println("  MARE: $(round(mare, digits=1))%")
println("  CI overlap: $(round(ci_overlap_rate * 100, digits=0))%")

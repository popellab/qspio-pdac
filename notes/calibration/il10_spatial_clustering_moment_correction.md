# IL-10, source clustering, and a spatial-moment correction

## Where the IL-10 thread landed

The IL-10 prior-PC miss (model free pool ~8 pM vs the Herremans homogenate
target 0.449 nM, and the DC/Treg suppression EC50s ~220-255 pM ~30x above the
model pool) drove a long investigation. The pieces that are now settled:

- Secretion and degradation are anchored. `k_IL10_sec` is anchored to
  stimulated M2 macrophages (Oishi 2016, ~7.8e-12 nmol/cell/day) and `k_IL10_deg`
  to human rIL-10 serum PK (Huhn 1996, ~5.4/day). Both replaced mis-cited
  values (Autenshlyus breast-carcinoma supernatant; Saxena review).
- The source cell types are myeloid and Treg, and the model already has them
  (Mac_M2, Treg, MDSC). Cell-resolved PDAC scRNA-seq puts IL-10 on TAMs, Tregs,
  and exhausted T cells; the malignant ductal compartment is not a meaningful
  in vivo IL-10 source (the in-vitro cell-line reports, e.g. Bellone 1999, do
  not survive contact with the cell-resolved data). IL-10 is also not an iCAF
  product. So no cancer-cell or CAF IL-10 term.
- A single-cell diffusion "niche" does not exist. With degradation-only
  clearance the IL-10 diffusion length lambda = sqrt(D/k_deg) is ~700 um
  (D ~30 um^2/s for the 37 kDa dimer in tissue, k_deg ~5.4/day), which is
  orders of magnitude above the cell scale. A single secreting cell's
  pericellular bump over bulk is <1% across all plausible D, k_deg, and source
  density. Unlike IL-2, IL-10 has no fast receptor-consumption sink to steepen
  the gradient.

What remains is the spatial-heterogeneity question. The real sources are sparse
and clustered (perivascular and peritumoral TAM/Treg pockets), not space-filling
like the cancer cells that source IL-6/CCL2. For the well-mixed cancer-sourced
cytokines the field is smooth and the mean-field QSP is safe. For a patchy
immune-sourced field feeding a threshold-like Hill, the average of the response
is not the response at the average: <f(c)> != f(<c>). That is the only place the
mean-field treatment can be systematically wrong for IL-10, and it bears on the
DC/Treg suppression (a threshold readout), not on the homogenate target (a
spatial mean, which clustering leaves unchanged).

The homogenate gap itself has a separate, coherent explanation that does not
need clustering: IL-10 is made by abundant myeloid cells that carry large
intracellular stores, and a tissue homogenate lyses those cells and releases
the stores, so total >> free for IL-10 specifically. IL-6/CCL2 are cancer-
sourced and more freely secreted, so their total tracks their free pool. So the
Herremans target is a total-vs-free outlier for an IL-10-specific reason (source
cell type and intracellular storage), and is best down-weighted rather than fit.

## The mean-field gap, made precise

Take a suppression reaction of the form rate * H(c) * rho_resp, where c is the
IL-10 field, rho_resp the responder (DC, Treg) density, and H a Hill function.
The QSP evaluates rate * H(<c>) * <rho_resp>. The spatially correct quantity is
rate * <rho_resp * H(c)>. The difference is

    <rho_resp * H(c)> - H(<c>) <rho_resp> = Cov(rho_resp, H(c)) + (curvature term).

The curvature term alone (from a plain concave Hill) would *lower* the average,
by Jensen. What makes IL-10 suppression survive is the covariance: responders
co-localize with the sources (DCs and Tregs sit inside the same immune pockets
that make the IL-10), so Cov(rho_resp, H(c)) > 0. The effect is a cross-
correlation, a second spatial moment, and it is positive precisely because of
responder-source co-clustering.

Collapse it to an effective input the responders see, c_eff = phi * <c>, with

    phi = <rho_resp * c> / (<rho_resp> <c>),

so that H_IL10_APC = H(phi * V_T.IL10) and similarly for H_IL10_Treg. phi is a
normalized responder-source cross-correlation. phi = 1 is the well-mixed limit;
clustering pushes phi > 1.

## The field, and phi from a Green's function

The IL-10 field from a source point process is a convolution of the screened-
diffusion Green's function with the source secretion density S(x) = q * rho_s(x):

    c(x) = (G * S)(x),   G(r) = (1 / 4 pi D r) exp(-r / lambda),   lambda = sqrt(D / k).

Two useful facts. The integral of G over space is 1/k, so the mean field is
<c> = q <rho_s> / k -- the bulk balance, as expected. And the responder-weighted
mean, using the responder-source pair correlation g_rs(r) (defined by
<rho_resp(x) rho_s(x')> = <rho_resp><rho_s> g_rs(|x-x'|), with g_rs = 1 for no
correlation), is

    <c>_resp = q <rho_s> integral[ G(r) g_rs(r) dr ].

Dividing,

    phi = k integral[ G(r) g_rs(r) dr ] = (1 / lambda^2) integral_0^inf r exp(-r/lambda) g_rs(r) dr.

This is the whole result. phi is g_rs(r) integrated against a weight
r * exp(-r/lambda), which peaks at r = lambda. Co-localization at separations
out to ~lambda raises phi; structure at scales >> lambda averages away. If
g_rs = 1 everywhere, phi = 1 (the integral of the weight is exactly lambda^2).

For a co-localization plateau, g_rs(r) = 1 + (A - 1) for r < R_c (cluster radius)
and 1 beyond, the integral closes:

    phi = 1 + (A - 1) [ 1 - exp(-R_c/lambda) (1 + R_c/lambda) ].

## The sobering part: phi is small unless lambda is short

Expand for R_c << lambda: the bracket is approximately (R_c/lambda)^2 / 2, so

    phi ~ 1 + (A - 1) (R_c / lambda)^2 / 2.

With PDAC immune clusters R_c ~100 um and the degradation-only lambda ~700 um,
(R_c/lambda)^2 / 2 ~ 0.01. To reach the phi ~30 the DC/Treg EC50s want would
need a co-localization amplitude A ~3000, which is not physical. In other words,
the spatial-moment calculation, done properly, reproduces the same conclusion as
the single-cell niche estimate: when lambda greatly exceeds the cluster size,
the IL-10 leaks out of the clusters faster than the clustering can concentrate
it, and phi stays near 1.

The linchpin is lambda, and lambda is set by the effective clearance, not by
degradation alone. For a meaningful clustering enhancement we would need lambda
to fall to roughly the cluster scale, lambda ~ R_c ~100 um, which requires an
effective clearance k_eff ~ D / R_c^2 ~30 / 100^2 ~3e-3 /s ~260/day (a local
IL-10 half-life of minutes). That is the IL-2 regime, and it would have to come
from IL-10R-mediated consumption by the abundant IL-10R+ myeloid cells -- a sink
the model does not currently represent (IL-10 has only `k_IL10_deg`, no
consumption term analogous to `k_IL2_cons`). So the clustering correction is only
large if IL-10 receptor consumption is fast enough to shorten lambda to the
cluster scale; with degradation-only clearance it is small, and the well-mixed
treatment is approximately safe after all.

## What it would take to anchor phi

Two inputs, both in principle measurable:

1. The responder-source pair correlation g_rs(r). PDAC spatial datasets (CODEX,
   Visium, IMC) that segment TAMs/Tregs and DCs give the co-localization
   directly -- compute g_rs(r) (or its plateau amplitude A and range R_c) between
   the IL-10 source cells and the DC/Treg responders. The Sivagnanam mIHC cohort
   already underpins the `tam_density` target; a co-localization-resolved
   dataset would close g_rs.

2. The effective clearance length lambda. This needs more than `k_IL10_deg`: the
   IL-10R consumption rate (receptor density on TAMs/DCs, on-rate, internalization)
   sets whether lambda is ~700 um (degradation-limited, phi ~1) or ~100 um
   (consumption-limited, phi non-trivial). Without a consumption term in the
   model this is the dominant unknown.

Given both, phi follows from the closed integral above and enters as an effective-
concentration multiplier on the IL-10 responder Hills only (`H_IL10_APC`,
`H_IL10_Treg`), computed offline as a static (quasi-stationary) submodel. The M2
autocrine Hill and the M2->M2 skew stay on the bulk pool; the M2 EC50 (~7 pM) is
already engaged there.

## Caveats and options

- The phi = H(phi <c>) collapse drops the spread of IL-10 *within* the responder
  population (it keeps the responder-weighted mean, not the full distribution of
  H over responders). Fine if that spread is modest relative to the EC50; a
  further moment otherwise.
- Quasi-stationary spatial structure is assumed (clusters fixed on the cytokine
  timescale), which is reasonable for IL-10 (fast) over slow cell-population
  dynamics but breaks during rapid remodeling (treatment response).
- This is worth doing only where <f(c)> != f(<c>) genuinely bites: threshold
  Hills fed by clustered sources. IL-10 -> DC/Treg is the case in hand. It is not
  a model-wide change.

Practical paths, in order of effort:

- Accept the limitation. Keep IL-10 DC/Treg suppression sub-threshold at the bulk
  pool, document that the model under-represents in-cluster suppression, and
  down-weight the Herremans homogenate target as a total-vs-free outlier.
- Add IL-10R consumption and recompute lambda. If consumption shortens lambda to
  the cluster scale, the clustering correction becomes real and phi is worth
  building; if not, this confirms the accept-the-limitation path on firmer ground.
- Carry phi as an SBI-calibrated factor on the responder Hills with a physics-
  bounded prior (phi >= 1, upper bound from the closed form at plausible A, R_c,
  lambda), and let the DC/Treg/exhaustion observables pull it. Least principled,
  but it surfaces whether the data even want the suppression turned up.

The honest summary is that spatial moments are the right framework and give a
clean, anchorable formula, but they do not hand us a large phi for free: the
enhancement rides on the clearance length, and the open physics question is
whether IL-10R consumption shortens lambda enough to matter. That question, not
the clustering geometry, is the next thing to settle.

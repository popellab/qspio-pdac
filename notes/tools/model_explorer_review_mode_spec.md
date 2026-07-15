# Model Explorer — Review Mode spec

**Goal:** make `tools/model_explorer/` usable as a *mechanistic review* surface
with biologists and clinicians in the room — a way for a domain expert who does
**not** speak modeler (`V_T.CD8`, rate-law flux, `H_TGFb_Th_exh`, z-scores) to
look at the model and say whether the **mechanism** is wrong: a missing edge, a
backwards sign, an implausible number, a curve with the wrong shape.

This is *not* a calibration tool. It operates at one point in parameter space
(the submodel medians) and one θ at a time; it cannot see joint degeneracy or
tail reachability and must not be used to make calibration decisions. Its job is
**hypothesis generation and expert elicitation** — front-load "which mechanism,
which direction" so traces / SBI / audits can confirm downstream.

Guiding principle: **translate the model into the language the expert already
reasons in, and capture what they say back.** Everything below serves one of
those two verbs.

---

## Phase 1 — Legibility (plain language + regulation signs) — *building now*

The single biggest lever: the diagram currently speaks modeler. Fix the two
things that make it illegible to a biologist.

### 1a. Plain-language labels
- `glossary.json` (tool dir): curated `base_name → human label` for species
  (`CD8 → "CD8 T cell"`, `Mac_M2 → "M2 macrophage (TAM)"`, `TGFb → "TGF-β"`,
  `iCAF → "Inflammatory CAF"`, …) and `compartment → human label`
  (`V_T → "Tumor"`, `V_LN → "Lymph node"`, `V_C → "Blood"`, `V_ID → "GVAX
  depot"`, …). Curated (not auto) because quality here *is* the feature; falls
  back to `base_name` for anything unlisted.
- Served in `/meta` as `glossary`; frontend applies it to **module-view** node
  labels and to every tooltip heading (tooltip keeps the model ID as a
  secondary line so the modeler is never lost).
- **`plain labels` toggle** in the toolbar (default ON — the review audience is
  the default). All-compartments view keeps short IDs regardless (300 nodes;
  plain labels there are chaos — that's what the module lenses are for).

### 1b. Activation vs inhibition signs (SBGN-style)
Wrong-sign bugs are among the most common real mechanistic errors and are
currently invisible unless you read the rate law.
- **Server:** for each reaction × each species token in its rate law, compute
  the **local sign of ∂flux/∂species** numerically at the baseline endpoint
  operating point (perturb the species ±1%, sign of Δflux). Since products rise
  with flux, that sign IS the regulator→product sign: `+1` activates, `−1`
  inhibits, `0` negligible. Served as `graph.signs[reaction][species]`.
  Honest caveat: it's the *local* sign at the diagnosis operating point (a Hill
  that flips numerator/denominator regime elsewhere could differ) — good enough
  to surface a backwards arrow.
- **Frontend (module views):** activating edges keep the arrowhead; inhibiting
  edges get an SBGN **tee bar** marker. Flux still drives width/color/animation.
  Tooltip gains a plain sentence: *"TGF-β inhibits Helper T cell."*
- All-view edges are stoichiometric conversions (reactant→product) — plain
  arrows, no sign.

**Exit check:** headless screenshot of a module view shows human labels + at
least one inhibition tee; no JS errors.

### 1c. Hill-mediated regulatory edges — *built*
`model_structure.json` omits the Hill (`H_*`) rule formulas, so a cytokine that
acts only through a Hill column (IL-10 via `H_IL10`, TGF-β via `H_TGFb`) is
invisible to a bare rate-law scan — the original sign layer surfaced almost no
inhibition for that reason.
- **`hill_deps.py`** parses the generated `cpp/qsp/ode/ODE_system.cpp` `f()` body,
  which spells every Hill out as `AUX_VAR_H_X = <expr over SPVAR/PARAM>`, translates
  it to evaluable Python, and exposes the local sign of d(Hill)/d(species) (perturb
  the species, hold volume/totals fixed — direct regulator effect, not dilution).
- The server composes that with d(flux)/d(Hill) — read straight from the rate law,
  where the Hill *is* a column — so no C++ flux→reaction mapping is needed. Result:
  each reaction gets an `influencers` list (direct species + Hill drivers) and
  `graph.signs` gains the composed cytokine→target edges (≈48 new, all correctly
  signed: IL-10 ⊣ maturation, TGF-β → Treg / → Th-exh, IL-12 → maturation, IFN-γ →
  CXCL9, IL-6 → iCAF/MDSC …). Frontend `rxInfluencers` uses the server list, so both
  module and all-view "regulation" edges include them. Signs, not magnitudes (unit
  factors are positive constants → can't flip a monotonic derivative's sign).

---

## Phase 2 — Knockout / block interventions — *built*

Biologists reason in *experiments they've run*: knockouts and blocking
antibodies, not continuous slider drags. Give them that verb.

**Built:** `interventions.json` (13 presets, params verified against the template
XML at startup — mismatches dropped). A **Perturb** strip of toggle buttons above
the diagram; each toggles its overrides into a separate `INT_OVR` layer merged over
the slider `OVR` (`effectiveOverrides()`), re-simulates, and highlights amber. The
no-override baseline (Δ reference) is untouched, so **baseline (your Δ)** coloring
reads the intervention's effect straight off the diagram. `clear` resets all; a per-
slider `⊘` knocks a single param to 0. `?int=name,name` presets active interventions.
Verified: Block TGF-β → TGF-β≈0, Treg ×0.27, Th-exh ×0.32, collagen ×0.28.

Original design notes:
- `interventions.json`: curated named interventions → `{param: value}` presets
  with a one-line plain description, e.g. **Block TGF-β** (zero the TGF-β
  secretion rates), **Deplete CD8** (zero CD8 recruitment/proliferation),
  **Block PD-1** (nivolumab dose), **Block IL-6 / iCAF axis**, **Deplete
  M2/TAM**. Honest: each is just a set of parameter overrides — the same
  machinery as the sliders, presented as a click.
- UI: a "Perturb" strip of toggle buttons above the diagram; clicking one
  applies its overrides (stacking with sliders), re-simulates, and the cascade
  re-settles. This turns review into falsifiable predictions the expert can
  check against experience ("block TGF-β and exhaustion doesn't fall → model's
  wrong").
- Power-user affordance: a `⊘` "zero" button on each slider.

---

## Phase 3 — Annotation capture

The point of the session is to harvest expert dissent; right now it evaporates
when the meeting ends.
- Click a node, an edge, or empty canvas → a comment popup ("missing IL-6→Treg
  edge", "sign backwards", "no clinician believes this number"). Annotations
  render as pins on the element / at the point.
- Persist: `POST /annotations` → `notes/tools/model_explorer_review_notes/<scenario>.json`
  (server-side so it survives reloads and is shareable), mirrored in
  localStorage. **Export** button → download the set as Markdown for the
  post-review worklist.

---

## Phase 4 — Physiological-plausibility panel

Reframe "is this wrong" from calibration-z (which tempts fit-chasing) to
"is this biologically possible" — the actual review question, in their terms.
- Load `tests/qualitative_bounds.yaml`; evaluate the `SNAPSHOT_OBSERVABLES`
  (14 of 20 bounds are single-snapshot-computable) at the endpoint; show a
  green/amber/red **plausible?** row per bound with the `evidence_snippet`
  verbatim quote + citation on hover.
- Sits alongside (not replacing) the calibration-target panel; for the biologist
  audience it's the headline, the z-panel is "ballpark only."

---

## Phase 5 — Trajectory small-multiples — *built*

Experts critique *curve shape* better than almost anything ("CD8 should peak
~day 7 then contract; that peak's too late; it shouldn't be monotonic").
- **Built:** a "Key trajectories" panel in the right column — sparklines for a
  curated set (`TRAJ_SPECIES`, 12: tumor burden, CD8/exhausted/Treg/TAM/MDSC,
  IFN-γ/TGF-β/IL-10, CAF/collagen). Current run (cyan) over the no-override baseline
  (grey), amber marker at the scrubbed time, value + ×(vs baseline). Uses the
  trajectory already in `curResult` — no new sim; the marker/value update on scrub
  (`updateTrajMarker` in `paintFrame`), paths rebuild per sim (`renderTrajectories`).
  Reads the intervention/param effect off the curve shape (block TGF-β → Treg cyan
  drops below grey). Optional light expected-shape sketch overlay per curve, deferred.

---

## Phase 6 — Progressive disclosure — *built*

- **Built:** added an **Overview** module (first in `MODULES`, whiteboard-level
  cancer-immunity cycle: cancer → antigen → mcDC1 → CD8 → killing, with Treg / TAM /
  MDSC / myCAF / collagen / TGF-β / IL-10 / IFN-γ regulators) and made it the default
  view (`default_view` in `/meta`; frontend `VIEW = META.default_view` unless `?view`).
  "All compartments" is now the explicit "show me everything" step, not the landing.

---

## Priority / sequencing

1 (legibility) → 2 (interventions) → 3 (annotations) are the core review loop
and should land in that order. 4 (plausibility) rides cheaply on the existing
qualitative-bounds infra. 5 and 6 are polish. Nothing here touches the model,
priors, or calibration targets — it's all presentation over the existing
`qsp_sim` trajectory.

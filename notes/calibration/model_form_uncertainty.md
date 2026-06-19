# Model-form uncertainty and the limits of the reported posterior

*For the eventual writeup — the limitations / validation-philosophy section.
Recorded 2026-06-19.*

The headline calibration result is a posterior over the QSP parameters, with
credible intervals. Those intervals are honest about one thing only: the spread
of parameter values consistent with the calibration targets *given the model we
finally settled on*. They are not the full uncertainty, and we should say so
plainly rather than let the interval widths speak for themselves.

## The forking-paths problem is the whole build history, not the version count

It is tempting to bound the selection problem by the ~26 Wasserstein-labelled
versions (v5 through v26) of the recent convergence loop. That is a drastic
undercount. The real set of researcher degrees of freedom is the entire history
of building this model: every module we added, every mechanism we rewrote (the
three-subtype CAF split, the cDC1/cDC2 split, the Tpex reservoir, the IL-1/iCAF
reformulation, the ECM rewrite), every calibration target we chose to extract
versus defer, every qualitative bound we encoded, and every prior we re-anchored
long before we started recording a convergence metric. Many of those choices were
made at least partly because something looked wrong and the change made it look
right. The labelled-version loop is just the most recent slice, the one where the
selection was explicit and metric-driven.

We cannot reconstruct that decision tree, and we cannot price it. There is no
retrospective likelihood-ratio penalty that captures all the models we would have
built had the data come out differently. So the model-form uncertainty — the
uncertainty over *which model* — is, for a bespoke mechanistic model of this
complexity, effectively unquantifiable after the fact. This is not a failure
specific to this project; it is the known soft underbelly of mechanistic / QSP
modelling generally, and it is exactly why such models are validated on
out-of-sample prediction rather than on the tightness of their credible intervals.

## Not every choice inflates confidence equally

The history is not one undifferentiated curve-fit. The changes fall on a spectrum
of how much they bias the reported uncertainty:

- **Biology-anchored structure** — e.g. "PDAC has three CAF subtypes," "DCs split
  into cDC1/cDC2 with these priming roles." These came from independent single-cell
  literature that has nothing to do with our calibration residuals. They still carry
  structural uncertainty (the biology could be incomplete), but they *import* outside
  information rather than selecting on our outcome. Lower risk.
- **Submodel targets** — anchored to in-vitro / ex-vivo experiments orthogonal to the
  calibration observables. Same character: external constraint, not residual-chasing.
- **Residual-driven choices** — the Wasserstein loop, prior re-centerings picked
  because they lowered W, targets excluded because they conflicted with others. These
  are the dangerous ones: direct selection on the scored metric.

So large parts of the model are pinned by information that was never selected against
the calibration targets. That does not rescue the credible intervals, but it does mean
the model-form uncertainty is smaller than "we could have built anything."

## What this means for trust, and for the writeup

The practical consequence is that interval width is the wrong currency of trust here.
The reported posterior should be presented as *conditional on the model form*, and it
understates total uncertainty on two counts: the structural choice is not propagated,
and selection on the same metric we score makes the in-sample fit optimistically biased.

The held-out validation (`overtuning_validation.md`) measures the *second* of those —
the generalization gap (heldout_W − in_sample_W) is a direct empirical estimate of the
selection optimism. It is reassuringly small on the core (cross-arm scenario-out gap
+0.10). But it quantifies the optimism; it does not widen the posterior, and it says
nothing about the first count (structural uncertainty).

The thing that is genuinely immune to the entire forking-paths critique is
out-of-distribution prediction — data that never touched a single choice in the whole
history. The clinical OOD check (1-year tumor diameter landing on a number we never
calibrated to) is worth more than any interval, because nothing in the build tree,
recent or ancient, could have tuned to it. That is the validation that survives the
objection.

Concrete stance for the writeup:

1. Report the posterior as model-form-conditional, and state the limitation in the
   open rather than burying it.
2. Structure the validation section around out-of-sample / held-out / OOD prediction
   as the headline evidence — not around posterior interval widths.
3. Use the held-out gap as the empirical handle on selection optimism, and be explicit
   that it does not capture structural uncertainty.
4. Going forward, lock a held-out set before further model changes (it bounds *future*
   selection only — it does nothing for the past). Bayesian model averaging across the
   last few topologies captures only a recent slice of structural variation, so report
   it as a partial lower bound, not a complete accounting.

The bottom line we should be comfortable writing: the number we report is not "the
uncertainty," it is "the uncertainty given this model," and the trust comes from
out-of-sample hits, not from how narrow the bands are.

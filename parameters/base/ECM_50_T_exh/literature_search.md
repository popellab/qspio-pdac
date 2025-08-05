Top Studies for ECM_50_T_exh

Ranked Recommendations

1. Kuczek 2019 – Journal for ImmunoTherapy of Cancer

DOI: 10.1186/s40425-019-0556-6
Why #1: Direct, quantitative ECM–T-cell study with explicit collagen concentrations (1 vs 4 mg/mL) and transcriptional/functional readouts, making it the cleanest anchor for an ECM half-max estimate. Human T cells in 3D collagen; exhaustion gene programs increase at higher collagen.  ￼
Data: CD8 activity and “exhaustion” program vs collagen density; reduced proliferation and cytotoxicity; RNA-seq heatmaps for exhaustion markers.
Location: Fig. 1 (states 1 vs 4 mg/mL collagen setup) and Figs. 3–4 (exhaustion/effector gene heatmaps, GO terms); Methods specify 3D gel conditions.  ￼
Quality: HIGH
Expected Value: Half-max likely between ~1–4 mg/mL based on the step-change (best extracted by digitizing Figs. 3–4).

⸻

2. Peng 2020 – Nature Communications

DOI: 10.1038/s41467-020-18298-8
Why #2: Mechanistic link (collagen→CD18→LAIR1→SHP-1) driving PD-1⁺TIM-3⁺ CD8 exhaustion; includes defined collagen embedding concentration and very clear flow endpoints. While lung cancer–oriented, mechanism is ECM-centric and generalizable.  ￼
Data: Flow cytometry of PD-1⁺TIM-3⁺ exhausted CD8s with/without collagen and pathway inhibitors; 3D Matrigel/collagen at 1.5 mg/mL.
Location: Fig. 4 (panels i–k) for PD-1⁺TIM-3⁺ frequency; Methods: “In vitro co-culture and 3D Matrigel/collagen culture assays” explicitly states 1.5 mg/mL collagen.  ￼
Quality: HIGH
Expected Value: A single concentration (1.5 mg/mL) induces a robust exhaustion shift; useful as an anchor point.

⸻

3. Zhang 2024 – Translational Oncology

DOI: 10.1016/j.tranon.2024.102113
Why #3: Shows dose-dependent collagen gel effects on CAR-T exhaustion via IL4I1→AHR signaling; explicitly notes “gels of different dose collagen”, indicating a usable dose–response. Cancer type is gastric, but the ECM–T cell axis is directly quantified.  ￼
Data: CAR-T inhibitory receptor expression and cytokines after co-culture with tumor cells pre-cultured on different-dose collagen gels; long/short-term cytotoxicity.
Location: Fig. 1 (CAR-T exhaustion; note on “gels of different dose collagen”), Figs. 3–5 (mechanism; AHR metabolites).  ￼
Quality: MEDIUM–HIGH
Expected Value: Half-max can likely be bracketed from the “different dose” series once specific mg/mL values are read from Methods/Supplement (should be extractable).

⸻

4. Fuller 2024 – JCI (“Oncogene-induced matrix reorganization controls CD8⁺ T cell function in the soft-tissue sarcoma microenvironment”)

DOI: 10.1172/JCI167826
Why #4: Dissects ECM composition effects on T-cell dysfunction; COLVI induces PD-1/TIM-3 co-expression and impairs autophagy in CD8s; hydrogels mixing purified collagens provide quantifiable matrix conditions (though concentrations are often %/µg/mL, not always mg/mL).  ￼
Data: Flow (PD-1/TIM-3), cytolysis, autophagy markers for CD8 T cells on COLI±COLVI hydrogels.
Location: Fig. 3B–C, J–K (PD-1/TIM-3), Fig. 6 (autophagy readouts); text around L220–L240, L284.  ￼
Quality: HIGH
Expected Value: Good for mechanistic bounds; specific mg/mL values may need conversion if given as % w/v.

⸻

5. Ramos 2021 – eLife (“Cancer immunotherapy by NC410, a LAIR-2 Fc protein blocking LAIR1–collagen interactions”)

DOI: 10.7554/eLife.62927
Why #5: Validates the collagen–LAIR1 axis by reversing T-cell suppression with a decoy; while not a collagen titration, it’s strong human-centric mechanistic evidence to support mapping ECM levels to exhaustion via LAIR1. Useful for model mechanism cred and cross-validation.  ￼
Data: In vivo efficacy and T-cell functional restoration upon LAIR1 blockade in collagen-rich settings.
Location: Main text figures demonstrating NC410 rescue of T cell function in collagen-rich tumors.  ￼
Quality: HIGH
Expected Value: Indirect; supports functional linkage rather than a numeric ECM_50.

⸻

Search Methodology
	•	Parameter Context: ECM_50_T_exh is the half-maximal ECM concentration (mg/mL) that induces T-cell exhaustion (e.g., PD-1/TIM-3⁺ phenotype, reduced effector function).
	•	Model Role: In the SimBiology model, ECM_50_T_exh parameterizes the Hill term ECM/(ECM_50+ECM) modulating the exhaustion reaction rate (T → T_exh), so we prioritized dose–response data using mg/mL ECM (collagen/gel) with exhaustion readouts.
	•	Search Focus:
	•	ECM concentration-controlled experiments (preferably collagen I; also COLVI and HA considered for PDAC context).
	•	Human T cells or human-relevant co-cultures, 3D collagen mg/mL values, and PD-1/TIM-3/LAG-3/TOX/CD39 endpoints.
	•	PDAC specificity where available; otherwise closest in vitro/ex vivo human or animal with clear ECM control.
	•	Date Conducted: August 5, 2025 (America/Denver)

Notes:
	•	#1 (Kuczek 2019) gives the cleanest mg/mL anchors (1 vs 4 mg/mL) with exhaustion-program upregulation.  ￼
	•	#2 (Peng 2020) provides mechanistic validation and a defined 1.5 mg/mL collagen condition tied to PD-1⁺TIM-3⁺ CD8 T-cell frequencies.  ￼
	•	#3 (Zhang 2024) explicitly states different-dose collagen gels with CAR-T exhaustion, enabling curve fitting once Methods/SI concentrations are extracted.  ￼
	•	PDAC-specific ECM→exhaustion dose curves are sparse; HA-depletion and collagen-targeting PDAC papers mostly impact infiltration/pressure rather than directly reporting exhaustion vs mg/mL, so they were not prioritized. (Background PDAC ECM resources: reviews and HA studies.  ￼ ￼)

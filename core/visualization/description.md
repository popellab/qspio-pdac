Totally—here’s a **placement-focused, plaintext spec** you can drop into docs or use to drive code. I express everything in a **normalized canvas** (x,y in [0–1] where (0,0)=bottom-left, (1,1)=top-right). You can scale to any figure size; all relative geometry is preserved. I also include **neighbor/ordering relations** (e.g., “node A is left of node B, aligned by top edge”) so it’s readable without coordinates.

---

# 0) Canvas and containers

* **Canvas**: normalized 1.0 × 1.0.
* **Top band (Peripheral)**: full width; height ≈ 0.16 of canvas.
  Rect: x ∈ [0.00, 1.00], y ∈ [0.84, 1.00]. Label “Peripheral” sits at band’s top-right margin.
* **Main panels below Peripheral** share a common bottom at y=0 and a common top at y=0.84:

  * **Primary dLNs (left)**: x ∈ [0.00, 0.46], y ∈ [0.00, 0.84]. Label at bottom-left inside margin.
  * **Central (middle)**: x ∈ [0.46, 0.70], y ∈ [0.00, 0.84]. Title “Central” near top; subtitle “Transport Through Lymphatic System” above bottom edge.
  * **Primary Tumor (right)**: x ∈ [0.70, 1.00], y ∈ [0.00, 0.84]. Label “Primary Tumor” at bottom-right inside margin.

---

# 1) Peripheral band: node placement

Horizontal row, slightly below the band’s top edge. Vertical center of nodes ≈ y=0.92. Left→right ordering:

| Node  | Position (x,y) | Relative notes                         |
| ----- | -------------- | -------------------------------------- |
| nTCD8 | (0.18, 0.92)   | Leftmost of the five; spacing uniform. |
| nTCD4 | (0.35, 0.92)   | Right of nTCD8.                        |
| Teff  | (0.53, 0.92)   | Center-ish of the band.                |
| Th    | (0.69, 0.92)   | Right of Teff.                         |
| Treg  | (0.84, 0.92)   | Rightmost in band.                     |

**Edges** (band-level routing):

* Downward **traffic** (solid arrows) from Peripheral nodes drop into the **Central** top edge (y≈0.84) with simple L-shaped routes (vertical down then horizontal into Central).

  * From Teff (0.53,0.92) → Central top (enter near x≈0.58).
  * From Th (0.69,0.92) → Central top (enter near x≈0.58).
  * From Treg (0.84,0.92) → Central top (enter near x≈0.58).

---

# 2) Primary dLNs (left panel): grid & nodes

Arrange as a **two-column activation cascade** centered in the panel’s upper/mid area with mAPC low-left and IL-2 near mid-right. Vertical spacing is regular (about 0.13 canvas units).

**Column layout**:

* Col-L (naïve): x≈0.08
* Col-R (activated/differentiated): x≈0.20

**Rows** (top→bottom):

* Row-1 y≈0.76: nTCD8 (L) → aTCD8 (R)
* Row-2 y≈0.63: nTCD4 (L) → aTCD4 (R)
* Row-3 y≈0.50: Treg (R)
* Row-4 y≈0.37: Th (R)
* Teff sits at (0.20, 0.63) **below aTCD8** (or you can treat it as the R-side of Row-1.5 at y≈0.63).

**Exact node points (x,y)**:

* nTCD8 (0.08, 0.76)
* aTCD8 (0.20, 0.76)
* Teff  (0.20, 0.63)   ← under aTCD8
* nTCD4 (0.08, 0.63)
* aTCD4 (0.20, 0.63)
* Treg  (0.20, 0.50)
* Th    (0.20, 0.37)
* mAPC  (0.03, 0.30)   ← low-left corner region
* IL-2  at ~ (0.23, 0.50) (small circular or pill node just to the right of Treg)

**Edges** (solid = activation, wavy = cytokine, dashed = modulatory):

* mAPC → nTCD8: curved **activation** arc from (0.03,0.30) up-left-to-right into nTCD8’s west edge.
* mAPC → nTCD4: similar activation arc feeding nTCD4 west edge.
* nTCD8 → aTCD8: short horizontal activation (left→right).
* aTCD8 → Teff: short vertical activation down (top→bottom).
* nTCD4 → aTCD4: short horizontal activation (left→right).
* aTCD4 → Th: vertical activation down (to (0.20,0.37)).
* aTCD4 → Treg: vertical activation down (to (0.20,0.50)).
* IL-2 → Teff, IL-2 → Treg: **wavy cytokine** arrows radiating from IL-2 toward those nodes.
* From the **Central “Antibody Infusion”** box, **dashed modulatory** arcs enter this panel targeting Treg and Teff (e.g., an arc from Central center-left into dLN mid-right).

**Trafficking up to Peripheral** (solid traffic arrows):

* From dLN Teff/Th/Treg/aTCD8/aTCD4 → go **upward** to the top of the dLN panel, then **right-angle** into the bottom of the corresponding Peripheral node (L-shaped: short up, then over).

---

# 3) Central (middle column): therapy + transport

**Key elements**:

* **Antibody Infusion** box centered mid-high: (0.58, 0.55); size ~ 0.14W × 0.07H of canvas.
* “Y” glyph near the infusion box top edge: (0.58, 0.63).
* **Sinks** (∅) vertically stacked above infusion: (0.58,0.78) and (0.58,0.70).
* **Chemo** “○” and **Radio** “⚡” flanking just below the infusion box: (0.56,0.50) and (0.61,0.50).

**Flow/edges**:

* **Peripheral→Central**: the three downward traffic arrows from Peripheral (Teff, Th, Treg) terminate along Central’s top edge near x≈0.58.
* **Central→Tumor**: three downward traffic routes from Central bottom edge (y≈0.00+panel top 0.84, so “down” is toward Tumor’s top edge y≈0.84) branch to:

  * Cancer vicinity: target near (0.76, ~0.78)
  * Tumor mAPC top: target near (0.87, ~0.60+)
  * Tumor Teff top: target near (0.87, ~0.41)
* **Modulatory (dashed)** from infusion:

  * To **dLN Teff**: a gentle leftward arc entering dLN at y≈Teff+0.02.
  * To **dLN Treg**: a slightly steeper arc to the Treg north-east quadrant.

---

# 4) Primary Tumor (right panel): layout

Think of this as **three staggered columns**:

* Left tumor column near x≈0.76 (Cancer/Debris).
* Middle-right column near x≈0.87 (APC/Teff/Texh and M1/M2).
* A suppressor diagonal (MDSC/Treg/Th) bridging between them.

**Nodes (x,y)**:

* Cancer (0.76, 0.76) — top-left of tumor content.
* M1 Mac (0.87, 0.76) — horizontally aligned with Cancer top.
* M2 Mac (0.87, 0.63) — directly below M1.
* Debris (0.76, 0.63) — directly below Cancer; aligned with M2 height.
* mAPC (0.87, 0.56) — a bit below M2; horizontally aligns with Teff column.
* Teff (0.87, 0.40) — below mAPC, same x.
* Texh (0.87, 0.29) — below Teff, same x.
* MDSC (0.80, 0.47) — between Cancer/Debris and Teff/Texh columns.
* Treg (0.83, 0.36) — diagonally down-right from MDSC.
* Th   (0.86, 0.44) — slightly above/right of Treg, below mAPC.

**Soluble mediators (small nodes)**:

* IFNγ (0.89, 0.805) — above/right of M1; points to M1.
* IL-12 (0.905, 0.515) — just to the right/below mAPC; points to Teff/Th context (often drawn as APC product).
* IL-10 (0.935, 0.515) — right of IL-12; points to M2 polarization.
* TGF-β (0.815, 0.36) — left of Treg; points to Treg.
* CCL2 (0.805, 0.765) — left/below Cancer top; points toward MDSC.
* NO (0.80, 0.435) — close to MDSC; points to Teff.
* Arg-I (0.785, 0.415) — close to MDSC; points to Teff.

**Stromal labels**:

* “ECM  CAF  Fib  APC” sit along the tumor panel’s bottom-right margin (y≈0.02 above panel bottom), right-aligned.

**Edges**:

* **Therapy → Cancer** (dashed modulatory): arcs from Central Chemo (0.56,0.50) and Radio (0.61,0.50) into Cancer’s west edge (0.76,0.76).
* **Cancer → Debris** (solid activation-like “flow” of death): vertical down arrow from Cancer to Debris.
* **mAPC → Teff** and **mAPC → Th**: short downward/rightward activation arrows from (0.87,0.56) to (0.87,0.40) and to (0.86,0.44).
* **Teff ⊣ Cancer** (bar-headed inhibition): horizontal/diagonal from Teff (0.87,0.40) up-left to Cancer (0.76,0.76). (Often drawn as a rising diagonal.)
* **IFNγ → M1** (wavy cytokine): short down-left arrow from (0.89,0.805) to (0.87,0.76).
* **IL-10 → M2** (wavy): short left arrow from (0.935,0.515) to (0.87,0.63).
* **TGF-β → Treg** (wavy): short right arrow into Treg from (0.815,0.36).
* **CCL2 → MDSC** (wavy/chemokine): arrow from (0.805,0.765) down-right to (0.80,0.47).
* **MDSC ⊣ Teff** (bar-headed): diagonal down-right (0.80,0.47 → 0.87,0.40).
* **NO → Teff** and **Arg-I → Teff** (wavy): short arrows from near MDSC to Teff.

**Trafficking from Central**:

* From Central bottom (x≈0.58,y≈~0.00 of that panel) route three **traffic** paths downward/right to:

  * near Cancer top (0.76,0.78),
  * mAPC top (0.87,~0.60),
  * Teff top (0.87,~0.41).

---

# 5) Legend (lower-left of canvas)

* A small rounded box near (0.01, 0.02) with four line-style exemplars and therapy symbols:

  * Solid arrow = Activation/flow; Bar-headed = Inhibition; Dashed = Modulatory; Wavy = Cytokine; Symbols: **Y** (antibody), **⚡** (RT), **○** (Chemo).

---

# 6) Relative/ordering constraints (readable without numbers)

**Panel geometry**

* Peripheral spans full width above all other panels.
* dLNs left of Central; Central left of Tumor. All three share the same vertical extent under Peripheral.
* Central is narrower than either dLNs or Tumor.

**dLNs**

* The naïve (nTCD8, nTCD4) column is **left** of the activated/differentiated column (aTCD8/Teff, aTCD4/Treg/Th).
* **aTCD8 sits directly right of nTCD8**; **Teff** sits **directly below** aTCD8.
* **aTCD4 sits directly right of nTCD4**, with **Treg** directly below aTCD4 and **Th** further below.
* **mAPC** anchors the **lower-left** of the dLN; arcs rise to both naïve nodes.
* **IL-2** is **right-adjacent** to Treg, with wavy arrows to Treg and Teff.

**Central**

* **Antibody Infusion** is centered in the Central column, **below** the sinks and **above** chemo/RT icons.
* **Dashed modulatory** arcs fan **left** into the dLN and **right** into the tumor.
* **Traffic** from Peripheral comes **down** into the Central top edge and then **down/right** into the Tumor.

**Tumor**

* **Cancer** is **top-left** of the tumor column; **Debris** is **directly below** Cancer.
* **M1** is **top-right** aligned with Cancer; **M2** is **below** M1.
* **mAPC** is **below** M2 and **above** Teff; **Teff** is **above** **Texh**; all share x≈0.87.
* **MDSC** sits **between** Cancer/Debris and the Teff column (slightly left of Teff), with **Treg** **below-right** of MDSC and **Th** **above-right** of Treg.
* **IFNγ** sits **above-right** of M1; **IL-12/IL-10** sit **to the right** of mAPC; **TGF-β** sits **left** of Treg; **CCL2** is **above-left** of MDSC.
* **Teff inhibits Cancer** along a **rising diagonal** (Teff lower-right → Cancer upper-left).
* **Chemo/RT** dashed arrows enter Cancer from the **west (left)** side.

---

# 7) Tolerances & how to use

* The coordinates above target a **near pixel-match** with the diagram. When recreating, allow a **±0.005–0.01** tolerance in x/y for snapping to your font metrics and node sizes.
* If your node boxes differ (fonts, padding), preserve **relative alignments**:
  “directly below”, “same x”, “same y”, “left-of/right-of by one column”, and “staggered diagonal” are more important than exact numbers.
* For code-generation, store:

  * **Compartment bounds** as rectangles.
  * **Nodes** as `(name, compartment, x, y, type)` where `type ∈ {cell, cytokine, therapy, sink, label}`.
  * **Edges** as `(source, target, style)` where `style ∈ {activation, inhibition, modulatory, cytokine, traffic}` plus optional `route` (straight, L, curved).


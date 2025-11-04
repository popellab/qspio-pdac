# Cytokine Unit Conversion Plan: Nanomolar → Total Picograms

**Branch:** `feature/cytokine-units-to-picograms`

**Rationale:** Converting tumor-secreted cytokines/chemokines from nanomolar to total picograms to:
1. Match literature validation data format (pg/mg tissue, pg/mL lysate)
2. Remove conversion uncertainty from molecular weight and volume assumptions
3. Make ECM units physically meaningful (ECM in "nanomolar" is nonsensical for solid matrix)
4. Maintain Hill function compatibility (unit-agnostic)

---

## Species to Convert

### Tumor Compartment (V_T)

| Species | Current Units | New Units | MW (kDa) | Module(s) |
|---------|--------------|-----------|----------|-----------|
| **PDGF** | nanomolarity | picogram | 24 | fibroblast_module_enhanced |
| **CXCL12** | nanomolarity | picogram | 8 | fibroblast_module_enhanced |
| **IL-6** | nanomolarity | picogram | 21 | fibroblast_module_enhanced |
| **TGF-β** | nanomolarity | picogram | 25 | fibroblast_module_enhanced, Th_module, Teff_module |
| **CCL2** | nanomolarity | picogram | 8.7 | macrophage_module, MDSC_module |
| **IL-10** | nanomolarity | picogram | 18 | macrophage_module |
| **IL-12** | nanomolarity | picogram | 70 | macrophage_module |
| **IFN-γ** | nanomolarity | picogram | 17 | Teff_module, Th_module |

### Lymph Node Compartment (V_LN)

| Species | Current Units | New Units | MW (kDa) | Module(s) |
|---------|--------------|-----------|----------|-----------|
| **IL-2** | nanomolarity | picogram | 15.5 | Teff_module, Treg_module |

### NOT Converting (keep nanomolar)

- **Drugs** (checkpoint inhibitors, chemotherapy): Stay in nM (standard PK units)
- **Small molecules in blood** (glucose, etc.): Stay in nM if present

---

## Conversion Formula

### From Current State (nM in V_T) to New State (total pg)

For species with concentration C [nM] in volume V [L]:

```
Total amount [pg] = C [nM] × V [L] × MW [kDa] × 10^6
```

**Example: CXCL12**
- Current: 6 nM in V_T = 4.7 mL = 0.0047 L
- MW = 8 kDa
- Total pg = 6 × 0.0047 × 8 × 10^6 = **225,600 pg** = 0.226 ng

### For Initial Conditions

If parameter specifies concentration C₀ [nM]:
```
Initial amount [pg] = C₀ [nM] × V_compartment [L] × MW [kDa] × 10^6
```

**Note:** For tumor compartment, V_T changes dynamically (grows with tumor), so steady-state levels will scale with tumor size (biologically realistic!).

---

## Parameter Changes Required

### 1. Secretion Rate Parameters

**Current format:**
```matlab
k_CXCL12_sec.Value = 1e-10;
k_CXCL12_sec.Units = 'nanomolarity*liter/(cell*day)';
```

**New format:**
```matlab
k_CXCL12_sec.Value = X;  % To be calculated
k_CXCL12_sec.Units = 'picogram/(cell*day)';
```

**Conversion:**
```
k_new [pg/(cell*day)] = k_old [nM*L/(cell*day)] × MW [kDa] × 10^6
```

### 2. Degradation Rate Parameters

**No change in value or units!**
```matlab
k_CXCL12_deg.Value = 2.0;  % Unchanged
k_CXCL12_deg.Units = '1/day';  % Unchanged
```

### 3. EC50 Parameters (Hill Functions)

**Current format:**
```matlab
CXCL12_50_Texcl.Value = 0.1;
CXCL12_50_Texcl.Units = 'nanomolarity';
```

**New format:**
```matlab
CXCL12_50_Texcl.Value = X;  % To be calculated
CXCL12_50_Texcl.Units = 'picogram';
```

**Conversion (need typical tumor volume):**
```
EC50_new [pg] = EC50_old [nM] × V_typical [L] × MW [kDa] × 10^6
```

**Challenge:** EC50 from literature is a *concentration*, but we need *total amount*.

**Solution:** Use a reference tumor volume (e.g., V_ref = 4.7 mL = 0.0047 L for 3cm diameter tumor):
```
EC50_pg = EC50_nM × V_ref × MW × 10^6
```

Hill function becomes tumor-size dependent (which is biologically reasonable - larger tumors need more CXCL12 for same effect).

**Alternative:** Could use concentration-based Hill function:
```matlab
% Define effective concentration
CXCL12_eff = CXCL12_pg / V_T;  % pg/L
CXCL12_50_eff = EC50_nM * MW * 10^6;  % pg/L
H = CXCL12_eff / (CXCL12_50_eff + CXCL12_eff);
```

### 4. Baseline Parameters (e.g., TGFbase)

**Current:**
```matlab
TGFbase.Value = 0.016;
TGFbase.Units = 'nanomolarity';
```

**New:**
```matlab
TGFbase.Value = X;  % To be calculated per tumor size
TGFbase.Units = 'picogram';
```

---

## Reaction Rate Changes

### Secretion Reactions

**Current:**
```matlab
reaction = addreaction(model,'null -> V_T.CXCL12');
set(reaction,'ReactionRate','k_CXCL12_sec * V_T.aPSC');
% Rate: [nM*L/(cell*day)] * [cells] = [nM*L/day]
% SimBiology converts to d[CXCL12]/dt = rate/V_T = [nM/day]
```

**New:**
```matlab
reaction = addreaction(model,'null -> V_T.CXCL12');
set(reaction,'ReactionRate','k_CXCL12_sec * V_T.aPSC');
% Rate: [pg/(cell*day)] * [cells] = [pg/day]
% SimBiology: d[CXCL12]/dt = [pg/day] (amount mode)
```

**Change needed:** Species must be in **'amount' mode**, not 'concentration' mode.

### Degradation Reactions

**Current:**
```matlab
reaction = addreaction(model,'V_T.CXCL12 -> null');
set(reaction,'ReactionRate','k_CXCL12_deg * V_T.CXCL12 * V_T');
% Rate: [1/day] * [nM] * [L] = [nM*L/day]
% SimBiology: d[CXCL12]/dt = rate/V_T = [nM/day]
```

**New:**
```matlab
reaction = addreaction(model,'V_T.CXCL12 -> null');
set(reaction,'ReactionRate','k_CXCL12_deg * V_T.CXCL12');
% Rate: [1/day] * [pg] = [pg/day]
% SimBiology: d[CXCL12]/dt = [pg/day] (amount mode)
```

**Change needed:** **REMOVE the `* V_T` factor** from degradation rates!

---

## Implementation Steps

### Phase 1: Update Species Definitions (ALL MODULES)

1. Change `'InitialAmountUnits','nanomolarity'` → `'InitialAmountUnits','picogram'`
2. Ensure species is in 'amount' mode (check CapacityUnits, should be empty or 'liter')

**Files to modify:**
- `core/modules/fibroblast_module_enhanced.m`
- `core/modules/macrophage_module.m`
- `core/modules/MDSC_module.m`
- `core/modules/Teff_module.m`
- `core/modules/Th_module.m`
- `core/modules/Treg_module.m`

### Phase 2: Update Reaction Rates (ALL MODULES)

For each cytokine:

1. **Secretion reactions:** Keep as-is (but parameter values change in Phase 3)
2. **Degradation reactions:** Remove `* V_T` or `* V_C` or `* V_LN` multipliers

**Search pattern:** `k_.*_deg.*\* V_[TCL]`

### Phase 3: Update Parameters (parameters_PDAC.m)

For each converted species:

1. **Secretion rates:** Multiply by MW × 10^6
2. **Degradation rates:** No change
3. **EC50 values:** Convert using reference tumor volume
4. **Initial conditions/baselines:** Convert using reference volume
5. **Add MW parameters** for documentation

### Phase 4: Update Hill Functions

Decide on approach:
- **Option A:** Total amount (size-dependent)
  ```matlab
  H = CXCL12_pg / (CXCL12_50_pg + CXCL12_pg)
  ```

- **Option B:** Effective concentration (size-independent, RECOMMENDED)
  ```matlab
  CXCL12_per_L = CXCL12_pg / V_T;  % pg/L
  CXCL12_50_per_L = EC50_nM * MW * 1e6;  % pg/L
  H = CXCL12_per_L / (CXCL12_50_per_L + CXCL12_per_L);
  ```

### Phase 5: Update Test Scripts

1. `test_fibroblast_module.m`: Update expected ranges
   - CXCL12: "1-10 nM" → "X-Y pg" (calculate for reference tumor)
   - Add note about tumor size

2. Update test statistic calculations (no nM conversion needed)

### Phase 6: Validation

1. Run baseline simulation, check that **relative dynamics are unchanged**
2. Compare C1 (cancer), aPSC, CD8 ratios to previous calibration
3. Verify Hill functions produce same exclusion/polarization effects
4. Check that steady-state pg levels scale appropriately with V_T

---

## Calculated Conversion Factors

### Secretion Rates (multiply by MW × 10^6)

| Parameter | Current (nM*L/(cell*day)) | MW (kDa) | New (pg/(cell*day)) |
|-----------|---------------------------|----------|---------------------|
| k_CXCL12_sec | 1e-10 | 8 | 8e-4 = 0.0008 |
| k_IL6_sec_apsc | 4e-11 | 21 | 8.4e-4 = 0.00084 |
| k_TGFb_sec_apsc | 1e-10 | 25 | 2.5e-3 = 0.0025 |
| k_PDGF_sec | 5e-12 | 24 | 1.2e-4 = 0.00012 |

### EC50 Values (for V_ref = 4.7 mL = 0.0047 L)

| Parameter | Current (nM) | MW (kDa) | New (pg) |
|-----------|--------------|----------|----------|
| CXCL12_50_Texcl | 0.1 | 8 | 3,760 |
| IL6_50_MDSC | 0.2 | 21 | 19,740 |
| IL6_50_M2 | 1.0 | 21 | 98,700 |
| TGFb_50 | 0.07 | 25 | 8,225 |

### Baseline Levels

| Parameter | Current (nM) | MW (kDa) | New (pg, V_ref=0.0047L) |
|-----------|--------------|----------|-------------------------|
| TGFbase | 0.016 | 25 | 1,880 |

---

## Testing Strategy

1. **Unit test:** Convert one cytokine (CXCL12) first, verify dynamics unchanged
2. **Integration test:** Convert all PDAC-specific cytokines (CXCL12, IL-6, TGF-β)
3. **Full conversion:** Convert remaining (CCL2, IL-10, IL-12, IFN-γ, IL-2)
4. **Validation:** Run full calibration test, check all metrics match previous

---

## Risk Mitigation

**Potential issues:**
1. **SimBiology amount vs concentration mode:** Need to verify species are handled correctly
2. **V_T multiplication in degradation:** Must remove or dynamics will be wrong
3. **Hill function tumor-size dependence:** Must decide on approach (Option A vs B)
4. **Parameter magnitude changes:** Large numbers (pg) vs small (nM), check numerical stability

**Validation checkpoints:**
- ✅ Total CXCL12 secretion rate matches (cells × k_sec)
- ✅ Degradation rate fractional (k_deg × amount, not volume-dependent)
- ✅ Hill function values unchanged for same biological state
- ✅ Steady states occur at same cell ratios

---

## Files to Modify (Summary)

**Modules (species + reactions):**
- core/modules/fibroblast_module_enhanced.m
- core/modules/macrophage_module.m
- core/modules/MDSC_module.m
- core/modules/Teff_module.m
- core/modules/Th_module.m
- core/modules/Treg_module.m

**Parameters:**
- projects/pdac_2025/parameters/parameters_PDAC.m

**Tests:**
- projects/pdac_2025/test_fibroblast_module.m

**Documentation:**
- CLAUDE.md (update modeling decisions)
- This CONVERSION_PLAN.md (keep as reference)

---

## Timeline Estimate

- Phase 1-2 (species + reactions): 3-4 hours
- Phase 3 (parameters): 2-3 hours
- Phase 4 (Hill functions): 1-2 hours
- Phase 5-6 (testing + validation): 2-3 hours

**Total: 1-1.5 days of focused work**

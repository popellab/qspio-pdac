function model = tla_module(model, params)
% TLA_MODULE  Tertiary lymphoid aggregate (TLA) niche + urelumab/CD137 mechanism.
%
% Owns the entire urelumab (anti-CD137, 4-1BB agonist) effect and the
% vaccine-induced intratumoral TLA compartment it acts in. Replaces the retired
% LN division-destiny term (N_div_CD137*H_CD137 in cytokine_tcell_module).
%
% Motivation (Heumann 2023, Nat Commun 14:3650, NCT02451982 Arm C). The
% urelumab signal is NOT a bulk CD8 expansion — it is an activation-STATE
% conversion of CD8 resident inside vaccine-induced intratumoral TLAs:
%   - CD137+ fraction of within-TLA CD8: ~10% (Arm A, GVAX) / ~0% (Arm B,
%     GVAX+nivo) / ~75% (Arm C, +urelumab)            [Fig 5b]
%   - general within-TLA CD8 NUMBER is flat across arms [Suppl Fig 9]
%   - bulk cytotoxic (GZMB+) fraction unchanged          [Fig 5c]
%   - a small activated subset (2-4%) appears in the vicinity OUTSIDE the TLA
%     only in Arm C (egress)                             [Fig 5d]
%
% Design (Tier 1 — tagged V_T sub-pools, not a new compartment). The aggregate
% and the CD8 states inside it are sub-pools of V_T, seeded ONLY by the GVAX
% depot, so the calibrated baseline / Arm-A / Arm-B fit is untouched (all TLA
% species are zero without vaccine).
%
% State:
%   CD8_TLA       cell  V_T species; resident within-TLA CD8 (resting / CD137-)
%   CD8_TLA_act   cell  V_T species; CD137+ activated within-TLA CD8 (Heumann obs)
%   TLA           []    dimensionless PARAMETER with a rate rule (abstract niche
%                       fraction [0,1); not a physical pool -> not a species)
%   CXCL13        nM    PARAMETER (quasi-steady repeatedAssignment, not a species/
%                       ODE) — fast chemokine turnover; avoids a stiff fast mode
%
% Rules:
%   H_CD137_T = V_T.aCD137/(V_T.aCD137 + CD137_50)            (tumor urelumab Hill)
%   CXCL13    = (k_CXCL13_sec*V_ID.mAPC + k_CXCL13_ff*V_T.CD8_TLA)/(k_CXCL13_deg*V_T)
%   H_CXCL13  = CXCL13/(CXCL13 + CXCL13_50_TLA)
%   d(TLA)/dt = k_TLA_form*H_CXCL13*(1-TLA) - k_TLA_decay*TLA (rate rule)
%   CD8_T_tot = V_T.CD8 + V_T.CD8_TLA + V_T.CD8_TLA_act       (carrying-cap denom)
%
% Reaction network:
%   (CXCL13 source/feed-forward/clearance and TLA formation/decay are the
%    algebraic/rate rules above, not reactions.)
%   (6)  CD8 -> CD8_TLA                 k_TLA_seq * a_TLA * CD8       (residence in)
%   (7)  CD8_TLA -> CD8                 k_TLA_release * CD8_TLA       (residence out)
%   (8)  CD8_TLA -> CD8_TLA_act         k_CD137_act*(f_act_base+(1-f_act_base)*H_CD137_T)*CD8_TLA
%   (9)  CD8_TLA_act -> CD8_TLA         k_CD137_deact * CD8_TLA_act
%   (10) CD8_TLA_act -> CD8             k_TLA_egress * CD8_TLA_act    (egress to vicinity)
%   (11) CD8_TLA -> null               k_CD8_death * CD8_TLA         (mirror bulk death)
%   (12) CD8_TLA_act -> null           k_CD8_death * CD8_TLA_act
%
% with H_CXCL13 = CXCL13/(CXCL13 + CXCL13_50_TLA).
%
% Assemble AFTER gvax_module (needs V_ID.mAPC), Teff_module (V_T.CD8,
% k_CD8_death) and pk_module('aCD137') (V_T.aCD137).
%
% Observables (defined downstream, e.g. aggregate_observables_module):
%   within-TLA CD137+ fraction        = CD8_TLA_act / (CD8_TLA + CD8_TLA_act)   [Fig 5b]
%   CD8+CD137+ % of TLA ROI cells      = CD8_TLA_act / (TLA ROI cell count)      [Fig 3b]
%   CD137+ vicinity (egressed)         = egressed fraction of bulk V_T.CD8       [Fig 5d]
%   TLA prevalence                     = V_T.TLA above threshold                 [Li/Lutz]

V_T = model.Compartment(3);

%% ---- Species (V_T sub-pools) -------------------------------------------------
% (CXCL13 is NOT a species — it is a quasi-steady repeatedAssignment parameter
% below, to avoid a stiff fast chemokine mode at the GVAX dose event.)
CD8_TLA = addspecies(V_T, 'CD8_TLA', 0, 'InitialAmountUnits', 'cell', ...
    'Notes', 'Resting (CD137-) CD8 resident within the TLA');
CD8_TLA_act = addspecies(V_T, 'CD8_TLA_act', 0, 'InitialAmountUnits', 'cell', ...
    'Notes', 'CD137+ activated CD8 within the TLA (Heumann within-TLA CD8+CD137+ observable)');

%% ---- Parameters --------------------------------------------------------------
% CD137_50 is added by parameters block / shared; add here only if absent so the
% module is self-contained if assembled standalone.
addp = @(nm) add_param_if_absent(model, params, nm);
addp('CD137_50');
addp('k_CXCL13_sec');
addp('k_CXCL13_ff');
addp('k_CXCL13_deg');
addp('CXCL13_50_TLA');
addp('k_TLA_form');
addp('k_TLA_decay');
addp('k_TLA_seq');
addp('k_TLA_release');
addp('a_TLA');
addp('k_CD137_act');
addp('k_CD137_deact');
addp('f_act_base');
addp('k_TLA_egress');

%% ---- Rules -------------------------------------------------------------------
% Tumor-local urelumab engagement (was the LN division-destiny Hill; relocated to
% V_T here). =0 when urelumab undosed (V_T.aCD137=0) so all TLA conversion sits at
% the f_act_base floor in Arms A/B.
p = addparameter(model, 'H_CD137_T', 0, 'ValueUnits', 'dimensionless', ...
    'ConstantValue', false, 'Notes', 'Hill of tumor urelumab (V_T.aCD137) gating TLA CD8 CD137-activation');
addrule(model, 'H_CD137_T = V_T.aCD137/(V_T.aCD137 + CD137_50)', 'repeatedAssignment');

% CXCL13 organizer — QUASI-STEADY (fast chemokine turnover). An algebraic
% repeatedAssignment parameter, not a species/ODE: CXCL13 equilibrates far faster
% than the niche, so integrating it as a stiff fast state only destabilizes the
% solver at the GVAX dose event. CXCL13 = (vaccine source from depot mature DCs +
% TLA-resident-CD8 feed-forward) / clearance, per V_T volume (units: nanomolarity
% = nanomole/cell/day * cell / (1/day * liter)).
p = addparameter(model, 'CXCL13', 0, 'ValueUnits', 'nanomolarity', ...
    'ConstantValue', false, 'Notes', 'CXCL13 organizer chemokine (quasi-steady; GVAX-depot source + TLA-resident-CD8 feed-forward)');
% CXCL13 has a short tissue diffusion length L = sqrt(D/k_deg) ~ 0.1-0.5 mm
% (10 kDa, GAG-binding) — two-plus orders below the tumor radius (~16 mm) — so it
% is NOT well-mixed in V_T: it concentrates over ~niche scale. The TLA-resident
% feed-forward source (k_CXCL13_ff*CD8_TLA) is therefore diluted in the LOCAL
% niche volume V_niche = TLA*V_T (TLA is the niche volume fraction), with a
% diffusion-length-pocket floor (+1e-6, the nucleation seed; avoids 0/0 at TLA=0
% and adds no new parameter). The GVAX-depot source (mature DCs in V_ID) is a
% recruitment signal, not niche-confined, so it stays diluted in the full V_T.
% NB: at QSS CD8_TLA ~ TLA, so the feed-forward term's TLA cancels — the local
% CXCL13 is a stable level set by bulk CD8 + trafficking, not a bistable switch.
addrule(model, 'CXCL13 = k_CXCL13_sec*V_ID.mAPC/(k_CXCL13_deg*V_T) + k_CXCL13_ff*V_T.CD8_TLA/(k_CXCL13_deg*(TLA + 1e-6)*V_T)', 'repeatedAssignment');

% CXCL13 saturation for niche formation.
p = addparameter(model, 'H_CXCL13', 0, 'ValueUnits', 'dimensionless', ...
    'ConstantValue', false, 'Notes', 'Hill of CXCL13 driving TLA niche formation');
addrule(model, 'H_CXCL13 = CXCL13/(CXCL13 + CXCL13_50_TLA)', 'repeatedAssignment');

% TLA niche fraction (0-1) — an ABSTRACT scalar (not a physical cell/mass pool),
% so it is a dimensionless parameter with a rate rule (an ODE) rather than a
% SimBiology species. Logistic formation toward a CXCL13-set ceiling, slow decay.
p = addparameter(model, 'TLA', 0, 'ValueUnits', 'dimensionless', ...
    'ConstantValue', false, 'Notes', 'TLA niche fraction (0-1); intratumoral tertiary lymphoid aggregate presence/size');
addrule(model, 'TLA = k_TLA_form*H_CXCL13*(1 - TLA) - k_TLA_decay*TLA', 'rate');

%% ---- Total intratumoral CD8 (mass-balance coupling to bulk dynamics) ---------
% The TLA sub-pools (CD8_TLA, CD8_TLA_act) are RELABELED bulk CD8, not new cells.
% But Teff_module's bulk-CD8 logistic source self-limits on V_T.CD8 ALONE, so
% sequestering cells into the niche would relax the carrying-capacity headroom
% and let the bulk source over-refill — inflating total intratumoral CD8 (the
% opposite of the flat-bulk-CD8 constraint). Define the true total and point the
% carrying-capacity DENOMINATOR at it so the niche cells still count against
% capacity. The proliferation PREFACTOR stays V_T.CD8 (only bulk proliferates;
% niche residence is a relabel, not a division source — decision 4).
p = addparameter(model, 'CD8_T_tot', 0, 'ValueUnits', 'cell', ...
    'ConstantValue', false, 'Notes', 'Total intratumoral CD8 (bulk + within-TLA resting + within-TLA activated); carrying-capacity denominator');
addrule(model, 'CD8_T_tot = V_T.CD8 + V_T.CD8_TLA + V_T.CD8_TLA_act', 'repeatedAssignment');

% Rewrite the bulk-CD8 logistic self-limitation to see CD8_T_tot. Modify the
% existing Teff_module reaction in place (it was added earlier in assembly), the
% same assembly-time-modification pattern macrophage_module uses. Targets only
% the denominator substring, leaving the proliferating-population prefactor.
rxnCD8pro = sbioselect(model, 'Type', 'reaction', 'Where', 'ReactionRate', ...
    'regexp', 'k_CD8_T_pro\*V_T\.CD8');
if isempty(rxnCD8pro)
    warning('tla_module:noCD8pro', ...
        'Bulk-CD8 logistic source (k_CD8_T_pro*V_T.CD8...) not found; CD8_T_tot carrying-capacity coupling not applied.');
else
    for i = 1:numel(rxnCD8pro)
        rate = get(rxnCD8pro(i), 'ReactionRate');
        % Point the carrying-capacity brake at the TOTAL CD8. The proliferation
        % PREFACTOR stays bulk V_T.CD8 (only bulk divides), and that prefactor is
        % what makes the term self-limiting: if the niche pushes CD8_T_tot past
        % capacity the brake goes negative, but the rate (proportional to bulk)
        % then decays bulk toward zero without crossing it — no max() needed, and
        % avoiding max() keeps the rate smooth for CVODE (the kink destabilizes
        % the solver at the GVAX dose event). Death is handled by separate rxns.
        newrate = strrep(rate, 'V_T.CD8/(rho_CD8_max*V_T + cell)', ...
                               'CD8_T_tot/(rho_CD8_max*V_T + cell)');
        if ~strcmp(rate, newrate)
            set(rxnCD8pro(i), 'ReactionRate', newrate);
        end
    end
end

%% ---- Reactions ---------------------------------------------------------------
% (1,2,3) CXCL13 source/feed-forward/clearance are folded into the quasi-steady
%         CXCL13 repeatedAssignment above, not reactions.
% (4,5) TLA niche formation/decay are the TLA rate rule above (parameter ODE),
%       not reactions — TLA is an abstract dimensionless niche fraction.
% (6) CD8 residence into the niche (scaled by the TLA AREA fraction a_TLA; relabels existing cells).
r = addreaction(model, 'V_T.CD8 -> V_T.CD8_TLA');
    set(r, 'ReactionRate', 'k_TLA_seq*a_TLA*V_T.CD8');
    set(r, 'Notes', 'Intratumoral CD8 sequestration into the TLA niche (scaled by the TLA AREA fraction a_TLA ~0.0055, Hiraoka 2015 — NOT the 0-1 niche-formation dial TLA, which saturates ~0.82 and over-sequestered CD8 ~150x, draining the non-LA bulk pool). Count partition matches the tla_seq_release_partition submodel target.');
% (7) CD8 return from the niche to the bulk pool.
r = addreaction(model, 'V_T.CD8_TLA -> V_T.CD8');
    set(r, 'ReactionRate', 'k_TLA_release*V_T.CD8_TLA');
    set(r, 'Notes', 'Within-TLA CD8 return to the bulk intratumoral pool');
% (8) CD137 activation-state conversion (the urelumab effect), with baseline floor.
r = addreaction(model, 'V_T.CD8_TLA -> V_T.CD8_TLA_act');
    set(r, 'ReactionRate', 'k_CD137_act*(f_act_base + (1 - f_act_base)*H_CD137_T)*V_T.CD8_TLA');
    set(r, 'Notes', 'CD8_TLA -> CD137+ activated state; urelumab-gated (H_CD137_T) with f_act_base floor');
% (9) Reversion to the resting state.
r = addreaction(model, 'V_T.CD8_TLA_act -> V_T.CD8_TLA');
    set(r, 'ReactionRate', 'k_CD137_deact*V_T.CD8_TLA_act');
    set(r, 'Notes', 'Loss of CD137+ activation state (sets the ~75% asymptote with k_CD137_act)');
% (10) Egress of activated cells to the tumor vicinity (the 2-4% outside the TLA).
r = addreaction(model, 'V_T.CD8_TLA_act -> V_T.CD8');
    set(r, 'ReactionRate', 'k_TLA_egress*V_T.CD8_TLA_act');
    set(r, 'Notes', 'Activated within-TLA CD8 migration out to the bulk tumor (Fig 5d vicinity)');
% (11,12) NOTE (2026-06-18, CD8 Proposal 1): the within-TLA CD8 deaths
%   V_T.CD8_TLA -> null     : k_CD8_death*V_T.CD8_TLA
%   V_T.CD8_TLA_act -> null : k_CD8_death*V_T.CD8_TLA_act
% were REMOVED alongside the bulk tumoral CD8 death in Teff_module.m. These
% pools are relabeled bulk CD8 (sequestered/released, not new cells), so they
% explicitly mirrored bulk turnover; with the bulk homeostatic death folded into
% the CD8_T_tot logistic saturation (the bulk source above self-limits on
% CD8_T_tot = V_T.CD8 + CD8_TLA + CD8_TLA_act), keeping a linear k_CD8_death on
% the TLA relabels would leave the sequestered fraction on the net-rate
% knife-edge and stop CD8_T_tot from cleanly pinning to rho_CD8_max. Tumoral CD8
% turnover is now entirely in the logistic; circulating CD8 death (Teff_module
% V_C/V_P/V_LN) is unchanged. See notes/calibration/d21_composition_tension_diagnosis.md.

end

function add_param_if_absent(model, params, nm)
% Add a model parameter from the params struct only if it is not already present.
existing = sbioselect(model, 'Name', nm, 'Type', 'parameter');
if ~isempty(existing); return; end
p = addparameter(model, nm, params.(nm).Value, 'ValueUnits', params.(nm).Units, ...
    'Notes', params.(nm).Notes);
p.UserData.Source = params.(nm).Notes;
if isfield(params.(nm), 'derivedFrom')
    p.UserData.derivedFrom = params.(nm).derivedFrom;
end
end

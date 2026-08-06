# role elicitation, run 1: the four-role table

Baseline. `high` had not yet split into `patient_trait` / `lumped`, there was no
`structural` role and no `bounds` field, so a bounded fraction could only surface
as `other` or as free text in `bound_risk`.

271 parameters, 3 personas (pathologist, biochemist, oncologist), gpt-5.5.
76 moves off their current role, 57 unanimous, 1 with no majority.

`votes.json` here is NOT that run: `--only` smoke tests during development
overwrote it before this directory was copied, leaving 2 rows. The 33 raw
responses survived except batch b00, whose three files were clobbered the same
way. `votes_rebuilt.json` is the reconciliation redone from the surviving raw,
covering 246 of the 271 with full 3-persona support; use that one. The 25 lost
are the first batch in pack order.

Kept as the comparison for run 2: whether the six-role table and the separate
bounds question actually helped is a question about the difference between these
two directories, and run 2 overwrites `../role/`.

Known misses in this run, all found by hand afterwards:
  Emax_ArgI_Treg  21% of patients above complete inhibition, returned `default`
                  with no bound flagged; one persona voted it WIDER
  rho_pex_max     own note says "Niche carrying-capacity density", identical to
                  the three `rho_*_max` it did move, and it was left alone
  E_ref           zero axis loadings despite its own committed rationale saying
                  it "inherits f_stroma_max's spread"
  phi_col_ref     same, and this run had just moved it to `high` for that reason

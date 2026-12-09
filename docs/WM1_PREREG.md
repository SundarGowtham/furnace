# WM-1 pre-registration: fixed phase labels, A1/A2, finite-temperature free energy

*Written 2026-12-09, before any WM-1 free energy or score has been computed. Spec: `misc/WM1_PROMPTS.md`,
with the user's changes of 2026-12-09 (P-W1-4 demoted to a secondary report; an e_hull ≤ 0.05 robustness check;
a defined-rows comparison; a power estimate). Argument node: `X_WM1`. Scripts committed with this file:
`research/wm1/{common1,stage0_labels,power,stage2_free_energy,stage3_tests}.py`. Any change after this commit is
listed under Amendments with its time and reason.*

## What was computed before this file

Labels and counts only (`research/wm1/stage0_labels.py` → `results/wm1/stage0_labels.json`, `labels.jsonl`)
and the power estimate (`research/wm1/power.py` → `results/wm1/power_mde.json`, from WM-0's published Task A
predictions). No free energy, no WM-1 rule, and no WM-1 label joined to any score.

## Data

The 655 clean Precursor Genome reactions of WM-0 (`../MIRA/results/phase24/transitions.jsonl` @ `ef0fec9`).
All 655 are in air (`action.atmosphere == "air"`); no atmosphere is assumed. Every reaction has two precursors and
one dwell temperature, 473–1373 K. Each precursor pair occurs once.

## Stage 0: phase identity (frozen)

- **Merge rule (primary).** Per reaction, the MP set is every MP formula (lowest polymorph) in the reaction's
  chemical system with MP e_hull ≤ 0.1 eV/atom (WM-0 Stage 0 lists). A refined formula keeps its identity if it is
  in the MP set; otherwise it maps to the nearest MP-set formula with the same elements when the L1 distance
  between fractional compositions is ≤ 0.02; otherwise it keeps its own formula (no structure, still new). The
  rule applies to products and precursors (no precursor maps: none is off-stoichiometric). A product that maps to
  one of the reaction's precursors is not new.
- **Change from WM-0.** WM-0 mapped only non-integer formulas, to any same-element MP formula at any e_hull. The
  e_hull filter and the extension to integer formulas absent from MP change the Task A label of 5 of 655 reactions
  (all WM-0 positives that become negatives); 52 refined formulas map.
- **Distinct rule (secondary).** Every refined formula is its own phase (no mapping). Note: this is *not* the
  WM-0 labeling (WM-0 already merged non-integer products).
- **Merge at e_hull ≤ 0.05 (secondary).** As merge, with the MP set cut at 0.05.
- **Known gap in the frozen rule.** The spec's own examples of refinement detail do not merge: Ni15O16 is itself
  an MP phase (e_hull ≤ 0.1) and keeps its identity; Co11O16 (L1 0.022 to Co23O32) and Sn1.808O4 (L1 0.044 to
  SnO2) lie just outside 0.02. 21 refined formulas sit in 0.02 < L1 ≤ 0.05 (listed in `stage0_labels.json`).
  They affect A1 only (all are single-cation oxides). The rule is kept as frozen; A1 counts them as new.

## Stage 1: tasks (counts from `results/wm1/stage0_labels.json`)

Cations = elements other than O, C, H, N. A new phase is **single** if its cations lie within one precursor's,
**cross** if they include cations of both precursors.

- **A1** (single-precursor change): any single new phase. All 655 reactions.
- **A2** (cross-reaction; the task that matters): any cross new phase. Excludes the 9 reactions whose precursors
  share a cation (BaCO3+BaO2, five Mn-oxide pairs, Fe2O3+Fe3O4, Fe2O3+FeC2O4, KH2PO4+(NH4)2HPO4): 646 reactions.

| rule | A positives | A1 positives / 655 | A2 positives / 646 |
|---|---|---|---|
| merge (primary) | 385 | 296 (45.2%) | 128 (19.8%) |
| distinct | 449 | 375 (57.3%) | 128 (19.8%) |
| merge, e_hull ≤ 0.05 | 381 | 292 (44.6%) | 128 (19.8%) |

41 reactions are positive on both A1 and A2 (merge). **The A2 labels are identical under all three rules**; only A1
moves (79 A1 labels differ between merge and distinct).

## Stage 2: free energy at the dwell temperature, in air

- **Solids.** dG_f(T) per atom from Bartel et al. 2018 (SISSO G^δ(T)) via pymatgen 2026.10.24
  `GibbsComputedStructureEntry` (linear interpolation between its 100 K grid). Formation enthalpy per atom:
  **MP**, MP-2020-corrected, MP structure (primary); **UMA**, MP2020-corrected UMA energy, UMA-relaxed structure
  (secondary); both from WM-0 `data/features/derived_energies.json`. Elements: dG_f = 0.
- **Gases.** pymatgen's NIST-JANAF dG_f(T) table for CO2 and H2O (linear interpolation on its 100 K grid); O2 and
  N2 are elements (dG_f = 0). Chemical potential mu = dG_f(T) + kT ln p. Air: p(O2) = 0.21, p(CO2) = 4×10⁻⁴,
  p(N2) = 0.78 bar (nitrates balance to N2, as in WM-0), **p(H2O) = 0.01 bar** (about 30–40% relative humidity at
  20–25 °C, a typical lab; the furnace air is room air heated). Gas released into air is at these pressures.
  [E] variants: p(H2O) = 0.001 and 0.03 bar.
- **Range.** All 655 dwell temperatures (473–1373 K) lie inside the 300–2000 K range of the descriptor and table.
- **Reaction free energy toward candidate X** (per atom of X), WM-0's balance:
  dG(X, T) = G_f(X) − Σ a_i G_f(P_i) − Σ n_g mu_g. Candidates: WM-0's (lowest MP polymorph per formula in the
  chemical system, MP e_hull ≤ 0.1, a cation present, not a precursor, formable from the precursors).
- **Rules** (per reaction, per source):
  - **dG_cross(T)**: most negative dG over cross candidates (A2).
  - **dG_single(T)**: most negative dG over single candidates of either precursor (decomposition, oxidation,
    reduction, hydration, carbonation in air) (A1).
  - **dE0_cross / dE0_single**: the WM-0 0 K reaction energy, minimized over **the same candidates** (those with a
    defined dG for that source). WM-0's all-candidate 0 K rule (`rule_dE_mp`) is reported beside it.
  - Score = −(energy); higher means more likely to react. Tammann = T / mean precursor melting point (K).
- **Sanity check** (reported, decides nothing): BaCO3 + TiO2 → BaTiO3 + CO2 (WM-0 0 K: uphill) should be downhill
  at furnace temperatures in air. Also CaCO3, BaCO3, SrCO3, Li2CO3 decomposition, Ag2O → Ag, Al(OH)3 → Al2O3,
  Fe3O4 → Fe2O3, and CaTiO3, SrTiO3, LiFeO2 formation, at 300–1500 K in air and at 1 bar.

## Stage 3: tests

- **Folds and uncertainty: WM-0's, unchanged.** 46 precursors permuted with seed 20261209 into 5 groups (checked
  identical to `results/wm0/stage2_scores.json`); a reaction is tested in every fold that holds out one of its
  precursors; rows pooled. AUROC on pooled held-out rows. 95% CIs by bootstrap over the 46 precursors (2,000
  resamples, WM-0 seed 20261209 + 7), rows weighted by the count of their anchor precursor; differences paired.
- **Missing scores** (primary): the training-fold median of that score over the same task's training rows. Rules
  are not otherwise fit; AUROC needs no threshold.

### Predictions (verbatim from the spec)

- **P-W1-1 (finite-T fixes the energy rule on cross-reactions):** on A2, the AUROC of the ΔG_cross(T) rule (MP)
  minus the 0 K rule (MP) has a CI entirely above 0.
- **P-W1-2 (thermodynamics beats temperature on real reactions; the key test):** on A2, the ΔG_cross(T) rule (MP)
  minus Tammann's rule has a CI entirely above 0.
- **P-W1-3 (single-precursor sanity):** on A1, the ΔG_single(T) rule has an AUROC CI entirely above 0.5.

"0 K rule (MP)" in P-W1-1 is dE0_cross over the same cross candidates. Verdicts are decided under the merge rule.

### What the outcomes mean

- **P-W1-2 holds:** equilibrium free energy predicts which pairs react, beyond "is it hot enough". The world model
  can be built on thermodynamic features plus learned corrections.
- **P-W1-2 fails** (and P-W1-3 holds, so the machinery works): equilibrium thermodynamics does not predict which
  pairs react. The missing input is kinetics or pathways. The next data must be temperature-resolved (in situ XRD
  sweeps).
- **P-W1-3 fails:** the free-energy machinery or the A1 labels are wrong. Debug before reading P-W1-2.

### Power (before scoring; `results/wm1/power_mde.json`)

Paired bootstrap SE of an AUROC difference under the WM-0 design, from WM-0 Task A predictions (n = 655, 390
positives), scaled to A2's 128 / 518 by the Hanley–McNeil SE ratio at AUROC 0.70 (×1.38). Smallest difference
detectable with 80% power at two-sided α = 0.05 (2.8 SE):

- **P-W1-2 (an energy rule vs Tammann; weakly correlated scores): about 0.12 AUROC** (CI half-width about 0.09).
- **P-W1-1 (two strongly correlated energy rules): about 0.05 AUROC** (CI half-width about 0.04).
- A single A2 AUROC has a CI half-width of about 0.055, so P-W1-3's analogue on A2 would be well powered.

So a failed P-W1-2 with a point difference below about 0.1 reads as "not shown, effect if any smaller than
~0.12", not as "no effect". These are rough; the actual CIs decide.

### Secondary reports [C] (no predictions)

1. **Label rule (was P-W1-4, demoted).** P-W1-1 to P-W1-3 verdicts under the distinct rule. Because the A2 labels
   are identical under both rules, agreement on P-W1-1/2 is automatic and proves nothing about robustness; only
   P-W1-3 can differ.
2. **Cutoff e_hull ≤ 0.05** (parents and candidates): A2 base rate (it is unchanged, 128 / 646, see Stage 1) and
   the P-W1-2 verdict, which can change through the candidate set.
3. **Defined rows.** P-W1-1 and P-W1-2 on the reactions where dG_cross (MP) is defined (no imputation of the tested
   rule; the WM-0 candidate list implies about 623 of 646), all methods on the same rows. The number of undefined
   reactions and how many are A2-positive are reported.
4. UMA in place of MP for every rule (dG_cross, dE0_cross, dG_single).
5. GBT on [dG_cross (MP), dG_single (MP), T, Tammann ratio] for A2 (WM-0 GBT grid, inner 3-fold group CV,
   AUROC), vs Tammann.
6. Per chemistry: A2 within reactions with a carbonate precursor vs without.
7. WM-0's all-candidate 0 K rule vs Tammann and vs dG_cross on A2.

Anything else is [E].

## Known limits, stated before scoring

- Bartel's descriptor was fit to solids with GGA-era formation enthalpies; MP's corrected energies now mix
  r2SCAN. Its error (~0.06 eV/atom in the paper) is comparable to many reaction energies here.
- Nitrates decompose to NOx in reality; the balance uses N2 (WM-0 convention).
- One temperature per pair: the rule ranks pairs at different temperatures, so T and dG are entangled.
- Candidates are MP phases only; refined products with no MP parent cannot set dG_cross.
- FeC2O4 has no MP structure; reactions needing it have undefined dG.

## Amendments

(none)

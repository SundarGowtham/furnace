# WM-1 results: fixed phase labels, two tasks, finite-temperature free energy

*2026-12-09. Prereg: `docs/WM1_PREREG.md`, commit `919c5d4`, committed before any free energy or score. Spec:
`misc/WM1_PROMPTS.md` with the user's changes of 2026-12-09. Argument node: `X_WM1`. Data: the 655 clean Precursor
Genome reactions of WM-0 (MIRA `results/phase24/transitions.jsonl` @ `ef0fec9`). Held-out precursors, WM-0's 5
precursor-group folds and precursor bootstrap (2,000). AUROC; 95% CIs; differences paired.*

## Headline

- **P-W1-2 fails, and in the wrong direction.** On A2 (does a phase with cations from both precursors form;
  128 / 646 positive), the finite-temperature free-energy rule (MP) scores AUROC **0.604** [0.546, 0.661]. Tammann's
  rule scores **0.699** [0.651, 0.746]. The difference is **−0.095 [−0.170, −0.023]**: Tammann is better, with a
  CI that excludes 0. This is not a power problem (the prereg's detectable difference was about 0.12; the point
  estimate is negative).
- **P-W1-1 fails, also in the wrong direction.** Going from 0 K to the furnace temperature makes the MP rule
  *worse* on the same cross candidates: −0.066 [−0.122, −0.014] (0 K rule 0.670 [0.629, 0.709]).
- **P-W1-3 holds under the merge rule, but flips under the distinct rule.** On A1 (single-precursor change; 296 /
  655), dG_single (MP) scores 0.605 [0.546, 0.658], above 0.5. Under the distinct labels (375 / 655 positive) it
  scores 0.529 [0.472, 0.579]: **fails**. The verdict hangs on the label rule. Also, dG_single is worse than the
  0 K single-precursor rule on A1 (−0.086 [−0.135, −0.046]).
- **Reading, per the prereg.** P-W1-2 fails and P-W1-3 holds (under the deciding merge rule), so: *equilibrium
  thermodynamics, as computed here, does not predict which pairs react beyond Tammann; the missing input is
  kinetics or pathways, and the next data must be temperature-resolved.* Four qualifiers, all below:
  (1) the "machinery works" check is fragile (P-W1-3 flips with the label rule, and finite T hurts on A1 too);
  (2) the result depends on the energy source: with UMA energies, finite T *helps* (+0.040 [+0.002, +0.081]) and
  ties Tammann (+0.015 [−0.051, +0.080]); (3) a GBT combining dG, T and Tammann beats Tammann by +0.074
  [+0.032, +0.112], so the energies carry information that T alone does not; (4) [E] at matched temperature, every
  energy rule beats Tammann (point estimates).

## Stage 0: labels (frozen in the prereg; `results/wm1/stage0_labels.json`)

| rule | A positives / 655 | A1 positives / 655 | A2 positives / 646 |
|---|---|---|---|
| merge (primary) | 385 | 296 (45.2%) | 128 (19.8%) |
| distinct | 449 | 375 (57.3%) | 128 (19.8%) |
| merge, e_hull ≤ 0.05 | 381 | 292 (44.6%) | 128 (19.8%) |

- The merge rule changes 5 / 655 WM-0 Task A labels (WM-0 positive → negative); 52 refined formulas map.
- 9 reactions have precursors sharing a cation and are excluded from A2. 41 reactions are positive on A1 and A2.
- The A2 labels are identical under all three rules. The spec's examples of refinement detail (Ni15O16, Co11O16,
  Sn1.808O4) do not merge under the frozen L1 ≤ 0.02 rule (one is itself an MP phase; two sit at L1 0.022 and
  0.044); 21 refined formulas lie in 0.02 < L1 ≤ 0.05. They move A1 only.

## Stage 2: free energies (`results/wm1/stage2_free_energy.json`)

- pymatgen 2026.10.24, `GibbsComputedStructureEntry` (Bartel et al. 2018 SISSO), NIST-JANAF gas table; air
  p(O2) 0.21, p(CO2) 4×10⁻⁴, p(N2) 0.78, p(H2O) 0.01 bar. All 655 reactions in air, 473–1373 K; none outside
  the 300–2000 K range.
- Coverage: 20,811 / 21,403 candidate rows have a dG for each source; the 592 without one belong to the 16
  reactions with FeC2O4, which has no MP structure. dG_cross is defined for 623 / 646 A2 reactions; dG_single for all 646.
- **Sanity (MP, eV/atom of product, air):**

| reaction | 0 K | 500 K | 900 K | 1100 K | 1300 K | note |
|---|---|---|---|---|---|---|
| BaCO3 + TiO2 → BaTiO3 + CO2 | +0.400 | +0.125 | −0.040 | −0.120 | −0.201 | downhill above ~800 K in air, as required |
| CaCO3 → CaO + CO2 | +0.868 | +0.177 | −0.238 | −0.439 | −0.642 | 1 bar crossover ~1000 K (experiment ~1170 K) |
| CaCO3 + TiO2 → CaTiO3 + CO2 | +0.180 | −0.097 | −0.262 | −0.343 | −0.424 | |
| SrCO3 + TiO2 → SrTiO3 + CO2 | +0.202 | −0.081 | −0.251 | −0.334 | −0.418 | |
| Li2CO3 + Fe2O3 → LiFeO2 + CO2 | +0.321 | +0.151 | +0.050 | +0.000 | −0.049 | |
| Al(OH)3 → Al2O3 + H2O | +0.052 | −0.292 | −0.781 | −1.013 | −1.244 | |
| Fe3O4 → Fe2O3 (+O2) | −0.186 | −0.152 | −0.127 | −0.115 | −0.103 | hematite stable in air, as known |
| Ag2O → Ag + O2 | +0.473 | +0.175 | −0.035 | −0.143 | −0.263 | air crossover ~830 K; experiment ~420 K: MP over-binds Ag2O |

- **UMA does not survive the move to experimental gas energies for carbonates.** UMA over-binds carbonates
  (CaCO3 E_f −2.690 vs MP −2.416 eV/atom) and CO2 (−1.772 vs MP −1.299; table −1.363 at 300 K). At 0 K the two
  errors cancel; with tabulated CO2 they do not: UMA puts CaCO3 → CaO in air at +0.272 eV/atom at 1000 K (MP
  −0.338). UMA results below are secondary and carry this bias.

## Stage 3: predictions [C] (`results/wm1/stage3_scores.json`)

| prediction | comparison | n | difference [95% CI] | verdict |
|---|---|---|---|---|
| P-W1-1 | A2: dG_cross(T) MP − dE0_cross MP | 646 (128 pos) | −0.066 [−0.122, −0.014] | **fails** |
| P-W1-2 | A2: dG_cross(T) MP − Tammann | 646 (128 pos) | −0.095 [−0.170, −0.023] | **fails** |
| P-W1-3 | A1: dG_single(T) MP vs 0.5 | 655 (296 pos) | AUROC 0.605 [0.546, 0.658] | **holds** |

### A2 scores (646 reactions, 1,162 pooled held-out rows; missing scores take the training-fold median)

| method | AUROC [95% CI] |
|---|---|
| Tammann | 0.699 [0.651, 0.746] |
| dG_cross(T), MP | 0.604 [0.546, 0.661] |
| dE0_cross (0 K, same candidates), MP | 0.670 [0.629, 0.709] |
| WM-0 all-candidate 0 K rule, MP | 0.572 [0.530, 0.611] |
| dG_cross(T), UMA | 0.714 [0.664, 0.760] |
| dE0_cross, UMA | 0.674 [0.630, 0.715] |
| GBT [dG_cross, dG_single, T, Tammann], MP | 0.773 [0.729, 0.814] |

Other A2 differences: dE0_cross MP − Tammann −0.029 [−0.088, +0.030]; WM-0 all-candidate rule − Tammann −0.127
[−0.191, −0.067]; dG_cross MP − WM-0 all-candidate rule +0.032 [−0.031, +0.093] (restricting to cross candidates
helps the 0 K rule, from 0.572 to 0.670). UMA: dG − dE0 +0.040 [+0.002, +0.081]; dG − Tammann +0.015
[−0.051, +0.080]. GBT − Tammann +0.074 [+0.032, +0.112] (GBT grid picks: depth 2 in 4 of 5 folds).

### A1 scores (655 reactions, 1,177 rows)

| method | AUROC [95% CI] |
|---|---|
| dG_single(T), MP | 0.605 [0.546, 0.658] |
| dE0_single, MP | 0.691 [0.650, 0.731] |
| dG_single(T), UMA | 0.655 [0.608, 0.700] |
| dE0_single, UMA | 0.676 [0.628, 0.719] |
| Tammann | 0.505 [0.461, 0.549] |

dG_single MP − dE0_single MP −0.086 [−0.135, −0.046]; dG_single MP − Tammann +0.100 [+0.022, +0.177].

## Secondary reports [C]

1. **Label rule (was P-W1-4).** Distinct rule: P-W1-1 fails, P-W1-2 fails (A2 labels identical to merge, so this
   agreement is automatic), **P-W1-3 fails** (0.529 [0.472, 0.579], 375 / 655 positive). The one verdict that could
   flip, flipped.
2. **Cutoff e_hull ≤ 0.05 (parents and candidates).** A2 base rate unchanged (128 / 646 = 19.8%); dG_cross defined
   for 616 (30 undefined). dG_cross MP 0.610 [0.553, 0.666]; − Tammann −0.089 [−0.165, −0.021]: **P-W1-2 fails**
   (same verdict); − dE0 −0.061 [−0.114, −0.014].
3. **Defined rows.** dG_cross (MP) is undefined for 23 / 646 A2 reactions; **1 of the 23 is A2-positive**. On the
   623 defined reactions (127 positive), same rows, no imputation: dG_cross 0.602 [0.541, 0.661], dE0_cross 0.668
   [0.626, 0.708], Tammann 0.700 [0.650, 0.747]; P-W1-1 −0.066 [−0.124, −0.015] fails, P-W1-2 −0.098
   [−0.174, −0.026] fails. Imputation does not drive either verdict.
4. **UMA** (above): finite T helps UMA's rule on A2 and A1 is closer to 0 K; UMA dG_cross ties Tammann.
5. **GBT** (above): beats Tammann by +0.074 [+0.032, +0.112].
6. **By chemistry (A2, MP).**

| subset | n (pos) | Tammann | dG_cross | dE0_cross | dG − dE0 | dG − Tammann |
|---|---|---|---|---|---|---|
| a carbonate precursor | 153 (25) | 0.667 | 0.740 | 0.668 | +0.073 [−0.056, +0.227] | +0.074 [−0.048, +0.196] |
| no carbonate | 493 (103) | 0.709 | 0.568 | 0.674 | −0.107 [−0.164, −0.064] | −0.142 [−0.231, −0.054] |

   Finite T points the right way where gas release drives the reaction (carbonates; wide CIs, 25 positives) and
   hurts on oxide-only pairs, which are most of A2.

## Follow-ups [E] (post hoc; `results/wm1/stage3_explore_E.json`, `stage3_scores.json` E block)

1. **p(H2O).** At 0.001 and 0.03 bar, P-W1-1 and P-W1-2 differences stay negative with CIs below 0 (−0.077 /
   −0.105 and −0.061 / −0.089). The choice of 0.01 bar does not drive the verdicts.
2. **Temperature-matched AUROC** (within each of the 9 dwell temperatures with both classes, averaged by n; point
   estimates, no CIs): Tammann 0.617, dG_cross MP 0.647, dE0_cross MP 0.688, dG_cross UMA 0.744, dE0_cross UMA
   0.709 (energy rules on 623 reactions, Tammann on 646). Tammann's pooled lead comes from ranking across
   temperatures. 262 of 646 A2 reactions sit at 473 K.
3. **Spearman with T** (A2): Tammann +0.389, dG_cross MP +0.188, dE0_cross MP +0.045, dG_cross UMA +0.026, dE0_cross
   UMA +0.164. dG_cross (MP) does not become more negative with T across reactions; chemistry differs between
   temperatures.
4. **Gas exchange of the most-negative cross candidate (MP).** At T: no gas 144, releases H2O 113, releases O2 112,
   releases CO2 96, consumes O2 72 (others smaller). At 0 K: no gas 126, consumes O2 113, releases H2O 113, releases
   O2 90, releases CO2 85. Finite T moves the pick toward gas-releasing products. dG_cross over gas-releasing
   candidates only: 0.466 [0.403, 0.531] (584 defined); over non-releasing only: 0.587 [0.530, 0.638] (289 defined).
   Neither alone beats Tammann.
5. Cause of the MP/UMA difference: untested. Candidates: MP's corrected oxide energies (Ag2O above is ~400 K off in air)
   vs UMA's carbonate and CO2 over-binding; and Bartel's descriptor error (~0.06 eV/atom), which is the size of
   many reaction free energies here.

## What this means for the world model

- A single equilibrium number, even computed at the furnace temperature with gas entropy in air, does not beat
  "is it hot enough relative to the melting points" at predicting cross-reactions. The deciding (MP) version is
  worse than both Tammann and the 0 K energy. Per the prereg, the missing input is kinetics or pathways, and the
  next data should be temperature-resolved (in situ XRD sweeps).
- The energies are not empty: within a temperature they rank better than Tammann [E], and a small GBT that sees
  both energy and temperature beats Tammann [C]. A world model should take thermodynamic features and temperature
  together rather than one rule.
- The energy source matters as much as the method (MP vs UMA flip the sign of P-W1-1's difference). Any next
  thermodynamic feature should carry both sources, or a corrected one.
- The A1 sanity check rests on the label rule. Phase identity for single-cation oxides (Ni15O16, Co11O16,
  Sn1.808O4) still needs a decision before A1 numbers are quoted.

## Limits

- One run and one temperature per pair; 46 precursors; 128 A2 positives. The prereg's MDE for a rule vs Tammann was
  about 0.12; the observed effects are negative, so power does not explain the failure.
- Bartel's G^δ was fit to GGA-era enthalpies; MP's now mix r2SCAN. Nitrates balance to N2, not NOx.
- Candidates are MP phases only; 23 A2 reactions have no cross candidate with a free energy (all involve FeC2O4 or
  have no formable MP cross phase).

## Files

`research/wm1/{common1,stage0_labels,power,stage2_free_energy,stage3_tests,stage3_explore}.py`;
`results/wm1/{stage0_labels.json,labels.jsonl,power_mde.json,stage2_free_energy.json,stage3_scores.json,
stage3_predictions.jsonl,stage3_explore_E.json}`; `data/features/wm1/free_energies.json` (gitignored).

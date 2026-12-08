# WM-0 results: MLIP energies and embeddings on the Precursor Genome, and the baselines to beat

*2026-12-08 (overnight run). Prereg: `docs/WM0_PREREG.md`, commit `26ce4ca`, committed before any
held-out scoring. Spec: `misc/WM0_PROMPTS.md`. Argument node: `X_WM0`. Data: MIRA
`results/phase24/transitions.jsonl` @ `ef0fec9` (Walters et al. 2026, CC BY 4.0).*

## Headline

- **P-W0-1 holds for both potentials.** Task A asks whether any new phase forms. On held-out
  precursors, the MLIP reaction-energy rule scores AUROC 0.687 (UMA) and 0.706 (MACE), against
  majority's 0.5. MP's DFT energies score 0.673 the same way.
- **P-W0-2 fails for both potentials.** Adding UMA or MACE embeddings does not beat the best rule
  on Task A: +0.010 [−0.045, +0.067] (UMA) and −0.006 [−0.069, +0.062] (MACE). Per the prereg:
  *structure-level features alone don't carry it; the world model needs kinetics or pathway data.*
- **P-W0-3 holds for both potentials, but against a weak bar.** Task B asks which new phase is
  most abundant. The embedding LR beats the best most-negative-product rule by +0.047 (UMA) and
  +0.063 (MACE), with CIs above 0. But that rule (0.110) is below majority (0.126). [E] Gradient
  boosting on MP energies and T alone, with no embeddings, does as well (0.180).
- **P-W0-4 holds.** UMA and MACE embedding models do not differ on Task A: +0.016 [−0.037, +0.068].
- **Gate W0 failed on structure coverage:** 59% of clean-record phases have an exact MP match;
  the bar was 90%. Stage 2 ran anyway, on the user's instruction (see the prereg).

## Gate W0 (Stage 0 and Stage 1)

| item | value | source |
|---|---|---|
| phases (reduced formulas) | 435 (46 precursors, 389 product-only); 158 are refined non-integer compositions | `results/wm0/stage0_inventory.json` |
| **structure coverage, phases in clean records** | **163/276 = 59.1% (bar 90%: FAIL)** | same |
| coverage of clean product *occurrences* | 1,322/1,632 = 81.0% | same |
| [E] coverage with near-stoichiometric parents (L1 ≤ 0.02) | 210/276 = 76.1% | same |
| precursors with a structure | 45/46 (FeC2O4 is not in MP) | same |
| structures relaxed (inventory + candidates + elemental and gas refs) | 7,521: 7,406 from MIRA's cache, 115 from the MP API | same |
| relaxations OK / converged | UMA 7,521 / 7,488; MACE 7,521 / 7,498 | `results/wm0/stage1_manifest_{uma,mace}.json` |
| embedding dimension | 128 (both) | same |
| GPU time | UMA 4.1 h, MACE 3.4 h (run concurrently on one RTX 5090) | same |
| **clean records with full features from both potentials** | **379/655** (every precursor and every new observed product has MP, UMA and MACE energies) | `results/wm0/stage1_summary.json` |
| clean records whose precursors all have features | 639/655 (FeC2O4's 16 reactions do not) | same |

**Reuse of MIRA's cache.** `data/cache/pd_shards/*.pkl` (19,861 chemical systems) are pymatgen
`PhaseDiagram`s of `ComputedStructureEntry`s: they hold both energies (MP-corrected, GGA/GGA+U/r2SCAN
mixing) and structures. `mp_formula_set.pkl` holds formula strings only, 50,798 of them. The spec
said 40,724 (MIRA's `D_MP` node); the file on disk at `ef0fec9` has 50,798. `data/raw/summary.json` (from
`data_curation/data_pull_3.py`) has 2,529 summary docs with structures for MIRA's synthesis targets;
128 inventory phases appear there, but it was not needed. Phase 24 computed no MP reaction energies
of its own: `transitions.jsonl` carries the paper's per-pair value.

### Formation energy vs Materials Project (MP2020 corrections applied to MLIP energies)

| | n | MAE (eV/atom) | median abs | mean signed | n off by > 0.2 |
|---|---|---|---|---|---|
| UMA, inventory phases | 265 | 0.051 | 0.013 | −0.044 | 23 |
| MACE, inventory phases | 265 | 0.067 | 0.034 | −0.061 | 30 |
| UMA, all 7,521 | 7,521 | 0.033 | 0.013 | −0.021 | 258 |
| MACE, all 7,521 | 7,521 | 0.054 | 0.036 | −0.044 | 366 |
| UMA raw (no MP2020 correction), inventory | 265 | 0.624 | | +0.623 | 233 |

Inventory outliers (> 0.2 eV/atom), UMA: N2O5 −0.56, NaCO3, Bi2O3, Ti(Bi3O5)4, GeBi2O5, SbP2O7,
SbPO4, CaCO3, P3Pb5O13, SrCO3, SiBi2O5, P2Pb3O8, Y3NbO7, Si(PbO2)2, GeO2, SnO2, Zn2P2O7, SiPbO3, SiO2,
Zn3(PO4)2, Zn2GeO4, Na2H2CO4, Na2CO3. MACE has the same list plus TiO2, Ti3O5, Ti9O17, TiPbO3,
La(OH)3, Al(OH)3, Sr(GaO2)2 and K3Ge7HO20. The full lists are in `stage1_summary.json`.

[E] **The outliers are systematic, not random.** Every inventory outlier is *more* negative than
MP, and they cluster in post-transition-metal and p-block oxides (Bi, Sb, Pb, Sn, Ge, Si),
carbonates and nitrates. The likely cause: MP's cached energies for these use the r2SCAN mixing
scheme, while both MLIPs learned GGA-level energies. CO2 itself is off by −0.47 for both. This is
a hypothesis, not tested here.

### UMA vs MACE ([E], descriptive; energies only)

| | n | MAE | n disagree > 0.1 |
|---|---|---|---|
| inventory phases | 265 | 0.027 | 4: K3Ge7HO20 +0.36, Y3NbO7 −0.15, Co3O4 −0.13, CoO −0.13 |
| all structures | 7,521 | 0.032 | 167 (mostly W, Mo, Cr, Ti intermetallics, carbides, nitrides) |

The two potentials agree with each other about twice as closely as either agrees with MP.

### Reaction energies (per atom of product; O2, CO2, H2O and N2 balance O, C, H and N)

| | all records | clean records |
|---|---|---|
| (reaction, new observed product) pairs with MP, UMA and MACE energies | 681 (441 reactions) | 372 (252) |
| all three agree on the sign | 645 (94.7%) | 355 (95.4%) |
| MP–UMA / MP–MACE / UMA–MACE sign agreement | 650 / 651 / 670 | 358 / 357 / 367 |
| share negative, MP / UMA / MACE | 0.724 / 0.731 / 0.739 | 0.753 / 0.747 / 0.761 |
| reactions with candidates | 1,035 (median 26 common candidates) | 655 |
| all three pick the same most-negative product | 520 (50.2%) | 334 (51.0%) |
| MP–UMA / MP–MACE / UMA–MACE same most-negative product | 576 / 553 / 834 | 377 / 350 / 525 |

Of 1,204 (reaction, new observed product) pairs, 1,187 can be balanced from the reaction's own
precursors. Only 614 are in the candidate set (MP e_hull ≤ 0.1 eV/atom).
- **0 K energies.** Gas entropy is absent, so reactions that release gas read as uphill. For example, BaCO3 + TiO2 → BaTiO3 + CO2 comes out at +0.40 eV/atom with MP energies.
- **Sign vs ranking.** The three sources agree on sign 95% of the time, but on the *most negative product* only half the time. Choosing among candidates is far more sensitive to the energy source than the sign is.
- **Bookkeeping.** In `stage1_summary.json` the pairwise sign counts are stored as strings ("650"), a serialization slip; the numbers are right.

## Stage 2: held-out precursors (prereg design; 655 clean reactions, 5 precursor-group folds)

Pooled over test rows: a reaction whose two precursors fall in different held-out groups is
scored twice, giving 1,177 Task A rows. CIs are 95%, from 2,000 bootstrap resamples of the 46
precursors. Fold sizes (test/train): 235/420, 241/414, 250/405, 205/450, 246/409.
Source: `results/wm0/stage2_scores.json`, `stage2_predictions.jsonl`.

### Task A: does any new phase form? (n = 655; 390 yes = 59.5%)

| method | AUROC [95% CI] |
|---|---|
| majority | 0.500 |
| Tammann ratio | 0.603 [0.562, 0.642] |
| rule dE, MP | 0.673 [0.630, 0.711] |
| rule dE, UMA | 0.687 [0.638, 0.732] |
| **rule dE, MACE (best rule)** | **0.706 [0.656, 0.748]** |
| LR E+T, MP / UMA / MACE | 0.680 / 0.693 / 0.698 |
| **LR E+T+emb, UMA** (primary) | **0.715 [0.665, 0.765]** |
| **LR E+T+emb, MACE** (primary) | **0.699 [0.645, 0.749]** |
| GBT E+T, MP / UMA / MACE | 0.724 / 0.695 / 0.740 [0.697, 0.783] |
| GBT E+T+emb, UMA / MACE | 0.675 / 0.706 |

### Task B: which new phase is most abundant? (n = 390 reactions, 700 rows; target in candidate set for 202 = 51.8%, the ceiling)

| method | top-1 [95% CI] |
|---|---|
| majority (most frequent top in training) | 0.126 [0.094, 0.162] |
| most negative, MP | 0.094 [0.065, 0.129] |
| most negative, MACE | 0.100 [0.065, 0.140] |
| **most negative, UMA (best rule)** | **0.110 [0.074, 0.151]** |
| LR E+T, MP / UMA / MACE | 0.079 / 0.069 / 0.069 |
| **LR E+T+emb, UMA** (primary) | **0.157 [0.121, 0.202]** |
| **LR E+T+emb, MACE** (primary) | **0.173 [0.140, 0.214]** |
| GBT E+T, MP / UMA / MACE | 0.180 [0.146, 0.221] / 0.159 / 0.166 |
| GBT E+T+emb, UMA / MACE | 0.177 / 0.171 |

### Verdicts [C]

| prediction | verdict | paired difference [95% CI] |
|---|---|---|
| **P-W0-1** rule dE beats majority (Task A) | **HOLDS, both** | UMA +0.187 [+0.139, +0.232]; MACE +0.205 [+0.156, +0.248] |
| **P-W0-2** LR E+T+emb beats best rule (Task A) | **FAILS, both** | UMA +0.010 [−0.045, +0.067]; MACE −0.006 [−0.069, +0.062] |
| **P-W0-3** LR E+T+emb beats best rule (Task B) | **HOLDS, both** | UMA +0.047 [+0.009, +0.090]; MACE +0.063 [+0.024, +0.102] |
| **P-W0-4** UMA and MACE embedding models do not differ (Task A) | **HOLDS** | +0.016 [−0.037, +0.068] |

Secondary [C] (no prediction attached). What embeddings add over energies + T, same model:
- **Task A:** LR UMA +0.022 [−0.035, +0.081]; LR MACE +0.002 [−0.039, +0.044]; GBT UMA −0.020
  [−0.066, +0.027]; GBT MACE **−0.034 [−0.064, −0.004]** (embeddings *hurt* GBT).
- **Task B:** LR UMA **+0.089 [+0.052, +0.128]**; LR MACE **+0.104 [+0.066, +0.143]**; GBT UMA
  +0.019 [−0.007, +0.046]; GBT MACE +0.006 [−0.017, +0.028].
- **GBT, UMA vs MACE embeddings (Task A):** −0.031 [−0.063, +0.004].

**What the prereg says these mean.** P-W0-2 failed for both potentials: on Task A,
structure-level features add nothing a single reaction energy doesn't already give, and the world
model needs kinetics or pathway data. P-W0-1 holding is the first time an energy rule beats
chance on this dataset. MIRA's P-24-2 (DFT reaction energy at chance) asked a different
question: which of two recipes gives more of a product at matched T. The two results do not
contradict each other.

## Follow-ups [E] (post hoc; `results/wm0/stage2_explore_E.json`, `research/wm0/stage2_explore.py`)

1. **The energy rule is not a temperature proxy.**
   - T alone scores AUROC 0.574 [0.498, 0.647] on Task A.
   - rule dE minus T alone: MACE +0.131 [+0.037, +0.228], UMA +0.113 [+0.017, +0.212], MP +0.099 [+0.010, +0.192].
   - Spearman(T, min dE MACE) = 0.13.
2. **Most "new phases" come from one precursor changing on its own.**
   - Of 390 positives, 257 (66%) are "single": every new phase's cations come from one precursor (decomposition, oxidation, hydration, or a refined non-stoichiometric version of a precursor, e.g. Ge5O11 from GeO2). Only 133 are cross-reactions.
   - Positives vs all negatives, AUROC:

     | positives | rule dE MACE | Tammann | LR+emb UMA |
     |---|---|---|---|
     | single only | 0.700 | 0.540 | 0.699 |
     | cross only | 0.717 | **0.726** | 0.748 |

   - On genuine cross-reactions, Tammann's rule is as good as any energy rule. The energy rules earn their edge on single-precursor changes.
3. **Task B is mostly a ceiling problem.**
   - The top phase is reachable in only 202/390 reactions.
   - On that reachable subset, majority scores 0.246 and the most-negative rules 0.184–0.215. Every rule is below majority.
   - The models reach 0.31–0.35 there (LR+emb MACE 0.338, GBT E+T MP 0.352).
   - Against majority on all rows: LR+emb UMA +0.031 [−0.013, +0.083] (CI includes 0); LR+emb MACE +0.047 [+0.009, +0.092]; GBT E+T MP, with no embeddings, +0.054 [+0.015, +0.097].
   - So the Task B gain over majority does not need embeddings when the model is nonlinear. The LR E+T models (0.07–0.08) are *below* the rules even though they see the same dE. The linear fit learns the wrong sign for picking among candidates.
4. **What the "top" phases are.** The most common are BaCO3 (27), Li2CO3 (20), Ge5O11 (19), Sn1.808O4 (17), Pb3O4 (14), Ni15O16 (13), Co11O16 (11) and FeH4(CO3)2 (11). Several are carbonates formed with air CO2, or refined off-stoichiometric versions of a precursor.
5. **Phase identity is now the main source of label noise.** Any change to the near-stoichiometric-parent rule, the definition of "new", or the e_hull cutoff for candidates would move Task A's base rate and Task B's ceiling more than any model difference measured here.

## What this means for the world model

- One reaction-energy number, from MP or either MLIP, predicts *whether something happens* well
  above chance. That is the first positive physics signal on the Precursor Genome. But most of it
  comes from single-precursor chemistry (decomposition and oxidation in air). On genuine
  two-precursor reactions it is no better than Tammann's rule.
- Frozen MLIP embeddings add nothing on Task A for either potential. On Task B they help a linear
  model, but a small nonlinear model on energies alone does as well. The headline claim
  (`C_learned`) is not supported for Task A and only weakly supported for Task B.
- The two potentials are interchangeable at this resolution: their energies differ by 0.027
  eV/atom MAE, and their embedding models do not differ.
- The next model needs inputs the static structures lack: the atmosphere (CO2 and H2O uptake),
  kinetics or onset temperatures, and pathway intermediates. It also needs a phase-identity rule
  fixed before any modeling. Refined non-stoichiometric phases are 36% of product formulas.

## Limits

- Gate W0 failed (59% coverage). Task B's ceiling is 52%.
- 46 precursors and 5 folds: each fold rests on 9–10 held-out precursors.
- One run per pair, one temperature per pair, no stated phase-fraction noise.
- 0 K energies with no gas entropy. MP2020 corrections are applied to the MLIP energies, so
  "MLIP formation energy" here means corrected MLIP energy. Raw MLIP formation energies are
  0.6 eV/atom off MP on oxides.
- Candidate sets come from MP's hull (e_hull ≤ 0.1 eV/atom, MP energies) for every energy source.
- 33 of 7,521 UMA relaxations and 23 of 7,521 MACE relaxations hit the 500-step cap. Most were
  within 2× fmax; the worst were B4Pb6O13 at 1.15 eV/Å (MACE) and Sb3PO7 at 0.62 (UMA). They
  are kept as is.

## Files

`research/wm0/{common,stage0_inventory,stage1_mlip,stage1_analysis,stage2_baselines,stage2_explore}.py`,
`configs/wm0_relax.json`, `scripts/wm0_stage1.sh`; results in `results/wm0/`; large outputs
(structures, relaxed structures, embeddings, reaction energies) in gitignored `data/`.

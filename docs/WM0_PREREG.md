# WM-0 pre-registration: baselines on held-out precursors

*Written 2026-12-08, before any Stage 2 model or rule has been scored on a held-out precursor.
Committed before `research/wm0/stage2_baselines.py` is run. Spec: `misc/WM0_PROMPTS.md` (Stage 2).
Argument node: `X_WM0`. Script: `research/wm0/stage2_baselines.py` (committed with this file;
any change after this commit is listed under Amendments with its time and reason).*

## Status going in

- **Gate W0 fails on structure coverage.** Strict formula match covers 163/276 (59%) of the phases
  in clean records (bar 90%); 1,322/1,632 (81%) of clean product occurrences. Cause: 158 product
  phases are refined non-integer compositions (e.g. `Fe11.1O18`) with no MP entry, plus 12 integer
  formulas MP lacks (one is the precursor FeC2O4). Source: `results/wm0/stage0_inventory.json`.
- Stage 2 runs anyway, on the user's instruction of 2026-12-08 ("chain everything ... don't wait for
  me"). The coverage failure mostly affects Task B (targets without a structure cannot be predicted
  and count as misses for every method); Task A needs only the 46 precursors (45 have structures).
- The Stage 1 numbers (MLIP vs MP MAE, UMA vs MACE) are not yet known at the time of writing.

## Data

- Unit: a **clean** Precursor Genome reaction (expert quality 1, temperature and refined phases
  present, no physical failure): 655 of 1,035 records in `../MIRA/results/phase24/transitions.jsonl`
  @ `ef0fec9`. Every reaction has exactly two precursors and one dwell temperature.
- **Phase identity.** Reduced formula (pymatgen) after stripping ICSD tags (`WO3(32001)` -> `WO3`).
  A non-integer refined composition maps to its **near-stoichiometric parent** when an MP formula
  with the same element set lies within L1 <= 0.02 in atomic fractions (Stage 0, [E] mapping fixed
  before any scoring); otherwise it keeps its own identity (and has no structure).
- **New phase:** an identity among the refined phases with weight fraction > 0 that is not one of
  the reaction's two precursor formulas. Polymorph changes of a precursor are not new phases.

## Tasks

- **Task A.** Does any new phase form? y = 1 if at least one new phase. All 655 clean reactions.
- **Task B.** Among clean reactions with y = 1: which new phase has the largest summed weight
  fraction ("top")? Each method picks one phase from the reaction's **candidate set**: the
  lowest-energy MP polymorph of every formula in the reaction's chemical system with MP
  e_hull <= 0.1 eV/atom, at least one element outside {O, C, H, N}, not a precursor, formable from
  the reaction's precursors (definition below), and with an MP, UMA and MACE energy. A top phase
  outside the candidate set is a miss for every method; the share of targets inside the candidate
  set (the ceiling) is reported.

## Energies (from Stage 1, fixed before this prereg)

- Formation energy E_f per atom: MP (MIRA cache shards / MP API, MP-corrected); UMA and MACE
  relaxed with the same settings (`configs/wm0_relax.json`), against elemental references relaxed
  with the same potential, MP2020 compatibility corrections applied to the MLIP energies.
- **Reaction energy toward product X** (per atom of X): X's non-{O,C,H,N} elements are supplied
  exactly by a nonnegative combination of the reaction's precursors whose non-open elements are a
  subset of X's (else X is not formable and has no reaction energy); O, C, H, N are balanced with
  O2, CO2, H2O and N2 (consumed or released). dE = E_f(X) - sum a_i E_f(P_i) - sum n_g E_f(g).
- **min dE** (per reaction, per source): the most negative dE over the candidate set.

## Splits

Group 5-fold by precursor. The 46 precursors are permuted with seed 20261209 and dealt into 5
groups. Fold k's test set is every clean reaction containing a precursor from group k; its training
set is every clean reaction containing neither precursor from group k. A reaction whose precursors
fall in two groups is tested twice (once per fold, by different models); all rows are pooled. The
same folds serve every method, task and potential.

## Methods

Task A (score = probability or rule score; AUROC is threshold-free):
- `majority`: the training majority class (constant; AUROC 0.5 by construction).
- `tammann`: T / mean precursor melting point (K; melting points from the PG ledger, paper Table 1).
- `rule_dE_<src>` for src in {mp, uma, mace}: score = -min dE. Missing -> training-fold median.
- `<lr|gbt>_E+T_<src>`: features [T, min dE, mean/min/max precursor E_f] for that source.
- `<lr|gbt>_E+T+emb_<pot>` for pot in {uma, mace}: the above plus the precursor embeddings as
  [mean of the two, |difference|] (2 x 128).

Task B (each picks one candidate):
- `majority`: the candidate most often the top phase in the training fold (ties: alphabetical).
- `rule_most_negative_<src>`: the candidate with the most negative dE for that source.
- `<lr|gbt>_E+T_<src>`: per-candidate rows [T, dE, E_f(candidate), dE - min dE]; binary target
  "is the top phase"; the highest-scoring candidate is picked.
- `<lr|gbt>_E+T+emb_<pot>`: plus the candidate's embedding and the mean precursor embedding.
- Tammann's ratio is reaction-level and does not rank candidates; it is not a Task B baseline.

Models: logistic regression (median imputation with missing indicators, standardized, class-balanced)
with C in {0.01, 0.1, 1}; sklearn `HistGradientBoostingClassifier` (learning rate 0.05,
class-balanced) with max_depth in {2, 3} x max_iter in {100, 300}. The grid point is chosen inside
each training fold by 3-fold inner group CV over the training precursors (AUROC for A, top-1 for B).
Nothing else is tuned. **LR is the primary model; GBT is secondary** (reported, decides nothing).

## Metrics and uncertainty

AUROC (Task A), top-1 accuracy (Task B), pooled over held-out rows. 95% CIs by bootstrap over
held-out precursors (2,000 resamples of the 46, seed 20261216): each row is weighted by the count
of its anchor precursor (its held-out precursor; alphabetically first if both are held out).
Differences between methods are paired (same resamples).

**Best rule** = the rule with the highest pooled point estimate: for A among {tammann, rule_dE_mp,
rule_dE_uma, rule_dE_mace}; for B among the three most-negative rules. Choosing it after scoring
favors the rule, so it is conservative for P-W0-2 and P-W0-3.

## Predictions

- **P-W0-1.** For each potential p in {UMA, MACE}: AUROC(rule_dE_p) - AUROC(majority) has a CI
  entirely above 0. Holds or fails per potential.
- **P-W0-2.** For each p: AUROC(lr_E+T+emb_p) - AUROC(best rule) has a CI entirely above 0.
- **P-W0-3.** For each p: top-1(lr_E+T+emb_p) - top-1(best Task B rule) has a CI entirely above 0.
- **P-W0-4.** AUROC(lr_E+T+emb_uma) - AUROC(lr_E+T+emb_mace) has a CI that includes 0.

**What the outcomes mean.**
- P-W0-2 holds for both potentials: learned physics features carry what one energy number misses,
  and the result does not hang on one model.
- Holds for one potential only: name it; the result is fragile.
- Fails for both: structure-level features of the precursors and products do not carry it; the
  world model needs kinetics or pathway data.
- P-W0-1 failing would extend MIRA's P-24-2 (DFT reaction energy at chance) to MLIP energies and
  to a different question (does anything form, rather than which recipe is better).
- The E+T vs E+T+emb differences are reported [C] but carry no prediction; anything else is [E].

## Known limits, stated before scoring

- 46 precursors and 5 folds: each test fold rests on 9-10 held-out precursors; CIs will be wide.
- One run per pair, one temperature per pair, no stated phase-fraction noise.
- FeC2O4 has no structure: its reactions get imputed precursor features.
- Task B's ceiling is set by the candidate set; refined non-stoichiometric products without a
  parent are unreachable by construction.

## Amendments

(none)

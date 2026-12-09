# WM-1: fixed phase labels, two tasks, and finite-temperature free energy

*Written 2026-12-08. Repo: furnace. Builds on WM-0 (`docs/WM0_RESULTS.md`, findings 1–3). Mostly CPU; no new data. Part 1 is the message to Claude Code. Part 2 is the spec.*

**The question:** WM-0 found that a 0 K reaction energy predicts "does anything form", but mostly through single-precursor changes in air. On real two-precursor reactions it ties Tammann's rule (0.717 vs 0.726). Does *proper* equilibrium thermodynamics (free energy at the furnace temperature, with gas entropy and the air atmosphere) beat Tammann on real cross-reactions?
- **If yes:** physics carries the signal, and the earlier energy was just computed wrong for a hot furnace.
- **If no:** equilibrium thermodynamics doesn't predict which pairs react, and kinetics is the missing input. That is a clean, quotable negative result, and it sets what data the world model needs.

---

## Part 1: message to Claude Code

> WM-1 is next. Read `docs/WM0_RESULTS.md` (especially follow-ups 2, 3 and 5, and the limits) and this spec. Register the argument nodes first, then write and commit `docs/WM1_PREREG.md` **before** computing any WM-1 score. Stage 0 (the label rule) is frozen in the prereg; no label may change after a score is seen. CPU is enough. Stop and report if a spec item doesn't fit the data.

---

## Part 2: spec

### Stage 0: freeze the phase-identity rule (in the prereg)

**Primary rule: merge near-stoichiometric phases into their parent.** A refined composition maps to the nearest MP phase on the hull (e_hull ≤ 0.1 eV/atom, MP energies) when the L1 distance between fractional compositions is ≤ 0.02. This is the WM-0 follow-up rule; keep it unchanged. It applies to products *and* precursors. Consequences:
- a product that maps to one of the reaction's own precursors is **not new**;
- a product that maps to a different MP phase takes that phase's identity and structure;
- a product with no MP phase within 0.02 keeps its own formula, has no structure, and counts as new.

Why merge: refined off-stoichiometry (Ni15O16, Co11O16, Sn1.808O4) is at the level of XRD-refinement detail, not a reaction. A world model's state also needs a finite vocabulary of phases with structures.

**Sensitivity rule ("distinct"):** keep every refined formula as its own phase (the WM-0 labeling). Every verdict is reported under both rules. Verdicts are decided under the merge rule. If any verdict flips under the distinct rule, say so in the headline.

### Stage 1: two tasks instead of one

Using the merged labels, each clean reaction gets two labels:
- **A1, single-precursor change:** a new phase forms whose cations all come from one precursor (decomposition, oxidation, hydration, carbonation).
- **A2, cross-reaction:** a new phase forms that contains cations from **both** precursors. **This is the task that matters.**

A reaction can be positive on both. Report n and base rate per task, under both label rules. Reactions where the two precursors share a cation: report them, and exclude them from A2 (cross-reaction is undefined there).

### Stage 2: free energy at the furnace temperature

For each reaction, at its own dwell T and atmosphere (from `transitions.jsonl`; if the atmosphere is missing, assume air and say so):
- **Solids:** G(T) from Bartel et al. 2018 (the SISSO G^δ(T) descriptor), as implemented in pymatgen's `GibbsComputedStructureEntry`. Use MP 2020-corrected energies (primary) and UMA energies (secondary). Cite the pymatgen version used.
- **Gases** (O2, CO2, H2O, N2): tabulated standard G°(T) (NIST-JANAF, or pymatgen's built-in tables) plus kT ln p. Use air partial pressures: p(O2) = 0.21, p(CO2) = 4×10⁻⁴, p(H2O) as stated in the prereg (pick one value and say why). Gases released *into* air use these pressures. Stay within the method's stated temperature range, and report any reactions outside it.
- **Rules computed per reaction:**
  - **ΔG_cross(T):** the most negative ΔG among products containing cations from both precursors (for A2).
  - **ΔG_single(T):** the most negative ΔG among each precursor's own decomposition, oxidation or carbonation products in air (for A1).
  - The WM-0 0 K reaction energies on the same candidates, for a direct comparison.
- **Sanity check:** BaCO3 + TiO2 → BaTiO3 + CO2 should come out downhill at furnace temperatures in air (the 0 K energy read +0.40 eV/atom). Report its value and a few other gas-releasing reactions.

### Stage 3: tests (same 5 precursor-group folds and bootstrap as WM-0)

Thresholds are fit on training folds only (or use AUROC, which needs none).

**Predictions (copy verbatim into the prereg):**
- **P-W1-1 (finite-T fixes the energy rule on cross-reactions):** on A2, the AUROC of the ΔG_cross(T) rule (MP) minus the 0 K rule (MP) has a CI entirely above 0.
- **P-W1-2 (thermodynamics beats temperature on real reactions; the key test):** on A2, the ΔG_cross(T) rule (MP) minus Tammann's rule has a CI entirely above 0.
- **P-W1-3 (single-precursor sanity):** on A1, the ΔG_single(T) rule has an AUROC CI entirely above 0.5.
- **P-W1-4 (the label rule doesn't drive the conclusion):** P-W1-1 to P-W1-3 give the same verdicts under the merge and distinct rules.

**What the outcomes mean** (write in the prereg):
- **P-W1-2 holds:** equilibrium free energy predicts which pairs react, beyond "is it hot enough". The world model can be built on thermodynamic features plus learned corrections.
- **P-W1-2 fails** (and P-W1-3 holds, so the machinery works): equilibrium thermodynamics does not predict which pairs react. The missing input is kinetics or pathways. The next data must be temperature-resolved (in situ XRD sweeps).
- **P-W1-3 fails:** the free-energy machinery or the A1 labels are wrong. Debug before reading P-W1-2.

**Secondary (no predictions attached):**
- UMA energies in place of MP for every rule;
- a GBT on [ΔG(T) rules, T, Tammann ratio] for A2;
- per-chemistry breakdowns (carbonate-containing vs not).

### Logging
Add result nodes for P-W1-1 to P-W1-4 linked to Q1 in `furnace_argument.json`, write `docs/WM1_RESULTS.md`, add findings to `CLAUDE.md`, rebuild `argument/out`.

### Not in scope
No GPU training. No embeddings (WM-0 showed they add nothing on Task A). No change to the WM-0 results files. Task B (which phase) waits until the labels are fixed and A2 is understood.
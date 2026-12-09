# Paper spine generated from the argument object

Each section is a claim. Height in the 3D view = credence. Evidence is sorted by effective weight
(strength x data quality x validity after bugs). Edit the JSON, rerun, and this outline changes.

##  Pretrained-MLIP features predict reaction outcomes on held-out precursors better than physics rules
Credence 0.20 (not defensible).
Evidence for: P-W0-3 holds for both: embedding LR vs best Task B rule, UMA +0.047 [0.009,0.090], MACE +0.063 [0.024,0.102]; but the best rule (0.110) is below majority (0.126) [docs/WM0_RESULTS.md P-W0-3] (w=0.13)
Evidence against: P-W0-2 fails for both: embedding LR vs best rule on Task A, UMA +0.010 [-0.045,0.067], MACE -0.006 [-0.069,0.062] [docs/WM0_RESULTS.md P-W0-2] (w=0.43); [E] 257/390 Task A positives are single-precursor changes; on cross-reactions Tammann (0.726) matches the energy rules (0.717); GBT on MP energies + T (no embeddings) matches embedding models on Task B [docs/WM0_RESULTS.md follow-ups [E]] (w=0.17)

### 1. The answer does not depend on which universal potential (UMA or MACE-MP-0) supplies the features
Credence 0.70 (defensible).
Evidence for: P-W0-4 holds: UMA vs MACE embedding LR on Task A +0.016 [-0.037,0.068] [docs/WM0_RESULTS.md P-W0-4] (w=0.26); MLIP E_f vs MP (n=265 inventory): UMA MAE 0.051, MACE 0.067 eV/atom; UMA-MACE 0.027; outliers systematic (Bi/Sb/Pb/Sn/Ge/Si oxides, carbonates, all over-bound) [E cause] [docs/WM0_RESULTS.md Stage 1 sanity] (w=0.17)

## Outside the spine (candidates, side results)

### - Thermodynamic rules (DFT reaction energy, Tammann) rank Precursor Genome outcomes at chance
Credence 0.57 (contested).
Evidence for: MIRA findings 39-40: element-filtered DB atoms recover lab sets; on the Precursor Genome no judge and no physics rule beats chance at matched T [github.com/SundarGowtham/MIRA @ ef0fec9, CLAUDE.md findings 39-40; docs/phases/PHASE24_RESULTS.md] (w=0.40); [E] 257/390 Task A positives are single-precursor changes; on cross-reactions Tammann (0.726) matches the energy rules (0.717); GBT on MP energies + T (no embeddings) matches embedding models on Task B [docs/WM0_RESULTS.md follow-ups [E]] (w=0.13)
Evidence against: P-W0-1 holds: reaction-energy rule beats majority on Task A, UMA +0.187 [0.139,0.232], MACE +0.205 [0.156,0.248] (AUROC 0.687/0.706, n=655) [docs/WM0_RESULTS.md P-W0-1] (w=0.26); P-W1-1 fails: on A2 (128/646) finite-T dG_cross (MP) minus 0 K dE0 on the same candidates -0.066 [-0.122,-0.014] [docs/WM1_RESULTS.md Stage 3] (w=0.13)

### - Equilibrium free energy at the furnace temperature (solids by Bartel's G(T), gases at air partial pressures) predicts which precursor pairs cross-react, beyond Tammann's rule
Credence 0.25 (not defensible).
Evidence for: Secondary [C]: UMA dG_cross improves on UMA 0 K (+0.040 [0.002,0.081]) and ties Tammann (+0.015 [-0.051,0.080]); GBT on dG+T+Tammann beats Tammann +0.074 [0.032,0.112]; carbonate pairs dG-Tammann +0.074 [-0.048,0.196], oxide-only -0.142 [-0.231,-0.054] [docs/WM1_RESULTS.md Secondary 4-6] (w=0.13); [E] At matched temperature every energy rule beats Tammann (points: Tammann 0.617, dG MP 0.647, dE0 MP 0.688, dG UMA 0.744); verdicts stable for p(H2O) 0.001-0.03; UMA's carbonate and CO2 over-binding stop cancelling against tabulated CO2 [docs/WM1_RESULTS.md Follow-ups [E]] (w=0.09)
Evidence against: P-W1-2 fails: on A2 dG_cross(T) (MP) 0.604 vs Tammann 0.699, diff -0.095 [-0.170,-0.023] (MDE ~0.12; effect negative, not underpowered); same verdict at e_hull<=0.05 and on the 623 defined rows [docs/WM1_RESULTS.md Stage 3] (w=0.43); P-W1-1 fails: on A2 (128/646) finite-T dG_cross (MP) minus 0 K dE0 on the same candidates -0.066 [-0.122,-0.014] [docs/WM1_RESULTS.md Stage 3] (w=0.21); [E] 257/390 Task A positives are single-precursor changes; on cross-reactions Tammann (0.726) matches the energy rules (0.717); GBT on MP energies + T (no embeddings) matches embedding models on Task B [docs/WM0_RESULTS.md follow-ups [E]] (w=0.13)

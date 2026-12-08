# WM-0: energies and baselines for the Precursor Genome (first world-model run)

*Written 2026-12-08; updated the same night: two potentials (UMA and MACE), uv everywhere, venvs on local disk. Repo: https://github.com/SundarGowtham/furnace (public), cloned next to MIRA on the manifold box. Part 1 is the message to Claude Code. Part 2 is the spec.*

**What this is:** no new embedder is trained. Two pretrained universal interatomic potentials, **UMA** (FAIR) and **MACE-MP-0**, are used as **physics feature extractors**. Each reads a crystal structure and returns an energy plus an internal representation (the "embedding"). With about 1,000 lab reactions, a model must lean on physics it didn't learn from them. WM-0 asks two things:
1. Do those features predict reaction outcomes on held-out precursors better than the thermodynamic rules that sat at chance in MIRA Phase 24?
2. Does the answer hold for both potentials?

---

## Part 1: message to Claude Code

> This is a new public research repo, the successor to MIRA (`../MIRA`, frozen at `ef0fec9`; read it, never commit to it, never write into it, never copy its files here except the `argument/` engine). The goal of the project is a world model of solid-state reactions: state = phases, action = heat, next state = phases. WM-0 is the first run. It builds the physics features every candidate model needs, with two potentials (UMA and MACE-MP-0), and sets the baselines any model must beat.
>
> Read first:
> - `../MIRA/CLAUDE.md` (rules, the repo map's `data/` line, the known-traps line, findings 35–41);
> - `../MIRA/docs/phases/PHASE24_RESULTS.md`;
> - `../MIRA/results/phase24/README.md`;
> - `../MIRA/argument/README.md`.
>
> Then do the **Environment** section of the spec first, and report it before installing anything heavy.
>
> Follow the spec. Stop at Gate W0 and report before Stage 2. Use the GPU for Stage 1. Commit as Gowtham Sundar <gsundar@manifold.lab.supportvectors.ai>, with no Co-Authored-By or session trailers.

---

## Part 2: spec

### Rules
- Never write to `../MIRA` (code, data or venvs). Reference its files by path and commit hash. Read its `data/cache` in place; don't copy GB-sized files.
- **The repo is public.** `.env` (holding `HF_TOKEN` and `MP_API_KEY`), `data/`, model weights and large outputs are gitignored from the first commit. Never print a token in a log, a doc or a commit.
- Never delete or overwrite runs, data or results. Scripts go in `research/`, outputs in `results/` (small summaries only), docs in `docs/`. Large outputs go in a gitignored `data/`.
- **`uv` for everything:** creating envs, installing packages (`uv add`, `uv pip install --python <env>`), and running (`uv run`). No bare `pip` or `conda`.
- `docs/WM0_PREREG.md` is committed before any Stage 2 model sees a held-out precursor.
- Every number gets its n. Post-hoc findings are tagged [E]. Failed predictions are stated as failed.
- If something doesn't match this spec, stop and report.

### Environment (do first; report before heavy installs)
1. **Learn how MIRA did it, read-only.** The repo lives on NFS; venvs live on local disk.
   - `ls -la ../MIRA/.venv` (is it a symlink? where to?); `cat ../MIRA/pyproject.toml`.
   - Check the environment variables MIRA's shell setup or scripts use (`UV_PROJECT_ENVIRONMENT`, `UV_CACHE_DIR`, `UV_LINK_MODE`).
   - MIRA had a second env, `$HOME/envs/mira-vllm`, used by `scripts/phase20_stages/_sample.sh` and `scripts/phase23_stages/S0_gate.sh`, to keep vLLM's pins out of the main env.
   - Report the pattern found: where envs live, how the repo points at them, the uv cache location, and the link mode (hardlinks fail across NFS and local disk, so expect `UV_LINK_MODE=copy` or a cache on the same disk as the env).
2. **Mirror that pattern, with three envs on local disk** (names are suggestions):
   - `furnace` (main: pymatgen, mp-api, numpy, pandas, scikit-learn, autograd, networkx, python-dotenv). This is the project env, `uv sync`-managed from `pyproject.toml`, linked from the repo the way MIRA's `.venv` is.
   - `furnace-uma` (fairchem-core with UMA, torch with CUDA, huggingface_hub).
   - `furnace-mace` (mace-torch, torch with CUDA).

   UMA and MACE pin different torch and e3nn versions, so they never share an env; this is the same reason MIRA split out vLLM. Each potential env gets its own small requirements file in `envs/` (committed), installed with `uv pip install --python <env>/bin/python -r envs/<name>.txt`, and the resolved versions are frozen with `uv pip freeze` to `envs/<name>.lock.txt` (committed).
3. **Secrets:** load `.env` with python-dotenv, or `set -a; source .env` in scripts. `huggingface_hub` reads `HF_TOKEN` from the environment, so no interactive login is needed. Verify UMA access with a short download check (`uv run --python <furnace-uma> -c ...` loading the UMA checkpoint), and report pass or fail.
4. **Hand-off between envs:** the potential envs read structures from `data/structures/` and write per-phase results to `data/features/<potential>/` (parquet or npz plus a JSON manifest with model name, checkpoint, version and git commit). The main env reads those. No cross-env imports.
5. Report: env paths, torch and CUDA versions in each GPU env, the GPU seen (`nvidia-smi`), and the UMA and MACE load checks. Then continue to Setup and Stage 0 without waiting, unless something failed.

### Setup
- `CLAUDE.md`: MIRA's rules (prereg, [C]/[E], no deletes, commit identity, American English, no invented numbers), an **Environment** section that records exactly what step 2 built and how to activate each env, and a "Findings" section, empty for now.
- `argument/`: copy MIRA's engine, templates and `SCHEMA.md`. The new `furnace_argument.json` gets:
  - question Q1: "Can a learned model predict solid-state reaction outcomes better than physics rules?";
  - a literature node L_MIRA pointing to MIRA findings 39–40 at `ef0fec9`;
  - dataset node D_PG;
  - method nodes M_UMA and M_MACE;
  - experiment X_WM0 (planned).

### Stage 0: inventory and reuse check (CPU, main env)
1. Load `../MIRA/results/phase24/transitions.jsonl`. List every unique phase (the 46 precursors plus every observed product) with formula and count.
2. **Check what MIRA already has before fetching anything.** Inspect `../MIRA/data/cache/` (phase-diagram shards from `get_entries_in_chemsys`, and `mp_formula_set.pkl`, 40,724 formulas) and `../MIRA/data_curation/data_pull_3.py` (it pulled summary docs with a `structure` field; find where those were saved). Report:
   - what is cached: energies only (ComputedEntry), structures (ComputedStructureEntry, or summary docs with `structure`), or both;
   - which Precursor Genome chemical systems and phases the cache covers;
   - whether Phase 24 already computed any MP reaction energies that can be reused (`../MIRA/research/phase24/`).
3. For each phase, take the lowest-energy MP entry with that formula. Take the structure from MIRA's cache if present; otherwise fetch only the missing ones from the MP API and save them in `data/structures/`. If there is none, record "no structure" and do not guess. Report coverage, and how many came from the cache vs the API.

### Stage 1: energies and embeddings (GPU, both potentials)
Run the same pipeline twice, once in `furnace-uma` (UMA, inorganic-materials task) and once in `furnace-mace` (MACE-MP-0 medium). Same structures, same relaxation settings (optimizer, fmax, max steps, fixed cell or not), stated once in a config file used by both.
1. Relax every structure. Store, per phase and potential: the relaxed energy per atom, the formation energy against elemental references computed with the same potential, a per-structure embedding (mean-pooled node features from the last layer; record the dimension), relaxation convergence and wall time.
2. **Sanity check, per potential:** formation energies vs Materials Project. Report MAE and n, and list phases off by more than 0.2 eV/atom.
3. **UMA vs MACE ([E], descriptive):** MAE between the two potentials' formation energies, and the phases where they disagree by more than 0.1 eV/atom. Embeddings are not comparable across models; compare only the energies.
4. **Per reaction in `transitions.jsonl`:** the reaction energy to each observed product, and the most negative reaction energy among the products in the phase diagram, with MP, UMA and MACE energies. Report how often the three agree on the sign and on the "most negative product".

**Gate W0** (report and stop):
- structure coverage ≥ 90% of phases appearing in clean records;
- per-potential MAE vs MP, with outliers listed;
- the UMA-vs-MACE comparison;
- the number of clean records with full features from both potentials.

### Stage 2: baselines on held-out precursors (after my reply; prereg first)
- **Task A:** does any new phase form (yes/no)?
- **Task B:** which product phase is most abundant (top-1 among candidate phases in the chemical system)?
- **Splits:** group k-fold by precursor. Each fold holds out a set of precursors, and every reaction containing a held-out precursor is in the test fold. Use 5 folds with a fixed seed, and the same folds for every model and potential.
- **Baselines:**
  - majority class;
  - Tammann ratio (T over the mean precursor melting point);
  - the reaction-energy rule with MP, UMA and MACE energies (threshold fit on train folds only);
  - the "most negative product" rule for Task B, with each energy source.
- **Models:** logistic regression and gradient-boosted trees on [energies + T], then the same with embeddings added, fitted separately for UMA and for MACE. Small, no tuning beyond a fixed grid stated in the prereg.
- **Metrics:** AUROC for A, top-1 accuracy for B, 95% CIs by bootstrap over held-out precursors.
- **Predictions** (write in the prereg):
  - **P-W0-1:** the MLIP reaction-energy rule beats majority on Task A (CI above), for each potential.
  - **P-W0-2:** the embedding model beats the best rule on Task A by a CI excluding 0, for each potential.
  - **P-W0-3:** the same for Task B.
  - **P-W0-4:** UMA's and MACE's embedding models do not differ (paired CI on the difference includes 0) on Task A.
  - State what each outcome means:
    - If P-W0-2 holds for both potentials, learned physics features carry what one energy number misses, and the result does not depend on one model.
    - If it holds for one potential only, say which, and treat it as fragile.
    - If it fails for both, structure-level features alone don't carry it; the world model needs kinetics or pathway data.

### Logging
Every result goes into `furnace_argument.json` (result nodes linked to Q1, with M_UMA or M_MACE as the method) and into `docs/WM0_RESULTS.md`. Rebuild `argument/out`.

### Not in scope
No LLMs. No RL. No neural operators or JEPA yet: those wait for the deep research. Do not touch MIRA.
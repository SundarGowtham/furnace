# CLAUDE.md: furnace

A world model of solid-state reactions: **state** = phases present, **action** =
heat (T, time, atmosphere), **next state** = phases present. Successor to MIRA
(`../MIRA`, frozen at `ef0fec9`). WM-0 (the first run) builds physics features
from two pretrained universal interatomic potentials (UMA, MACE-MP-0) on the
Precursor Genome and sets the baselines every later model must beat. Spec:
`misc/WM0_PROMPTS.md`.

## Rules (carried over from MIRA)

- **Never write to `../MIRA`** (code, data, venvs). Read its files in place; cite them by path and
  commit (`ef0fec9`). Don't copy GB-sized files. The only code copied from it is `argument/`.
- **The repo is public.** `.env` (`HF_TOKEN`, `MP_API_KEY`), `data/`, model weights and large
  outputs are gitignored. Never print a token in a log, doc or commit.
- **Pre-register before testing.** A phase's prereg (`docs/<PHASE>_PREREG.md`) is committed before
  any model sees a held-out item. Predictions are stated with the rule that decides them.
- **[C] / [E].** Pre-registered (confirmatory) results are [C]; anything found after looking is
  tagged [E]. Failed predictions are stated as failed, in the same table as the ones that held.
- **Every number gets its n**, and CIs where a claim rests on a comparison. No invented numbers:
  every number in a doc traces to a file under `results/` or a script's output.
- **Never delete or overwrite** runs, data or results. New results files only (check
  `git ls-files` before choosing a name). Scripts in `research/`, small outputs in `results/`,
  docs in `docs/`, large outputs in gitignored `data/`.
- **Commit identity:** Gowtham Sundar <gsundar@manifold.lab.supportvectors.ai> (set in the repo's
  `.git/config`). No `Co-Authored-By` or session trailers.
- American English. Dense, plain prose.
- **Argument object** (`argument/`): register a phase's nodes before it runs (question,
  experiment `status: planned`, `uses`, `hypothetical`), add result nodes after (`verdict`, `q`,
  `src`), rebuild with `uv run python argument/build.py`, and commit the JSON and `argument/out/`
  together. Never rename or delete node ids; edit a judgment number only with a `note`.
  Protocol: `argument/SCHEMA.md` §7.

## Environment

One env for everything (the user's call, 2026-12-08: one env unless something forces a split).

- **Where:** `.venv` is a symlink to `/home/gsundar/.venvs/furnace` (local NVMe; the repo itself is
  on NFS at `/users/gsundar/projects/furnace`, also reachable as `/home/gsundar/projects/furnace`).
  Same pattern as MIRA (`../MIRA/.venv -> /home/gsundar/.venvs/MIRA`). The user's `~/.bashrc`
  sets `UV_CACHE_DIR=$HOME/.cache/uv` (local disk) and `UV_LINK_MODE=copy` (hardlinks fail across
  NFS and local disk), and wraps `uv` to point `UV_PROJECT_ENVIRONMENT` at `~/.venvs/<project>`
  when no `.venv` exists.
- **Managed by:** `uv sync` from `pyproject.toml`, locked in `uv.lock`. Run everything with
  `uv run python ...` (or `.venv/bin/python`). Python 3.12.
- **Resolved (2026-12-08):** torch 2.8.0+cu128 (CUDA 12.8; sees the RTX 5090, 32 GB, driver
  595.71), fairchem-core 2.21.0 (UMA), mace-torch 0.3.17, **e3nn 0.5.1**, pymatgen, mp-api,
  numpy, pandas, pyarrow, scikit-learn, autograd, networkx, python-dotenv.
- **The e3nn override.** fairchem-core requires e3nn>=0.5; mace-torch pins e3nn==0.4.4.
  `pyproject.toml` overrides e3nn to 0.5.1. Checks run 2026-12-08:
  - e3nn 0.5.6 and 0.6.0 cannot unpickle the MACE-MP-0 checkpoint (`ValueError: too many values to unpack` in `e3nn/util/codegen/_mixin.py`); 0.5.0 and 0.5.1 can.
  - MACE-MP-0 medium under e3nn 0.5.1 vs a reference env on the official 0.4.4 pin (same torch, float64, n=10 rattled bulk crystals): max |dE| 8.9e-16 eV/atom, max |dF| 2.2e-15 eV/A, max |dstress| 2.9e-17. Identical to rounding.
  - UMA `uma-s-1p1` (`omat` task) loads and evaluates MgO at -5.9278 eV/atom before and after the override.
  - Do not bump e3nn past 0.5.1 without redoing this check.
- **Secrets:** `.env` holds `HF_TOKEN` and `MP_API_KEY`. Load with python-dotenv, or
  `set -a; source .env; set +a` in shell. `huggingface_hub` reads `HF_TOKEN` from the environment.
- **Model weights:** `HF_HOME=/models/huggingface` (shared, set in `~/.bashrc`); UMA downloads
  there so the cluster keeps one copy. MACE-MP-0 caches under `~/.cache/mace`.
- **GPU jobs:** `export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True`. Long jobs in tmux with
  `tee` to `run_logs/` (gitignored) so they survive logout.
- **No vLLM env.** WM-0 has no LLMs. MIRA's `~/envs/mira-vllm` is MIRA's and is not used.

## Data flow (WM-0)

- Inputs (read in place): `../MIRA/results/phase24/transitions.jsonl` (1,035 reactions),
  `../MIRA/data/precursor_genome/ledger_precursor_genome.json` (melting points),
  `../MIRA/data/cache/pd_shards/*.pkl` (MP `PhaseDiagram`s of `ComputedStructureEntry`).
- `data/structures/`: one MP structure per phase (from MIRA's cache or the MP API).
- `data/features/<potential>/`: per-phase relaxed energies, embeddings, manifest (model,
  checkpoint, versions, git commit).
- `results/wm0/`: small summaries. `docs/WM0_*.md`: prereg and results.

## Findings

(none yet)

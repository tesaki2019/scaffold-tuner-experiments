# Scaffold-tuner experiments

Reproducible validation of [Scaffold-tuner v2.1.2](https://github.com/tesaki2019/scaffold-tuner), a descriptor-constrained, scaffold-preserving molecular editing tool.

**Start here — three notebooks only:**

| Notebook | Purpose |
|---|---|
| [01 Validation](validation/01_validation.ipynb) | 1,000-parent validation |
| [02 Parameter optimization](comparison/02_parameter_optimization.ipynb) | Development-only CReM and RL selection (SI) |
| [03 Comparison](comparison/03_comparison.ipynb) | Four primary methods; prior-only ablation (SI) |

All notebooks default to `MODE = "review"` (saved results, no large generation runs). Set `MODE = "run"` or `ST_MODE=run` to reproduce them. Only manuscript figures, compact tables and essential status messages are displayed. Intermediate diagnostics remain local; detailed audit CSVs and hashes remain available. Do not mix these results with earlier v1.0.3 workflows.

## Quick start

Python 3.11 in a fresh environment is recommended (macOS/Linux). Git must be installed.

```bash
git clone https://github.com/tesaki2019/scaffold-tuner-experiments.git
cd scaffold-tuner-experiments
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r validation/requirements.txt
python -m jupyterlab validation/01_validation.ipynb
```

For conda users, replace the virtual-environment commands with `conda create -n scaffold-tuner-validation python=3.11 pip --no-default-packages -y` and `conda activate scaffold-tuner-validation`. Do not install into `base`.

In JupyterLab select the kernel from the new environment and run all cells. The requirements install Scaffold-tuner from the main/default branch. The notebook checks that Scaffold-tuner is 2.1.2 and RDKit is 2025.09.4. If main changes, restore the frozen release using `python -m pip install --no-deps "git+https://github.com/tesaki2019/scaffold-tuner.git@v2.1.2"` after installing the requirements (check that RDKit remains 2025.09.4).

A quick 20-parent run:

```bash
ST_MODE=run ST_N_PARENTS=20 python -m jupyterlab validation/01_validation.ipynb
```

In run mode, the default is all 1,000 parents with two workers. Set `ST_N_JOBS=1` for serial execution or increase it if appropriate. The entire run includes independent verification and two ablation runs per parent. The elapsed time depends on hardware. Results go to `validation_results/full/` or `validation_results/smoke_20/`. For a noninteractive run:

```bash
ST_MODE=run python -m jupyter nbconvert --to notebook --execute validation/01_validation.ipynb --output 01_validation_executed.ipynb --ExecutePreprocessor.timeout=3600
```

## Data

- `data/chembl_1000_parents.csv`: existing development parents (1,000 rows).
- `data/chembl_parent_candidates.csv`: original repository snapshot of 100,000 ChEMBL-derived candidate rows.
- `data/chembl_holdout_v2_1_2.csv`: frozen molecule-disjoint holdout (1,000 parents). Excludes shared ChEMBL IDs and non-isomeric canonical SMILES; 277 test parents share a Murcko scaffold with the development set. Not an external or scaffold-disjoint dataset.
- `data/holdout_metadata.json`: SHA-256 checksums and split provenance. `python validation/prepare_holdout.py` reconstructs the fixed set using seed 1042 and RDKit 2025.09.4; no ChEMBL API requests are needed.

Data source: [ChEMBL](https://www.ebi.ac.uk/chembl/), EMBL-EBI. The CSVs originate from the supplied existing experimental repository. The exact upstream release and extraction date were not available for verification; confirm these and the upstream [data license](https://chembl.gitbook.io/chembl-interface-documentation/about) before manuscript submission. The holdout is separated by molecular identity, not by time, source or scaffold. No unpublished docking data are included.

## Evaluation

Seven original single-descriptor tasks (HBD, HBA and RotB +/-1; AR +1) and two simultaneous HBD/HBA requests are evaluated. AR -1 is excluded because the parent aromatic scaffold is protected. Five descriptor counts are monitored, including heteroatom count (HA). Coverage uses all fixed parents as denominator; strict coverage fixes unspecified monitored counts. Locality, collateral changes and top-ten fingerprint diversity are conditional on success. The raw enumeration is reused across tasks. Independent RDKit checks, tier ablations and generation counters are provided. Random-order coverage is the exact probability of finding a hit within a limited number of valid unique candidates of the **same** set. Full generate-and-filter gives the same coverage; this is not a demonstration of superiority or an equal-compute comparison. Generation wall time is measured separately and is hardware dependent.

## Verified results (v2.1.2)

The notebook contains executed results for all 1,000 holdout parents. Full enumeration produced 285,003 distinct parent-product pairs from 338,558 attempts. Every output passed independent descriptor, scaffold-containment and similarity checks. All 1,000 parents produced at least one candidate; 999 supported both HBD/HBA hypotheses. Exact Murcko equality was 66.7% (parent-scaffold containment: 100%). The full calculation used Python 3.13.5, RDKit 2025.09.4 and four workers on Linux; the full run including checks and ablations took 267.7 seconds. Timing is machine-specific. A separate 20-parent serial run reproduced all task metrics for those parents. Full CSVs and figures are in `validation_results/full/`. The concise review notebook loads the saved full results after verifying their checksums, and reruns only the illustrative structure example. A separate three-parent run and subsequent review verified the new execution path. The notebook has not yet been run on macOS, and the GitHub installation command has not been executed here; the exact supplied v2.1.2 source was used locally.

## Comparison workflow (50-parent panel)

**Status: Scaffold-tuner and the single-cut MMPA baseline have been executed. CReM and LibInvent require a real external installation and model/database integration check; no results for these methods are claimed.** The notebook reports missing or failed runs and prevents publication-ready status until the scheduled runs are complete. This is separate from the 1,000-parent validation above. The earlier `validation/02_external_evaluation.ipynb` is superseded.

The same 50 parent structures are selected from the frozen holdout, taking the first 50 parents without specified atom/bond stereochemistry in the fixed order. The selection does not use generation outcomes. This is a connectivity-level comparison, not evidence of stereo retention or independent external validation. All nine tasks use identical RDKit count definitions, exact target matching, unchanged-parent/duplicate removal and parent Murcko containment. Strict matching fixes the other monitored counts (HBD, HBA, RotB, AR and heteroatom count). See [protocol](COMPARISON_PROTOCOL.md) and [SI methods draft](SUPPORTING_INFORMATION.md).

### Review the saved results without installing external generators

After the Quick start installation above:

```bash
python -m jupyterlab comparison/03_comparison.ipynb
```

The notebook defaults to `MODE = "review"`, which checks the hashes of the saved runs/results and displays the actual saved outputs. Set `MODE = "run"` to execute all missing comparisons. Missing internal/MMPA runs are reconstructed; existing run manifests and candidate checksums are verified. The supplied MMPA results were generated from the same source snapshot after excluding every holdout molecule by normalized connectivity. No external model/database is bundled. Use `python comparison/run_all.py --local-only` only to regenerate the local-method summaries if needed; it does not run external generators or complete the comparison.

### Tune CReM on the separate development panel (SI)

In the validation environment:

```bash
python -m pip install 'crem==0.3.2'
```

The fixed development panel (`data/optimization_panel.csv`, 50 parents) has no shared molecular identities or Murcko cores with the final 50-parent panel. The development search covers radius 1/2/3, max_size 4/8/12 and symmetric heavy-atom increment limits 2/5/10 (27 settings, three seeds). The same reference DB excludes all 1,000 holdout identities. Scaffold heavy atoms are protected; H replacement is allowed. Select one setting by macro target coverage, strict coverage, conditional top-1 similarity, then elapsed time (final tie: ascending parameter tuple). All configurations must finish without errors. This is a bounded search, not proof of global optimality. The final comparison reads the selected JSON and verifies the database hash. The grid results and heatmap belong in SI; tuned CReM belongs in the main comparison.

```bash
python comparison/optimization.py --method crem --workers 4
```

The database and model integration must pass real preflight. See the [CReM API](https://crem.readthedocs.io/en/stable/reference/crem/). If DB construction fails, move the incomplete `resources/crem_reference_grid.db` aside before retrying.

### Complete the LibInvent comparison

REINVENT4 v4.9 is installed in a **separate** environment (do not replace the validation RDKit). Follow the [v4.9 release](https://github.com/MolecularAI/REINVENT4/releases/tag/v4.9) and [installation instructions](https://github.com/MolecularAI/REINVENT4/tree/v4.9). For example, on macOS:

```bash
cd ~/github
git clone --branch v4.9 --depth 1 https://github.com/MolecularAI/REINVENT4.git
conda create -n reinvent4 python=3.11 pip --no-default-packages -y
conda activate reinvent4
cd REINVENT4
python install.py mac
reinvent --help
export ST_REINVENT_BIN="$(command -v reinvent)"
conda activate scaffold-tuner-validation
cd ~/github/scaffold-tuner-experiments
```

On Linux choose the appropriate `install.py` backend (e.g. `cpu`). Download the compatible official LibInvent prior from the Zenodo record linked by REINVENT4 v4.9, store as `resources/libinvent.prior` (not Mol2Mol and not a random initial model). The previous repository used the following URL; its availability and model compatibility have not been verified here. If it fails, use the official release's prior link and set `ST_LIBINVENT_URL` to the actual source URL so it is recorded in the manifest.

```bash
mkdir -p resources
curl -fL 'https://zenodo.org/records/20701824/files/libinvent.prior?download=1' -o resources/libinvent.prior.part && mv resources/libinvent.prior.part resources/libinvent.prior
export ST_LIBINVENT_PRIOR="$PWD/resources/libinvent.prior"
export ST_REINVENT_DEVICE=cpu
```

For a GPU use a supported PyTorch device (recorded in the manifest). Real preflight runs a prior sample and a two-step RL job on a non-panel structure before launching the panel. A failure is reported, not treated as zero scientific performance. Use the model's actual emitted CSV rows; the program verifies the RL score against an independent RDKit oracle. The full comparison uses fresh agents for each parent and task, three seeds, with step count chosen on the first five development parents (16/32/64 steps; nominal budget 1,000; one seed; 135 pilot jobs). The generator may batch per scaffold input, so emitted row counts and true scoring calls are **not** asserted equal. Prior-only is a supplementary ablation, not a substitute for RL. The full RL experiment comprises 1,350 parent/task/seed jobs and can be computationally demanding; completed jobs are cached and resume is supported. Do not publish the results until the real preflight and full runs pass.

### Select RL learning steps (SI)

```bash
python comparison/optimization.py --method rl
```

Or open `comparison/02_parameter_optimization.ipynb` and set `MODE = "run"`. The pilot uses all nine tasks, one seed, five development parents, and the same selection hierarchy as CReM. It is intentionally small; other RL hyperparameters remain fixed. Inspect learning trajectories and actual reported row counts. No claim of fully optimized RL is made.

### Run the comparison and prepare results for GitHub

From the validation environment with the external setup complete (set `MODE = "run"` in the notebook):

```bash
python -m jupyterlab comparison/03_comparison.ipynb
```

Alternatively, execute the same workflow non-interactively:

```bash
python comparison/run_all.py --workers 4 --require-complete
```

Run manifests and emitted candidate CSVs are stored in `comparison_runs/<run>/`. Use `comparison_results/full_panel/run_status.csv`, `publication_status.json` and `execution_notes.json` to distinguish missing runs, errors and completed runs. `method_summary.csv` includes only methods with all scheduled seeds and no runtime errors. `per_parent_task.csv` preserves the denominators and `paired_differences.csv` reports paired parent-bootstrap intervals. Tuned CReM appears in main figures; its grid belongs in SI. `main_*` plots are partial until both external methods finish. Outputs are regenerated when rerunning the comparison. Do not label a partial run as a final cross-method comparison. Actual emitted rows, unique candidates and runtime are distinct budgets; full-set, first-K and random-order post-filter analyses are not interchangeable.

For GitHub, keep the original `.git` and copy this package into the existing clone; inspect the diff before staging. Commit the notebooks, code, fixed datasets, final result folders and run manifests/candidate CSVs. Commit the optimization grid CSVs, selected JSONs, CReM heatmap and consolidated development audit tables. The `.gitignore` excludes bulky resources, intermediate REINVENT jobs/checkpoints, console logs and individual CReM restart fragments. Retain the intermediate RL job TOML, raw CSV, resolved config and score-check records separately (e.g. a persistent research archive) and make them accessible to reviewers. Keep the license of each upstream source. Confirm the ChEMBL release and data redistribution terms before publishing. No private docking data or trained models are redistributed in this package.

## Output policy

| Location | Retain and publish |
|---|---|
| `validation_results/full/` | Coverage/tier and budget figures, summary tables, per-parent audit, metadata and hashes |
| `optimization_results/` | `crem_grid.csv`, `crem_grid.png`, `crem_selected.json`, `crem_development_rows.csv.gz`, `rl_grid.csv`, `rl_selected.json`, `rl_development_rows.csv` (when executed) |
| `comparison_results/full_panel/` | One set of `main_*.png` figures, final summary/CI/cost/applicability tables, per-parent/seed audit, RL learning curves and status/hashes |
| `comparison_runs/<run>/` | Emitted SMILES, run metadata and manifest (necessary to recompute the comparison) |

Local only: `local_logs/`, `optimization_results/crem_r*_s*_i*_*` restart CSV/JSONs, `comparison_runs/libinvent_jobs/`, databases/priors under `resources/`, and smoke outputs. They remain available for restart/diagnostics; archive raw job evidence separately. Python progress messages are redirected to local logs; errors still propagate. The comparison creates no duplicate `SI_*.png` figures: prior-only results are included in the supplementary table and full CSVs. Do not delete the audit tables or candidate CSVs merely to reduce notebook output.

### Current measured comparison

The 50-parent scaffold-tuner/MMPA experiments are complete. HBD +1 with HBA unchanged: 100% vs 65.3% (MMPA three-seed mean); strict coverage for that request: 18% vs 24%. These are configured-panel results, not general superiority. All other tasks, actual budgets, locality, diversity and paired intervals are provided in the CSVs. See [VALIDATION_STATUS.md](VALIDATION_STATUS.md) for exact run status.

### Local tests

```bash
python -m pip install pytest
python -m pytest -q tests/test_comparison.py
```

The tests check the common evaluator, single-cut MMPA, LibInvent input construction and the local scoring contract. They do not substitute for execution of the external tools. See [VALIDATION_STATUS.md](VALIDATION_STATUS.md).

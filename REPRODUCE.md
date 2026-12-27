# Reproducing the experiments

For the manuscript and SI figures, use the [frozen report](publication/README.md#reproduce-the-figures) instead. The instructions below are for **regeneration in a separate clone**. Running generation or tuning writes local results, potentially replacing the supplied tables. Keep the original archive for comparison.

## Validation and tests

From the repository root:

```bash
conda create -n scaffold-tuner-validation python=3.11 pip -y
conda activate scaffold-tuner-validation
python -m pip install -r validation/requirements.txt pytest
python -m pytest -q
python -m jupyterlab
```

Use fresh kernels. Notebooks 01 and 02 default to review. Set ST_MODE=run before starting JupyterLab only to regenerate their data. Notebooks 03–05 read saved status and diagnostics; generation is via the CLI below. The publication notebook uses its own environment.


## Data

- `data/chembl_1000_parents.csv`: existing development parents (1,000 rows).
- `data/chembl_parent_candidates.csv`: original repository snapshot of 100,000 ChEMBL-derived candidate rows.
- `data/chembl_holdout_v2_1_2.csv`: frozen molecule-disjoint holdout (1,000 parents). Excludes shared ChEMBL IDs and non-isomeric canonical SMILES; 277 test parents share a Murcko scaffold with the development set. Not an external or scaffold-disjoint dataset.
- `data/holdout_metadata.json`: SHA-256 checksums and split provenance. `python validation/prepare_holdout.py` reconstructs the fixed set using seed 1042 and RDKit 2025.09.4; no ChEMBL API requests are needed.


## Optional: repeat the development searches

The supplied locks and CSVs allow skipping both optimization commands. Install CReM and configure REINVENT4 even when skipping the searches if you want to generate new molecules.

### Tune CReM on the separate development panel (SI)

In the validation environment:

```bash
python -m pip install 'crem==0.3.2'
```

The fixed development panel (`data/optimization_panel.csv`, 50 parents) has no shared molecular identities or Murcko cores with the final 50-parent panel. The development search covers radius 1/2/3, max_size 4/8/12 and symmetric heavy-atom increment limits 2/5/10 (27 settings, three seeds). The same reference DB excludes all 1,000 holdout identities. Scaffold heavy atoms are protected; H replacement is allowed. Select one setting by macro target coverage, strict coverage, conditional top-1 similarity, then elapsed time (final tie: ascending parameter tuple). All configurations must finish without errors. This is a bounded search, not proof of global optimality. The final comparison reads the selected JSON and verifies the database hash. The SI describes the development search. The main comparison uses the selected CReM setting.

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

Use the official prior linked from the REINVENT4 v4.9 README, not Mol2Mol. Set absolute paths and compare the SHA-256 with the [RL lock](optimization_results/rl_selected.json). The archived experiment used CPU. For Linux use the corresponding REINVENT4 backend instead of mac.

```bash
export ST_LIBINVENT_PRIOR="$PWD/resources/libinvent.prior"
export ST_REINVENT_DEVICE=cpu
shasum -a 256 "$ST_LIBINVENT_PRIOR"
```

### Select RL learning steps (SI)

```bash
python comparison/optimization.py --method rl
```

Or open `comparison/02_parameter_optimization.ipynb` and set `MODE = "run"`. The pilot uses all nine tasks, one seed, five development parents, and the same selection hierarchy as CReM. It is intentionally small; other RL hyperparameters remain fixed. Inspect learning trajectories and actual reported row counts. No claim of fully optimized RL is made.

## Run all methods

```bash
python comparison/run_all.py --workers 4 --require-complete
```

This can launch 1,350 RL jobs. The program verifies the selected grids, prior and CReM database hashes. A rebuilt database may differ across environments: investigate mismatches, do not bypass checks. A nonzero exit (2 for an incomplete schedule) is **not** success. Inspect local comparison_results/full_panel/run_status.csv and execution_notes.json. The frozen run had 60 input-error jobs (108 parent–task rows). Do not automatically classify new failures as input errors.

To repeat the original post hoc diagnostics with matching local logs and manifests, see [input audit](comparison/FAIR_COMPARISON.md) and [sensitivity](comparison/SENSITIVITY.md). These require the original failure pattern. The frozen publication data are never automatically replaced by new runs.

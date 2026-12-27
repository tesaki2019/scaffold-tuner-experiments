# Scaffold-tuner experiments

[**Read the benchmark**](publication/README.md) · [Build figures on GitHub](#reproduce-the-figures-and-table-s3) · [Generation instructions](REPRODUCE.md) · [Scaffold-tuner v2.1.2](https://github.com/tesaki2019/scaffold-tuner/tree/v2.1.2)

We evaluated nine exact descriptor-change requests. Success means finding at least one matching candidate; strict success also fixes every other monitored count. These are parent–task success rates, not the percentage of molecules matching a request.

### Common panel · 48 parents

| Method | First 100 (%) | Strict (%) | All (%) | Strict (%) |
|---|---:|---:|---:|---:|
| Scaffold-tuner | 86.81 | 29.63 | 89.58 | 34.95 |
| CReM | 72.30 | 18.98 | 89.27 | 45.37 |
| Single-cut MMPA | 71.84 | 15.12 | 83.26 | 38.27 |
| LibINVENT prior | 81.56 | 16.98 | 87.19 | 29.17 |
| LibINVENT + RL | 81.33 | 17.44 | 89.58 | 57.56 |

Scaffold-tuner had the highest mean success in the first 100 reported outputs, not at every cutoff. With all outputs, LibINVENT + RL and CReM had higher strict success. Native order matters: with 100 random draws from each final unique pool, the Scaffold-tuner minus RL difference was 0.46 percentage points (paired 95% interval −0.75 to 1.57). Output counts do not equalize compute.

![Task-specific results for common parents](publication/tasks.png)

**Input failures:** Only 7 of 13 scheduled runs completed without errors. Six LibINVENT runs had input errors for two parents. The [full 50-parent analysis](publication/README.md) counts them as failures; the common analysis excludes the same parents for every method. Both the common subset and the 100-output focus are exploratory. See [run status](publication/data/run_status.csv), [all cutoffs](publication/budget.csv) and [paired intervals](publication/paired.csv).

### Reproduce the figures and Table S3

**On GitHub:** Actions → **Build manuscript figures** → **Run workflow** → `main`. Open the completed run and download **JCAMD-figures** under *Artifacts*. This manual workflow does not commit anything. Without write access, use a fork with Actions enabled or run locally.

**Locally:** run from the repository root with Python 3.12. Neither option runs a generator or requires model weights.

```bash
python3.12 -m venv .review
source .review/bin/activate
python -m pip install -r publication/requirements.txt
python publication/figures.py
```

Both routes create five print TIFFs (Figures 1–4 and S1; 174 mm, 1,200 dpi, RGB) and regenerate [Table S3](publication/table_s3.csv). The workflow checks the CSV and uploads only the five figures. Use a fresh `publication/artwork/` folder to avoid mixing in older exports.
See [figure definitions](publication/README.md#reproduce-the-figures) or use the [review notebook](publication/analysis.ipynb) to rebuild the summaries as well.

### Supporting analyses

1. [Validation](validation/01_validation.ipynb) — 1,000 parents including the comparison sample.
2. [Parameter selection](comparison/02_parameter_optimization.ipynb) — [CReM grid](optimization_results/crem_grid.csv) and [RL pilot](optimization_results/rl_grid.csv).
3. [Run status](comparison/03_comparison.ipynb) — original completion check, not a revised pass.
4. [Input failures](comparison/04_fair_comparison.ipynb) — full and common panels.
5. [Sensitivity](comparison/05_sensitivity.ipynb) — nonzero starting counts, output caps and HBA −1 diagnostics.

See [protocol](COMPARISON_PROTOCOL.md) and [environment setup](REPRODUCE.md). The public snapshot does not include raw generator logs, model weights or databases. Source: [ChEMBL](https://www.ebi.ac.uk/chembl/), EMBL-EBI.

### ChEMBL data provenance

The [100,000 candidate records](data/chembl_parent_candidates.csv) were collected in summer 2026 using the ChEMBL web resource client. The timing is consistent with ChEMBL 37, but neither the exact retrieval date nor the database release was recorded. September 11, 2026 is the date of the [first commit containing this file](https://github.com/tesaki2019/scaffold-tuner-experiments/commit/b26ef2a), not the retrieval date.

Use the archived CSV rather than querying the live API. Compare the output of `shasum -a 256 data/chembl_parent_candidates.csv` with [the recorded SHA-256](data/holdout_metadata.json).

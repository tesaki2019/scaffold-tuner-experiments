# Descriptor editing benchmark

Four approaches, five settings, nine requests. **Success** means at least one candidate met the requested count changes. **Strict** additionally fixes the other monitored counts (HBD, HBA, rotatable bonds, aromatic rings and heteroatoms). Each Strict column refers to the immediately preceding condition. Values are percentages, not fractions of individual candidates.

| Panel | Method | First 100 | Strict | Random 100 | Strict | All | Strict |
|:---|:---|---:|---:|---:|---:|---:|---:|
| Full (50) | Scaffold-tuner | 86.89 | 29.11 | 88.32 | 23.80 | 89.56 | 34.67 |
| Full (50) | CReM | 72.74 | 18.96 | 82.01 | 19.82 | 89.26 | 45.26 |
| Full (50) | MMPA | 72.44 | 15.26 | 73.42 | 15.44 | 83.48 | 37.85 |
| Full (50) | LibINVENT prior | 78.30 | 16.30 | 78.87 | 16.02 | 83.70 | 28.00 |
| Full (50) | LibINVENT + RL | 78.07 | 16.74 | 84.40 | 23.40 | 86.00 | 55.26 |
| Common (48) | Scaffold-tuner | 86.81 | 29.63 | 88.38 | 23.79 | 89.58 | 34.95 |
| Common (48) | CReM | 72.30 | 18.98 | 81.80 | 19.74 | 89.27 | 45.37 |
| Common (48) | MMPA | 71.84 | 15.12 | 72.86 | 15.26 | 83.26 | 38.27 |
| Common (48) | LibINVENT prior | 81.56 | 16.98 | 82.16 | 16.69 | 87.19 | 29.17 |
| Common (48) | LibINVENT + RL | 81.33 | 17.44 | 87.92 | 24.38 | 89.58 | 57.56 |

**Full** counts input failures as non-successes. **Common** excludes the same two parents from every method. **First 100** uses native output order, including invalid and repeated rows. **Random 100** is the expected success for up to 100 draws without replacement from the final valid, unique, core-containing, changed pool. **All** uses each method's complete output, not a matched budget.

![Task-specific success rates for common parents](tasks.png)

### What changes the conclusion?

- For HBD +1 with HBA unchanged, Scaffold-tuner found a match within 100 outputs for 48/48 common parents. Only 9/48 also met the strict criterion. With all outputs, LibINVENT + RL also reached 48/48 for the requested changes.
- Scaffold-tuner had the highest nine-task mean at 100 ordered outputs, not at every cutoff. With 100 random draws, its common-panel advantage over RL was only 0.46 percentage points (paired 95% interval −0.75 to 1.57). RL's final pool includes later training steps.
- With all outputs, RL and CReM had higher strict success than Scaffold-tuner. For HBA −1, Scaffold-tuner produced 606 matches across 35/50 parents but no strict match. This is a limitation observed here, not proof that strict edits are impossible.

### Scope and supporting data

- [All tasks and cutoffs](budget.csv) · [Paired differences](paired.csv) · [Raw evaluation rows](data/per_parent_task.csv) · [Input failures](data/input_errors.csv) · [Original run status](data/run_status.csv)
- [Decrements with starting count ≥1](data/decrements.csv) · [HBA audit](data/hba.csv) · [Exploratory nitrile context](data/context.csv). The 1,000-parent context includes the 50 and is not independent validation. The nine-task mean retains impossible decrements for all methods.
- The full-panel input failures involve CHEMBL308212 (P) and CHEMBL37731 (I) in this LibINVENT setup. Six failed prior jobs each cover nine tasks; 54 RL jobs each cover one. No alternative inputs or retries were substituted. The original complete-run check remains false. Earlier completed-only summaries are not the five-setting comparison shown here.
- Scaffold-tuner v2.1.2 used one deterministic run. Other settings used seeds 1042–1044. CReM used radius 2, max_size 4, inc 5; RL used 32 steps. RL generated separately per request; the others reused parent pools. Output counts do not match compute, unique structures, or elapsed time. Core containment does not imply identical Murcko scaffolds.
- Average seeds within each parent and task, then weight tasks and parents equally. Intervals resample paired parents 20,000 times (seed 20261222; percentile limits; ST minus comparator in percentage points). They condition on the observed seeds, without multiplicity adjustment. The common subset, 100-output focus and sensitivity analyses are exploratory; inspect all cutoffs. No activity or docking benefit was tested.

### Reproduce the figures

Use [GitHub Actions or Python 3.12](../README.md#reproduce-the-three-main-figures-and-two-si-figures). The [manual workflow](../.github/workflows/figures.yml) and the notebook call the same plotting code. From the repository root, `python publication/figures.py` writes just five files to `publication/artwork/`: **Fig1.tif, Fig2.tif, Fig3.tif, FigS1.tif, FigS2.tif**. The GitHub artifact is retained for up to 30 days; the script and inputs remain in the repository.

Source: [evaluation rows](data/per_parent_task.csv), [input audit](data/input_errors.csv) and [parent structures](../data/comparison_panel.csv). Input checksums are verified before plotting. The program draws directly at 174 mm width and 1,200 dpi, checks each losslessly compressed 8-bit RGB TIFF, and keeps captions in the manuscript. No existing plots, Word files, generation logs or new sampling are needed.

| Figure | Parents | What is plotted |
|---|---:|---|
| 1 | 48 | Mean success and strict success at K = 10, 100, 500 and 1,000. “All” uses the complete output, not a common budget. |
| 2 | 48 | Nine requests at the first 100 outputs. The preview above uses the same values in a different layout. |
| 3 | 1 | CHEMBL14562 and five top-ranked HBD +1, HBA 0 matches. The parent was selected using Scaffold-tuner results. Other settings use seed 1042. |
| S1 | 50 | Four fixed output limits, including both failed inputs as non-successes. |
| S2 | 48 | Similarity of top-ranked matches from successful runs. Gaussian density with reflection at 0 and 1, bandwidth 0.04; black ticks show medians. |

For S2, a parent can contribute once per request for Scaffold-tuner and up to three times for the other settings. The curves describe selected hits, not success rates or independent replicates.

<details>
<summary>Archived PNG layouts (optional)</summary>

`python publication/figures.py --png` reproduces the five pre-typesetting PNGs in `publication/figures/`. The print set uses the same values, with lowercase panel letters, revised contrast and type sizes.

`python publication/figures.py --earlier` writes four files to `publication/figures_earlier/`: two Scaffold-tuner edits (1), common-panel curves (2), the task heatmap (3) and full-panel curves (S1). It does not replace the current figures.

</details>

### Review notebook

With the same environment, install `jupyterlab` and open [analysis.ipynb](analysis.ipynb) in this directory. Run all cells to rebuild the five figures, this page from [guide.md](guide.md), the preview, [budget.csv](budget.csv) and [paired.csv](paired.csv). Only the summary table is displayed. To inspect Table 4, evaluate `report.table4()` in the same kernel. It uses [hba.csv](data/hba.csv); parent counts can overlap between rows.

The [generation pipeline](../REPRODUCE.md) is separate. The frozen results do not include model weights or raw generator logs.

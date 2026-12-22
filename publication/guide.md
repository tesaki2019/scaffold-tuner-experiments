# Descriptor editing benchmark

Four approaches, five settings, nine requests. **Success** means at least one candidate met the requested count changes. **Strict** additionally fixes the other monitored counts (HBD, HBA, rotatable bonds, aromatic rings and heteroatoms). Each Strict column refers to the immediately preceding condition. Values are percentages, not fractions of individual candidates.

{{TABLE}}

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

### Reproduce the report

Open [analysis.ipynb](analysis.ipynb) in GitHub for the rendered results. To rerun, use Python 3.12 and install `python -m pip install -r requirements.txt` in this directory; open the notebook in Jupyter and run all cells. This rebuilds the table, figure and two CSVs from frozen evaluations, not molecular generation or input-error diagnosis. [Helper code](report.py) checks the source digest and panel integrity. [Report template](guide.md) contains fixed interpretation for this snapshot only. For generation and diagnostics, see the repository's [comparison scripts](../comparison/). The snapshot does not include models, reference databases or raw candidate streams.

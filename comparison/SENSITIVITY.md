# Post hoc diagnostics for descriptor editing

These analyses supplement the original all-parent comparison; they do not replace it or revise any generation settings. No model is refit. Results must not be used to select settings for the same test set.

## Run

Use the validation environment (RDKit 2025.09.4, Scaffold-tuner 2.1.2) at the repository root, with the previous fair_report.py, full_panel review manifest, per_parent_task.csv, frozen data, generation manifests, runs.csv files, failed-job logs, st_50/candidates.csv and validation_results/full intact.

```bash
python comparison/test_sensitivity.py
python comparison/sensitivity.py --replay
```

Omit --replay to skip the optional **Scaffold-tuner-only** regeneration and tier check. The saved candidates remain the input for scoring. No CReM, MMPA or LibInvent runs are started. The original status files are not modified. Stop if an audit fails; do not interpret stale output.

To inspect already exported tables, open 05_sensitivity.ipynb. To share that view, publish the five files in comparison_results/sensitivity after review. Rerunning the audit from scratch additionally requires the local evidence described above; do not upload private raw logs.

## Tables and figure

- **decrements.csv**: for each decrement, report all parents and the subset with the corresponding starting count at least one. This removes only arithmetically impossible requests. It does not establish feasibility. Both the original full panel and the intersection across all methods, modes, seeds and tasks are given. Confirmed input failures remain non-successes in the full panel. All seeds are weighted equally within parent, never pooled as extra independent molecules.
- **budget.csv** and **coverage.png**: per-task fractions and full-panel nine-task means. Prefix uses the first K emitted rows in native order, including invalid or duplicate rows. Random uses the expected fraction with at least one hit when sampling without replacement from the final N unique, valid, core-containing non-parent candidates. With H hits and m=min(K,N), this is 1 - choose(N-H,m)/choose(N,m), zero for an empty pool. This is not a simulation of early stopping or an equal-time comparison. In particular, the final RL pool includes later learning steps. Both criteria are reported for requested (success) and requested plus all remaining monitored deltas fixed at zero (strict).
- **hba.csv**: one record per panel parent. HBA sites are matched on the intact parent using RDKit HAcceptorSmarts and checked against NumHAcceptors. outside_core counts matches outside the parent Murcko atom set, not the difference between two standalone descriptor values. Each HBA -1 hit is rescored with the common evaluator. changed_* counts can overlap; only_* counts exactly one other changed descriptor. HA means heteroatom count, not heavy atom count. min_other_changed counts descriptors, not change magnitude; blank means no hit. Tier labels (if replayed) describe first retained records, not a causal ablation.
- **context.csv**: the broader 1,000-parent ST validation, stratified by membership in the 50 and an exploratory carbon-bound nitrile pattern [#6]-[C]#[N]. This is a retrospective association. The larger set contains the 50, uses the original validation protocol (including stereochemistry), and is not independent replication. It is not used to change the comparison panel.

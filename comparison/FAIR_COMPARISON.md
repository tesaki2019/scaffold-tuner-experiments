# Descriptor editing: post hoc comparison

Run from the repository root with the existing validation environment (Python 3.11, pandas). This is an **additional analysis**, not a replacement for the original completion checks. Do not rerun generation for this step.

```bash
python comparison/test_fair_report.py
python comparison/fair_report.py
```

Requires the original full_panel per_parent_task.csv and review_manifest.json, frozen comparison_panel.csv, 13 run manifests and runs.csv files, and local console.log and inputs.smi for failed jobs. It checks saved table, manifest and run-table hashes, not molecular structures or model weights. An unverified runtime error, missing job or inconsistent grid blocks the report. Do not use older output after a failed audit. Never publish raw logs with local paths. The existing publication status is not overridden.

## Interpretation

- Full panel: fraction of requests yielding at least one core-containing candidate with every requested descriptor delta exactly matched. A verified input error or unsupported request yields no deliverable, not a demonstrated chemical failure. Report these rates separately. In the frozen runner a single unrecognized token can abort an entire set of inputs, including potentially encodable alternatives. Do not generalize to all models or to every edit site.
- Common panel: descriptive sensitivity analysis restricted to parents completed by every method, task and repeat, including prior-only. The intersection is derived from status, never from success. It is not an independent test. No filtering of individual inputs, retraining, budget redistribution or rescue runs.
- Strict success additionally holds unspecified HBA, HBD, aromatic ring count, rotatable bond count and **heteroatom count** fixed. Core retention means substructure containment, not exact scaffold identity. Similarity is conditional on a hit. Retention pools valid emitted rows including duplicates. Mean unique and emitted counts include zero-output failures.
- Each task averages equally over parents and scheduled seeds, not best-of-seeds. The notebook averages the nine tasks equally. Seeds are not independent parents. Prior-only is an ablation. The primary comparison uses Scaffold-tuner, single-cut MMPA, tuned CReM and LibInvent + RL.
- Prefix metrics consider at most the first 1,000 reported rows, including invalids and duplicates, in native output order. They do not equalize generation effort, internal scoring, or wall time. RL uses task-specific rewards; other runs reuse a parent pool. Job seconds are summed recorded generator durations, not wall time or training/database cost.

## Sharing

Review comparison_results/fair_review/ before publishing. by_task.csv contains both panels; costs.csv counts each generation job once; input_errors.csv records failed jobs (prior: one job covers nine tasks; RL: one per task). containing_literal is a string count across inputs, not a tokenizer test. source.sha256 identifies the evaluated table. The notebook reads the exported tables without the local logs. Rechecking raw evidence requires the local files. For a complete reproducibility release, separately archive the exact executed runner, configuration locks, software versions and evaluated data. This add-on does not modify the original notebook or its error-free-only tables.

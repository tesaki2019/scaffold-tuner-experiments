# Validation status

## Executed in the Linux authoring environment

- Original supplied Scaffold-tuner v2.1.2 internal validation: 1,000-parent measured result files retained unchanged from the previous package; the notebook now has a concise, checksum-verified review mode.
- Fixed 50-parent panel: deterministic fixed selection; no parent with specified atom/bond stereo. LibInvent input audit: 50/50 valid by RDKit, 682 distinct per-parent scaffold inputs (5–30 per parent); no real model acceptance implied.
- Scaffold-tuner: 50/50 parent jobs completed, 13,199 reported candidates. Same supplied v2.1.2 library source, RDKit 2025.09.4.
- MMPA: 90,983 distinct reference molecules, 0 holdout connectivity overlap, 48,837 distinct matched constants, 484,784 directed context rules. Three independent seeded candidate orders, all 150 parent jobs completed. 42,557 reported candidates per seed; 127,671 across three seeds (counts are not distinct across seeds). Database/rule mining took 204.85 seconds on this machine, with four workers. Rule application and common RDKit re-evaluation completed. This is a custom single-cut implementation, not the mmpdb CLI.
- Both donor hypotheses reachable: Scaffold-tuner 50/50; MMPA 33/50, 32/50 and 33/50 across three seeds. The HBD +1 / HBA 0 coverage difference was +34.7 percentage points, paired parent-bootstrap 95% interval [22.0, 47.3] points; descriptive for this restricted panel and configured baseline only. Strict coverage is not uniformly better: AR +1 24% vs 54%; HBD +1 / HBA 0 18% vs 24%.
- All 14 local tests passed in the revised package. The tests exercise shared filtering, stereo-only duplicates, budget calculations, MMPA cut/join round trips, all 50 LibInvent inputs, TOML and the local external reward contract. These are not CReM/REINVENT integration tests.
- Saved comparison CSVs and candidate logs are checked by SHA-256. Figures were generated from the actual evaluated results.

## Not executed or unresolved

- CReM and REINVENT4 are not installed in this authoring runtime. Attempts to obtain packages failed because network access was unavailable. The official LibInvent prior was not downloaded or loaded. CReM API and REINVENT configuration were reviewed against upstream documentation, but the adapters, preflights, model output acceptance, RL reward agreement and all model training runs remain unverified. The notebook is an execution workflow, not proof these adapters will run without further adjustment. A successful real preflight is mandatory.
- Evaluation is connectivity-only and restricted to 50 parents; not scaffold-disjoint or externally independent. Methods have distinct size, site and emission constraints. The MMPA variable limit of eight heavy atoms can exclude larger substituents (including indole as a whole substituent). Reported candidate row budgets are not equal-compute budgets. MMPA is capped; no exhaustive all-chemistry coverage is claimed.
- Exact ChEMBL release/extraction date and redistribution terms need confirmation. No docking or experimental activity evaluation. No macOS run of the new comparison notebook, actual GitHub push, or real external-model run has been performed here.

See `comparison_results/full_panel/publication_status.json` for machine-readable status and `run_status.csv` for individual runs.

## Updated parameter selection protocol

CReM is a primary comparison after development-only tuning; the 27 settings (radius 1/2/3, max_size 4/8/12, increment limits ±2/5/10) use 50 development parents and three seeds. Development and final panels are disjoint by identity and Murcko scaffold. The selection hierarchy is mean target coverage, strict coverage, conditional top-1 similarity, then runtime. The final panel uses the single selected setting with three seeds. RL uses a small development pilot (first five development parents, all nine tasks, seed 1042, steps 16/32/64, nominal budget 1,000; all other hyperparameters fixed), then fresh agents on final parents using selected steps and three seeds. Prior-only remains supplementary. Both selections are recorded in JSON with data and result hashes and are mandatory for final external runs. Neither external search nor real external generation has been executed in the authoring runtime. The 13-run final schedule is incomplete (four existing ST/MMPA runs, nine missing external runs).

The revised package retains the earlier measured ST/MMPA tables and figures without re-evaluating their candidate logs; only the expected-run schedule and status were updated. A full re-aggregation was attempted but did not finish within the authoring execution limit.

## Concise presentation update

All 16 local tests passed, including two new presentation tests (duplicate plot removal and local logging with error propagation). All three active notebooks were executed in review mode using the supplied v2.1.2 source and RDKit 2025.09.4 on Linux. The validation notebook was additionally executed and reviewed on three parents in a separate smoke directory; full measured files were not recalculated or changed. Four SI PNGs were byte-identical to the main PNGs and were removed; the comparison review manifest was updated only to remove their entries. No evaluation conditions, measured CSVs, candidate logs, or model parameters were changed. The CReM and LibInvent integration, tuning and final results are still untested in the actual external environments. Restart CSV/JSON fragments and console progress logs are local; one compressed audit table is written after completed CReM tuning. Missing external results are visibly labeled in both relevant notebooks.

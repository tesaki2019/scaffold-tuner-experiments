# Descriptor-constrained molecular editing: comparison protocol

## Purpose and evaluation population

The question is whether a small, deterministic local editing pool can translate descriptor hypotheses into explicit molecules with limited collateral changes, not whether it is the best general-purpose generator. The 1,000-parent internal validation includes both panels. For computationally feasible external comparisons, use the first 50 parents without specified atom or bond stereo in the frozen 1,000-parent sequence; the rule is independent of observed generation results. Do not generalize this connectivity-level panel to chiral chemistry or independent sources. The parent IDs and SMILES are published in `data/comparison_panel.csv`. The source CSV was first committed on September 11, 2026 (b26ef2a). The exact retrieval date and release are unverified; see [data provenance](README.md#chembl-data-provenance).

## Methods

- Scaffold-tuner 2.1.2: all three tiers, full raw candidate enumeration, one generation per parent, post-filter every request. The generator's attempted edits and reported unique rows are different counts.
- Single-cut MMPA: a small transparent implementation using RDKit rdMMPA, not the mmpdb executable. Mine observed pairs sharing exactly the same constant; single acyclic heavy single-bond cut, constant >=8 heavy atoms and >= variable, variable <=8 heavy atoms, support >=1 distinct constant. Include H as a variable if the capped constant occurs in the reference. Apply transformations at matching radius-2 context on the parent (one cut or one H substitution); keep the parent Murcko core. Exclude all 1,000 holdout molecular identities from reference before mining. Uniform shuffle of distinct (constant, replacement) options, up to 1,000 attempted edits per seed (1042, 1043, 1044). Generation invalidity is counted. A restricted context index is built only for panel environments, but all reference molecules are scanned. This is a specific MMPA baseline, not an evaluation of all MMPA implementations.

- CReM: protect parent Murcko heavy atoms; allow hydrogen replacement. Use a reference excluding the 1,000 holdout identities.
- LibINVENT: use the same local single-attachment inputs for prior sampling and task-specific RL. Pretraining overlap cannot be ruled out.

RL reward: exp(-sum(abs(delta_requested - requested)) - 0.1*sum(abs(delta_unrequested))). Invalid, unchanged, or core-losing structures receive zero. Final target success does not depend on this reward. Use a fixed reward and no tuning on the 50 test structures. The two-step integration preflight is on a separate example. The preflight is not an assessment of training convergence. The score trajectory and per-step logs must be inspected after real RL runs; if learning is inadequate, tune only on separate development molecules and document a new protocol before rerunning the test panel.

## Common evaluation

Use RDKit 2025.09.4. Parse each reported structure; reject invalid, disconnected, dummy-containing, parent-core-losing structures, unchanged parent and repeated connectivity. Stereo is deliberately ignored for this restricted panel; newly created stereocenters are not assessed. The exact Murcko match is a separate metric. Request success means exactly matching all specified integer deltas. Strict success additionally fixes the other monitored counts (five total: HBA, HBD, AR, RotB, HA=heteroatom count). No claim that all chemical properties are held fixed. The seven original tasks plus both HBD/HBA joint requests are evaluated. AR -1 is not evaluated because aromatic parent rings are protected.

Report coverage over **all** panel parents, applicable subset sensitivity, number of unique valid candidates, retention and exact Murcko equality, number of hits, collateral count changes, similarity to the parent (Morgan radius 2, 2048 bits, connectivity), top-ten mean pairwise 1-Tanimoto diversity, QED and SA of the top ranked product as descriptive metrics. The common ranking minimizes unrequested absolute count change then maximizes parent similarity; remaining ties use SMILES. Success-conditioned measures and common-success paired measures are separately identified. Pair the two donor hypotheses on the same parent/seed. Report mean over three seeds and paired bootstrap intervals across parents (2,000 resamples in the original generation report; do not treat seed replicates as independent parents). The [frozen publication report](publication/report.py) uses 20,000 parent resamples (seed 20261222) for the paired intervals in Table 3.

Candidate budget: show success at first 10/100/500/1000 **reported emitted rows** and first-K valid unique rows; compare with random-order sampling probability conditional on each generated set. Also report all emitted set coverage. CReM and MMPA are capped; full-set coverage is not exhaustive chemical-space coverage. REINVENT may perform internal deduplication or batch per input, and Scaffold-tuner emits already validated unique candidates. These are reported-output budgets, not equal numbers of attempted graph edits, model draws, scoring calls or equal CPU/GPU cost. Record actual emitted counts, wall time and known attempt counts; DB build and model installation are separate costs. Blind generation is reused across tasks; RL is task-specific. Do not multiply blind run time by nine when comparing the whole workload.

## Original completion criterion (not met)

Seven runs completed; the other six had input errors. The [post hoc analysis](publication/README.md) retains this status and reports both denominators.

All final runs must complete with verified manifests and development selections. Review RL learning curves, resource versions and actual budgets. Confirm ChEMBL provenance and redistribution rights before publication.


## Updated parameter selection protocol

CReM is a primary comparison after development-only tuning; the 27 settings (radius 1/2/3, max_size 4/8/12, increment limits ±2/5/10) use 50 development parents and three seeds. Development and final panels are disjoint by identity and Murcko scaffold. The selection hierarchy is mean target coverage, strict coverage, conditional top-1 similarity, then runtime. The final panel uses the single selected setting with three seeds. RL uses a small development pilot (first five development parents, all nine tasks, seed 1042, steps 16/32/64, nominal budget 1,000; all other hyperparameters fixed), then fresh agents on final parents using selected steps and three seeds. Prior-only remains supplementary. Both selections are recorded in JSON with data and result hashes and are mandatory for final external runs.

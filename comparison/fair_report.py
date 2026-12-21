"""Post hoc, generation-free audit of the fixed 50-parent comparison."""
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TASKS = ['HBD +1', 'HBD -1', 'HBA +1', 'HBA -1', 'RotB +1', 'RotB -1',
         'AR +1', 'HBD +1, HBA 0', 'HBD +1, HBA +1']
METHODS = {'st': 'Scaffold-tuner', 'mmpa': 'MMPA (single-cut)',
           'crem_selected': 'CReM (tuned)', 'libinvent_rl': 'LibInvent + RL',
           'libinvent_prior': 'LibInvent prior only'}
FLAGS = ['success', 'strict_success', 'prefix_1000', 'strict_prefix_1000']
TOKEN = re.compile(r"""KeyError:\s*["']([^\s"']+) is not supported! Supported tokens are""")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def evidence(folder, row):
    """Only accept the recorded subprocess failure with matching input evidence."""
    log = folder / 'console.log'
    lines = log.read_text(errors='replace').strip().splitlines()
    errors = [line for line in lines if 'Error:' in line or 'CRITICAL:' in line]
    match = TOKEN.search(errors[-1]) if errors else None
    check(match and 'CalledProcessError' in row.error and row.emitted == 0
          and not (folder / 'done.json').exists(), f'Unresolved failure: {folder}')
    token = match.group(1)
    inputs = (folder / 'inputs.smi').read_text().splitlines()
    count = sum(token in s for s in inputs)
    check(count > 0, f'Inspect token and input: {folder}')
    return dict(token=token, inputs=len(inputs), containing_literal=count,
                console_sha256=digest(log))


def validate(frame, ids):
    keys = ['parent_id', 'task']
    check(not frame.duplicated(keys).any() and len(frame) == len(ids)*len(TASKS)
          and set(frame.parent_id) == ids and set(frame.task) == set(TASKS),
          'Incomplete or duplicate parent/task grid')
    check(frame.status.isin(['completed', 'error', 'unsupported']).all(), 'Unknown status')
    check(all(pd.api.types.is_bool_dtype(frame[c]) for c in FLAGS), 'Missing/nonboolean flags')
    check(not frame.loc[frame.status != 'completed', FLAGS].any().any(), 'Hit on failed row')
    for a, b in [('strict_success','success'), ('prefix_1000','success'),
                 ('strict_prefix_1000','strict_success'), ('strict_prefix_1000','prefix_1000')]:
        check(not (frame[a] & ~frame[b]).any(), 'Inconsistent success flags')


def audit(root, rows):
    panel = root / 'data/comparison_panel.csv'
    ids = set(pd.read_csv(panel).parent_id)
    check(len(ids) == 50 and len(rows) == 13*50*9, 'Expected 50 parents and 5850 rows')
    failures, costs = [], []
    review = json.loads((root / 'comparison_results/full_panel/review_manifest.json').read_text())
    for kind, method in METHODS.items():
        for seed in ([0] if kind == 'st' else [1042, 1043, 1044]):
            name = f'{kind}_50' + (f'_{seed}' if seed else '')
            folder = root / 'comparison_runs' / name
            key = f'comparison_runs/{name}/manifest.json'
            check(review.get(key) == digest(root / key), f'Changed manifest: {name}')
            meta = json.loads((folder / 'manifest.json').read_text())
            directed = kind == 'libinvent_rl'
            check(meta['method'] == method and meta['seed'] == seed and
                  meta['mode'] == ('directed' if directed else 'blind') and
                  meta['panel_sha256'] == digest(panel) and meta['n_parents'] == 50 and
                  meta['file_sha256']['runs.csv'] == digest(folder / 'runs.csv'), name)
            jobs = pd.read_csv(folder / 'runs.csv', keep_default_na=False)
            frame = rows[(rows.method == method) & (rows.seed == seed)]
            validate(frame, ids)
            keys = ['parent_id', 'task']
            expanded = jobs if directed else jobs.drop(columns='task').merge(
                pd.DataFrame({'task': TASKS}), how='cross')
            check(directed or jobs.task.eq('all').all(), name)
            check(len(expanded) == len(frame), name)
            joined = frame.merge(expanded, on=keys, validate='1:1', suffixes=('', '_job'))
            check(len(joined) == len(frame) and joined.status.eq(joined.status_job).all()
                  and joined.emitted.eq(joined.emitted_job).all(), f'Stale results: {name}')
            for job in jobs[jobs.status == 'error'].itertuples():
                check(kind.startswith('libinvent'), f'Unresolved error: {name}')
                index = TASKS.index(job.task) if directed else 0
                path = folder.parent / 'libinvent_jobs' / name / job.parent_id / str(index)
                failures.append(dict(run=name, parent_id=job.parent_id, task=job.task,
                                     **evidence(path, job)))
            costs.append(dict(run=name, jobs=len(jobs), failed_jobs=int(jobs.status.eq('error').sum()),
                              emitted=jobs.emitted.sum(), job_seconds=jobs.seconds.sum()))
    return pd.DataFrame(failures, columns=['run','parent_id','task','token','inputs',
                                         'containing_literal','console_sha256']), pd.DataFrame(costs)


def tables(rows):
    complete = rows.status.eq('completed').groupby(rows.parent_id).all()
    common = rows[rows.parent_id.isin(complete[complete].index)]
    check(not common.empty, 'No shared complete parents')
    result = []
    for label, panel in [('full', rows), ('common', common)]:
        for (method, task), g in panel.groupby(['method','task'], sort=False):
            valid = g.evaluated_emitted.sum() - g.invalid.sum()
            result.append(dict(panel=label, method=method, task=task, parents=g.parent_id.nunique(),
                               seeds=g.seed.nunique(), input_error_rate=g.status.eq('error').mean(),
                               unsupported_rate=g.status.eq('unsupported').mean(),
                               **g[FLAGS].mean().to_dict(), mean_unique=g.n_unique.mean(),
                               mean_emitted=g.emitted.mean(), top1_similarity=g.top1_similarity.mean(),
                               retained_among_valid=1-g.lost_core.sum()/valid if valid else None))
    return pd.DataFrame(result)


def main(root=ROOT):
    source = root / 'comparison_results/full_panel/per_parent_task.csv'
    manifest = json.loads((source.parent / 'review_manifest.json').read_text())
    check(manifest.get(source.relative_to(root).as_posix()) == digest(source), 'Changed source table')
    rows = pd.read_csv(source)
    failures, costs = audit(root, rows)
    summary = tables(rows)
    out = root / 'comparison_results/fair_review'
    out.mkdir(exist_ok=True)
    summary.to_csv(out / 'by_task.csv', index=False)
    failures.to_csv(out / 'input_errors.csv', index=False)
    costs.to_csv(out / 'costs.csv', index=False)
    (out / 'source.sha256').write_text(digest(source) + '  per_parent_task.csv\n')
    print(f'{len(failures)} verified input-error jobs. Original run status unchanged.')
    print(summary.groupby(['panel','parents','method'])[FLAGS].mean().round(4).to_string())
    print(out)


if __name__ == '__main__':
    main()

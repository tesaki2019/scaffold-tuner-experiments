"""Run or resume the comparison. Missing/failed external runs are never imputed."""
import argparse, os, traceback
from common import *
from report import report, plots
from mmpa import build_rules, run_mmpa
from crem_runner import build_database, run_crem, preflight
from optimization import load_selection
from libinvent_runner import local_scaffolds, run_libinvent, run_job


def complete(name):
    path=RUNS/name/'manifest.json'
    if not path.exists():return False
    meta=json.loads(path.read_text())
    if not all(sha(path.parent/k)==v for k,v in meta['file_sha256'].items()):raise RuntimeError(f'Corrupt run: {name}')
    return not (pd.read_csv(path.parent/'runs.csv').status=='error').any()


def finalize_report(out):
    """Hash the saved result files and their input manifests for review mode."""
    meta={str(p.relative_to(ROOT)):sha(p) for p in sorted(out.glob('*')) if p.is_file() and p.name!='review_manifest.json'}
    for name in json.loads((out/'publication_status.json').read_text())['expected_runs']:
        manifest=RUNS/name/'manifest.json'
        if manifest.is_file():meta[str(manifest.relative_to(ROOT))]=sha(manifest)
    for name in ('crem','rl'):
        for suffix in ('selected.json','grid.csv'):
            path=ROOT/'optimization_results'/f'{name}_{suffix}'
            if path.exists():meta[str(path.relative_to(ROOT))]=sha(path)
    (out/'review_manifest.json').write_text(json.dumps(meta,indent=2)+'\n')


def review_saved(n=50):
    p=parents(n);out=RESULTS/('full_panel' if n==50 else f'smoke_{n}')
    for k,h in json.loads((out/'review_manifest.json').read_text()).items():assert sha(ROOT/k)==h,f'Saved result changed: {k}'
    status=pd.read_csv(out/'run_status.csv')
    for name in status.loc[status.status=='completed','run']:assert complete(name)
    return pd.read_csv(out/'per_parent_task.csv'),pd.read_csv(out/'method_summary.csv'),status,out


def run_all(n=50,workers=2,external=True):
    p=parents(n); failures={}
    if not complete(f'st_{n}'):run_scaffold_tuner(p)
    missing=[s for s in SEEDS if not complete(f'mmpa_{n}_{s}')]
    if missing:
        cache=build_rules(p,workers)
        for s in missing:run_mmpa(p,s,cache=cache)
    if external:
        try:
            selection=load_selection('crem')
            missing=[s for s in SEEDS if not complete(f'crem_selected_{n}_{s}')]
            if missing:
                preflight(); db,meta=build_database(workers)
                assert meta['db_sha256']==selection['extra']['db_sha256']
                for s in missing:run_crem(p,db,meta,s,**selection['selected'])
            for s in SEEDS:
                m=json.loads((RUNS/f'crem_selected_{n}_{s}'/'manifest.json').read_text())
                q=selection['selected']; assert all(m['settings'][k]==v for k,v in dict(radius=q['radius'],max_size=q['max_size'],max_inc=q['inc'],min_inc=-q['inc']).items())
                assert m['resource']['db_sha256']==selection['extra']['db_sha256']
        except Exception as e:
            failures['CReM']=f'{type(e).__name__}: {e}';print(failures['CReM'])
        try:
            exe=os.environ.get('ST_REINVENT_BIN',''); prior=os.environ.get('ST_LIBINVENT_PRIOR',str(ROOT/'resources/libinvent.prior'))
            device=os.environ.get('ST_REINVENT_DEVICE','cpu')
            selection=load_selection('rl')
            assert sha(prior)==selection['extra']['prior_sha256'] and device==selection['extra']['device']
            schedule=[(m,s) for m in ('prior','rl') for s in SEEDS]
            missing=[(m,s) for m,s in schedule if not complete(f'libinvent_{m}_{n}_{s}')]
            if missing:
                assert exe and Path(exe).is_file() and Path(prior).is_file(), 'Set ST_REINVENT_BIN and download the official prior; see README.'
                # Tiny real-model integration preflight on a non-panel example, not a performance test.
                example='CCc1ccccc1';inputs=local_scaffolds(example)
                for m in ('prior','rl'):
                    run_job(Path(exe).resolve(),Path(prior).resolve(),RUNS/'libinvent_jobs'/'preflight'/m,
                            example,inputs[:1],1042,device,m,{'HBD':1} if m=='rl' else None,steps=2,budget=16)
                for m,s in missing:run_libinvent(p,exe,prior,s,device,m,steps=selection['selected']['steps'])
        except Exception as e:
            failures['LibInvent']=f'{type(e).__name__}: {e}';print(failures['LibInvent'])
    else:failures['external']='External generation was disabled; existing verified runs only.'
    rows,agg,status,out=report(p);plots(agg,out)
    (out/'execution_notes.json').write_text(json.dumps(failures,indent=2)+'\n')
    finalize_report(out)
    print(status.to_string(index=False));print('Results:',out)
    return rows,agg,status,out

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--n',type=int,default=50);a.add_argument('--workers',type=int,default=2);a.add_argument('--local-only',action='store_true');a.add_argument('--require-complete',action='store_true');args=a.parse_args()
    from presentation import run_logged, completion
    _,_,status,out=run_logged('comparison',run_all,args.n,args.workers,not args.local_only)
    state=json.loads((out/'publication_status.json').read_text())
    print(completion(status,len(state['expected_runs'])))
    if not state['publication_ready_comparison_runs']:
        print('INCOMPLETE: see run_status.csv and execution_notes.json in',out)
        if args.require_complete:sys.exit(2)
    else:print('Results:',out)

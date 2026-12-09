"""REINVENT4 LibInvent prior + fresh task-directed DAP RL jobs (v4.9).

Uses one-attachment local scaffold inputs, preserving the rest of the parent.
The upstream binary and prior must be installed separately; preflight required.
"""
import os, shlex, shutil, subprocess, tomllib
from common import *
from mmpa import h_sites, join
from rdkit.Chem import rdMMPA
from libinvent_reward import make_reward

PRIOR_URL=os.environ.get('ST_LIBINVENT_URL','https://zenodo.org/records/20701824/files/libinvent.prior?download=1')


def local_scaffolds(smi):
    p=mol(smi);core,_=scaffold(p);pc=connectivity(p)
    result=set(h_sites(p))
    bonds=[b.GetIdx() for b in p.GetBonds() if not b.IsInRing() and b.GetBondType()==Chem.BondType.SINGLE]
    if bonds:
        for _,chains in rdMMPA.FragmentMol(p,bonds,minCuts=1,maxCuts=1,resultsAsMols=False):
            parts=chains.split('.')
            if len(parts)!=2:continue
            for c,v in (parts,parts[::-1]):
                cm=Chem.MolFromSmiles(c)
                if cm is None or not cm.HasSubstructMatch(core):continue
                rebuilt=mol(join(c,v))
                if rebuilt is not None and connectivity(rebuilt)==pc:result.add(c)
    # No arbitrary <=4-site limit: each input has exactly one attachment.
    result=sorted(s.replace('[*:1]','[*:0]') for s in result)
    for s in result:
        m=Chem.MolFromSmiles(s)
        assert m is not None and sum(a.GetAtomicNum()==0 for a in m.GetAtoms())==1 and m.HasSubstructMatch(core)
    return result


def q(x):return json.dumps(str(x))


def sampling_config(prior,n,device):
    return f'''run_type = "sampling"
device = {q(device)}
[parameters]
model_file = {q(prior)}
smiles_file = "inputs.smi"
output_file = "sampling.csv"
num_smiles = {n}
unique_molecules = false
randomize_smiles = true
'''


def rl_config(prior,n_sites,device,steps=32,budget=1000):
    # A fixed nominal batch per step avoids tiny RL updates. REINVENT may
    # batch per input: record actual emitted rows and nominal settings;
    # do not claim equality of raw model draws or scoring calls.
    batch=max(2,math.ceil(budget/steps))
    args='-u '+shlex.quote(str(Path(__file__).with_name('libinvent_reward.py').resolve()))+' reward.json'
    return f'''run_type = "staged_learning"
device = {q(device)}
tb_logdir = "tb"
json_out_config = "resolved.json"
[parameters]
prior_file = {q(prior)}
agent_file = {q(prior)}
smiles_file = "inputs.smi"
summary_csv_prefix = "rl"
batch_size = {batch}
randomize_smiles = true
use_checkpoint = false
[learning_strategy]
type = "dap"
sigma = 128
rate = 0.0001
[[stage]]
chkpt_file = "agent.chkpt"
termination = "simple"
max_score = 1.0
min_steps = {steps - 1}
max_steps = {steps}
[stage.scoring]
type = "geometric_mean"
[[stage.scoring.component]]
[stage.scoring.component.ExternalProcess]
[[stage.scoring.component.ExternalProcess.endpoint]]
name = "Descriptor reward"
weight = 1.0
params.executable = {q(sys.executable)}
params.args = {q(args)}
params.property = "predictions"
'''


def run_command(exe,folder,config,seed):
    (folder/'config.toml').write_text(config)
    tomllib.loads(config)
    env=os.environ.copy();env.pop('PYTHONPATH',None);env.pop('PYTHONHOME',None)
    with (folder/'console.log').open('w') as f:
        subprocess.run([str(exe),'-s',str(seed),'-l','reinvent.log','config.toml'],cwd=folder,env=env,stdout=f,stderr=subprocess.STDOUT,check=True)


def read_csv(folder,mode):
    paths=[folder/'sampling.csv'] if mode=='prior' else sorted(folder.glob('rl*.csv'))
    if len(paths)!=1 or not paths[0].exists():raise RuntimeError(f'Expected one {mode} CSV in {folder}')
    df=pd.read_csv(paths[0],keep_default_na=False)
    cols={c.strip().lower().replace(' ','_'):c for c in df.columns}
    if 'smiles' not in cols:raise RuntimeError(f'No SMILES column: {list(df.columns)}')
    if mode=='rl':
        if 'total_score' not in cols and 'score' in cols:
            cols['total_score'] = cols['score']
        if 'step' not in cols or 'total_score' not in cols:raise RuntimeError(f'No RL step or score column: {list(df.columns)}')
        df=df.sort_values(cols['step'],kind='stable')
    return df,cols


def run_job(exe,prior,folder,smi,inputs,seed,device,mode,request=None,steps=32,budget=1000):
    folder.mkdir(parents=True,exist_ok=True)
    config=sampling_config(prior,math.ceil(budget/len(inputs)),device) if mode=='prior' else rl_config(prior,len(inputs),device,steps,budget)
    fingerprint=dict(config=config,inputs=inputs,seed=seed,parent=smi,request=request,prior_sha256=sha(prior))
    marker=folder/'done.json'
    if marker.exists():
        meta=json.loads(marker.read_text());assert meta['fingerprint']==fingerprint,'Job configuration changed; use new output directory'
        df,cols=read_csv(folder,mode);assert meta['csv_sha256']==sha(folder/meta['csv_name'])
        return df[cols['smiles']].tolist(),meta['seconds']
    # Avoid accidentally evaluating stale outputs after failed jobs.
    for path in folder.glob('rl*.csv'):path.unlink()
    (folder/'sampling.csv').unlink(missing_ok=True)
    (folder/'agent.chkpt').unlink(missing_ok=True)
    (folder/'inputs.smi').write_text('\n'.join(inputs)+'\n')
    if mode=='rl':(folder/'reward.json').write_text(json.dumps({'parent':smi,'request':request}))
    start=perf_counter();run_command(exe,folder,config,seed);seconds=perf_counter()-start
    df,cols=read_csv(folder,mode)
    if len(df)==0:raise RuntimeError('Empty generator CSV')
    if mode=='rl':
        step=pd.to_numeric(df[cols['step']],errors='raise')
        if step.nunique()!=steps:raise RuntimeError(f'Expected {steps} RL steps, observed {step.nunique()}')
        # Check reported reward against exact independent RDKit oracle. No DF used.
        score=make_reward(smi,request)
        observed=pd.to_numeric(df[cols['total_score']],errors='raise').to_numpy()
        expected=np.array([score(s) for s in df[cols['smiles']]])
        state = pd.to_numeric(df['SMILES_state'], errors='raise').to_numpy()
        if not np.isin(state, [0, 1, 2]).all():
            raise RuntimeError('Unknown REINVENT SMILES state')

        valid = np.isin(state, [1, 2])

        raw_score = pd.to_numeric(
            df['Descriptor reward (raw)'], errors='coerce'
        ).to_numpy()

        if not np.allclose(
            raw_score[valid], expected[valid],
            atol=1e-3, rtol=1e-4
        ):
            raise RuntimeError('Raw RL reward and independent oracle disagree')

        # REINVENT masks invalid and batch-duplicate molecules.
        expected_total = np.where(state == 1, expected, 0.0)

        if not np.allclose(
            observed, expected_total,
            atol=1e-3, rtol=1e-4
        ):
            raise RuntimeError('Masked RL score and independent oracle disagree')
        if not (folder/'agent.chkpt').is_file():raise RuntimeError('RL checkpoint missing')
    csv_path=folder/'sampling.csv' if mode=='prior' else next(folder.glob('rl*.csv'))
    meta=dict(fingerprint=fingerprint,seconds=seconds,csv_name=csv_path.name,csv_sha256=sha(csv_path),
              checkpoint_sha256=sha(folder/'agent.chkpt') if mode=='rl' else None)
    marker.write_text(json.dumps(meta,indent=2)+'\n')
    # Keep configs and CSVs; avoid filling storage with thousands of agent copies.
    if mode=='rl':(folder/'agent.chkpt').unlink()
    return df[cols['smiles']].tolist(),seconds


def run_libinvent(p,exe,prior,seed=1042,device='cpu',mode='rl',steps=32,budget=1000):
    exe=Path(exe).expanduser().resolve();prior=Path(prior).expanduser().resolve()
    assert exe.is_file() and prior.is_file(), 'Install REINVENT4 and download official LibInvent prior first'
    # CLI check and separate environment version verification.
    rpython=exe.parent/'python';assert rpython.is_file()
    version_info=json.loads(subprocess.check_output([str(rpython),'-c','import json,rdkit,torch,importlib.metadata as m; print(json.dumps(dict(reinvent=m.version("reinvent"),rdkit=rdkit.__version__,torch=torch.__version__)))'],text=True))
    assert version_info['reinvent'].split('.')[:2]==['4','9'],version_info
    settings=dict(mode=mode,device=device,steps=steps,budget_nominal=budget,seed=seed,sigma=128,rate=0.0001,
                  batch_size=max(2,math.ceil(budget/steps)),reward='exp(-target L1 error - 0.1*collateral L1); invalid, unchanged, core loss = 0',
                  input='all distinct one-attachment local scaffolds',version=version_info)
    name=f'libinvent_{mode}_{len(p)}_{seed}';rr=[];cc=[];curves=[]
    for pid,smi in p.itertuples(index=False,name=None):
        inputs=local_scaffolds(smi)
        for j,(task,req) in enumerate(TASKS.items() if mode=='rl' else [('all',None)]):
            folder=RUNS/'libinvent_jobs'/name/pid/str(j)
            start=perf_counter();status='completed';err='';raw=[]
            try:
                if not inputs:status='unsupported';elapsed=0.
                else:
                    raw,elapsed=run_job(exe,prior,folder,smi,inputs,seed,device,mode,req,steps,budget)
                    if mode=='rl':
                        df,cols=read_csv(folder,mode)
                        for step,block in df.groupby(cols['step']):
                            scores=pd.to_numeric(block[cols['total_score']],errors='raise')
                            curves.append((pid,task,step,len(block),scores.mean(),scores.max()))
            except Exception as e:
                status='error';err=f'{type(e).__name__}: {e}';elapsed=perf_counter()-start
                print(f'{pid} {task}: {err}',flush=True)
            rr.append((pid,task,status,elapsed,len(raw),'',err));cc.extend((pid,task,s) for s in raw)
        print(f'{name}: {pid} ({len(inputs)} local scaffold inputs)',flush=True)
    if mode=='rl':
        out=RUNS/name;out.mkdir(parents=True,exist_ok=True)
        pd.DataFrame(curves,columns=['parent_id','task','step','reported_rows','mean_score','max_score']).to_csv(out/'learning_curves.csv',index=False)
    return write_run(name,'LibInvent + RL' if mode=='rl' else 'LibInvent prior only','directed' if mode=='rl' else 'blind',seed,p,rr,cc,settings,
                     {'prior_url':PRIOR_URL,'prior_sha256':sha(prior),'version':version_info})

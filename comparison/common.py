"""Common, method-independent connectivity-level benchmark on a frozen panel."""
from pathlib import Path
import hashlib, json, math, random, sys
from time import perf_counter
from importlib.metadata import version
import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs, RDLogger, rdBase
from rdkit.Chem import Descriptors, Lipinski, QED, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
from rdkit.Contrib.SA_Score import sascorer

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data'
PANEL = DATA/'comparison_panel.csv'
HOLDOUT = DATA/'chembl_holdout_v2_1_2.csv'
SOURCE = DATA/'chembl_parent_candidates.csv'
RUNS = ROOT/'comparison_runs'
RESULTS = ROOT/'comparison_results'
KEYS = ('HBA','HBD','AR','RotB','HA')
FUNCTIONS = (Lipinski.NumHAcceptors, Lipinski.NumHDonors, Descriptors.NumAromaticRings,
             Descriptors.NumRotatableBonds, Descriptors.NumHeteroatoms)
TASKS = {'HBD +1': {'HBD':1}, 'HBD -1': {'HBD':-1}, 'HBA +1': {'HBA':1}, 'HBA -1': {'HBA':-1},
         'RotB +1': {'RotB':1}, 'RotB -1': {'RotB':-1}, 'AR +1': {'AR':1},
         'HBD +1, HBA 0': {'HBD':1,'HBA':0}, 'HBD +1, HBA +1': {'HBD':1,'HBA':1}}
BUDGETS = (10,100,500,1000)
SEEDS = (1042,1043,1044)
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2,fpSize=2048,includeChirality=False)
RDLogger.DisableLog('rdApp.error')


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()


def mol(s):
    m=Chem.MolFromSmiles(s) if isinstance(s,str) and s else None
    if m is None or not m.GetNumAtoms() or len(Chem.GetMolFrags(m))!=1 or any(a.GetAtomicNum()==0 for a in m.GetAtoms()): return None
    return m


def connectivity(m):
    # Keep isotopes; remove stereochemical information only.
    m=Chem.Mol(m)
    Chem.RemoveStereochemistry(m)
    for a in m.GetAtoms(): a.SetAtomMapNum(0)
    return Chem.MolToSmiles(m)


def specified_stereo(m):
    return any(a.GetChiralTag()!=Chem.ChiralType.CHI_UNSPECIFIED for a in m.GetAtoms()) or any(b.GetStereo() not in (Chem.BondStereo.STEREONONE,Chem.BondStereo.STEREOANY) for b in m.GetBonds())


def features(m): return dict(zip(KEYS,(fn(m) for fn in FUNCTIONS)))


def scaffold(m):
    m=Chem.Mol(m)
    for a in m.GetAtoms(): a.SetIntProp('bench_idx',a.GetIdx())
    core=MurckoScaffold.GetScaffoldForMol(m)
    ids={a.GetIntProp('bench_idx') for a in core.GetAtoms()}
    return core,ids


def prepare_panel():
    # Order was fixed in the previous seeded 1,000-parent selection. No outcome-based selection.
    hold=pd.read_csv(HOLDOUT)
    mask=[not specified_stereo(mol(s)) for s in hold.smiles]
    panel=hold.loc[mask,['parent_id','smiles']].head(50).reset_index(drop=True)
    assert len(panel)==50
    return panel


def parents(n=50):
    if rdBase.rdkitVersion!='2025.09.4': raise RuntimeError('Use RDKit 2025.09.4')
    p=pd.read_csv(PANEL)
    assert p.equals(prepare_panel()), 'Panel mismatch'
    assert 1<=n<=len(p)
    return p.iloc[:n]


def match(d,req,strict=False):
    return all(d[k]==v for k,v in ({k:req.get(k,0) for k in KEYS} if strict else req).items())


def prob(n,h,k):
    k=min(k,n)
    if not h or not k: return 0.
    if k>n-h:return 1.
    return 1-math.prod((n-h-i)/(n-i) for i in range(k))


def assess(smi,raw):
    p=mol(smi); core,_=scaffold(p); pc=connectivity(p); cs=connectivity(core)
    pv=features(p); pf=FP.GetFingerprint(p); seen={pc}; records=[]
    counts=dict(invalid=0,lost_core=0,duplicate_or_unchanged=0)
    for i,s in enumerate(raw,1):
        m=mol(s)
        if m is None: counts['invalid']+=1; continue
        if not m.HasSubstructMatch(core): counts['lost_core']+=1; continue
        c=connectivity(m)
        if c in seen: counts['duplicate_or_unchanged']+=1; continue
        seen.add(c)
        # Use the same connectivity representation and descriptor definitions for all methods.
        m=mol(c); f=features(m); fp=FP.GetFingerprint(m)
        records.append(dict(smiles=c,emit_index=i,d={k:f[k]-pv[k] for k in KEYS},fp=fp,
                            similarity=DataStructs.TanimotoSimilarity(pf,fp),
                            exact=connectivity(MurckoScaffold.GetScaffoldForMol(m))==cs))
    assert len(raw)==len(records)+sum(counts.values())
    return records,counts


def task_metrics(records,req):
    hits=[r for r in records if match(r['d'],req)]
    strict=[r for r in hits if match(r['d'],req,True)]
    def collateral(r):return sum(abs(v) for k,v in r['d'].items() if k not in req)
    # Common post-filter rank; not an early-search or runtime measure.
    ranked=sorted(hits,key=lambda r:(collateral(r),-r['similarity'],r['smiles']))
    top=ranked[:10]; best=top[0] if top else None
    diversity=[1-x for i,r in enumerate(top) for x in DataStructs.BulkTanimotoSimilarity(r['fp'],[q['fp'] for q in top[:i]])]
    bestmol=mol(best['smiles']) if best else None
    row=dict(n_hits=len(hits),n_strict=len(strict),success=bool(hits),strict_success=bool(strict),
             first_hit_emitted=min((r['emit_index'] for r in hits),default=None),
             top1_smiles=best['smiles'] if best else '',top1_similarity=best['similarity'] if best else None,
             top1_collateral=collateral(best) if best else None,
             top10_diversity=float(np.mean(diversity)) if diversity else None,
             top1_qed=QED.qed(bestmol) if best else None,top1_sa=sascorer.calculateScore(bestmol) if best else None)
    for k in BUDGETS:
        row[f'prefix_{k}']=any(r['emit_index']<=k for r in hits)
        row[f'unique_prefix_{k}']=any(match(r['d'],req) for r in records[:k])
        row[f'random_{k}']=prob(len(records),len(hits),k)
        row[f'strict_prefix_{k}']=any(r['emit_index']<=k for r in strict)
        row[f'strict_random_{k}']=prob(len(records),len(strict),k)
    return row


def write_run(name,method,mode,seed,p,run_rows,candidate_rows,settings,resource):
    folder=RUNS/name; folder.mkdir(parents=True,exist_ok=True)
    # Write manifest last. Interrupted runs are never silently considered complete.
    (folder/'manifest.json').unlink(missing_ok=True)
    pd.DataFrame(run_rows,columns=['parent_id','task','status','seconds','emitted','attempts','error']).to_csv(folder/'runs.csv',index=False)
    pd.DataFrame(candidate_rows,columns=['parent_id','task','generated_smiles']).to_csv(folder/'candidates.csv',index=False)
    meta=dict(method=method,mode=mode,seed=seed,panel_sha256=sha(PANEL),holdout_sha256=sha(HOLDOUT),
              file_sha256={k:sha(folder/k) for k in ('runs.csv','candidates.csv','learning_curves.csv') if (folder/k).is_file()},n_parents=len(p),rdkit=rdBase.rdkitVersion,python=sys.version.split()[0],settings=settings,resource=resource)
    (folder/'manifest.json').write_text(json.dumps(meta,indent=2)+'\n')
    return folder


def evaluate(folder,p):
    folder=Path(folder); meta=json.loads((folder/'manifest.json').read_text())
    assert meta['panel_sha256']==sha(PANEL) and meta['holdout_sha256']==sha(HOLDOUT) and meta['n_parents']==len(p)
    assert meta['rdkit']=='2025.09.4' # evaluator is fixed; external generator RDKit version separately recorded
    for k,h in meta['file_sha256'].items(): assert sha(folder/k)==h, f'Changed run file: {folder/k}'
    runs=pd.read_csv(folder/'runs.csv',keep_default_na=False); cand=pd.read_csv(folder/'candidates.csv',keep_default_na=False)
    expected={(pid,t) for pid in p.parent_id for t in (['all'] if meta['mode']=='blind' else TASKS)}
    assert not runs.duplicated(['parent_id','task']).any() and set(zip(runs.parent_id,runs.task))==expected
    assert set(zip(cand.parent_id,cand.task))<=expected
    groups=cand.groupby(['parent_id','task'],sort=False).generated_smiles.apply(list).to_dict(); lookup=runs.set_index(['parent_id','task'])
    rows=[]
    for pid,smi in p.itertuples(index=False,name=None):
        for task in (['all'] if meta['mode']=='blind' else TASKS):
            r=lookup.loc[(pid,task)]; raw=groups.get((pid,task),[])
            assert len(raw)==int(r.emitted) and r.status in ('completed','unsupported','error')
            if r.status=='unsupported': assert not raw
            rec,counts=assess(smi,raw if r.status=='completed' else [])
            for t in (TASKS if task=='all' else [task]):
                rows.append(dict(method=meta['method'],seed=meta['seed'],parent_id=pid,task=t,status=r.status,
                                 seconds=r.seconds,emitted=r.emitted,attempts=r.attempts,n_unique=len(rec),evaluated_emitted=len(raw) if r.status=='completed' else 0,
                                 exact_murcko=sum(q['exact'] for q in rec),**counts,**task_metrics(rec,TASKS[t])))
    return pd.DataFrame(rows)


def summarize(rows):
    # Every method/seed/task denominator is the full panel; errors are explicitly separated.
    cols=['success','strict_success','n_unique','n_hits','n_strict','seconds','emitted','evaluated_emitted','invalid','lost_core','duplicate_or_unchanged','exact_murcko','top1_similarity','top1_collateral','top10_diversity','top1_qed','top1_sa']+[f'{p}_{k}' for p in ('prefix','unique_prefix','random','strict_prefix','strict_random') for k in BUDGETS]
    result=rows.groupby(['method','seed','task'],sort=False)[cols].mean().reset_index()
    status=rows.groupby(['method','seed','task']).status.value_counts().unstack(fill_value=0).reset_index()
    result=result.merge(status,on=['method','seed','task'])
    for col in ('completed','unsupported','error'):
        if col not in result:result[col]=0
        result[col]=result[col].fillna(0).astype(int)
    result['parents']=result[['completed','unsupported','error']].sum(axis=1)
    result['retention_among_valid_emitted']=(result.evaluated_emitted-result.invalid-result.lost_core)/(result.evaluated_emitted-result.invalid).replace(0,np.nan)
    result['exact_murcko_among_unique']=result.exact_murcko/result.n_unique.replace(0,np.nan)
    return result


def run_scaffold_tuner(p):
    import scaffold_tuner as st
    assert st.__version__=='2.1.2'
    rr=[]; cc=[]
    for pid,smi in p.itertuples(index=False,name=None):
        start=perf_counter(); raw,stats=st.generate_candidates(smi,return_stats=True)
        rr.append((pid,'all','completed',perf_counter()-start,len(raw),stats['attempted'],''))
        cc.extend((pid,'all',r['generated_smiles']) for r in raw)
    return write_run(f'st_{len(p)}','Scaffold-tuner','blind',0,p,rr,cc,
                     {'version':st.__version__,'tiers':[1,2,3],'full_enumeration':True}, {'source':'GitHub v2.1.2'})

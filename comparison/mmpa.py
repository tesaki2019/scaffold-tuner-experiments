"""Single-cut, context-dependent MMPA baseline using observed matched pairs.

Small transparent implementation, not the mmpdb program. Rules are learned
only from exact shared constants in a molecule-disjoint reference set.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import os
from rdkit.Chem import rdMMPA
from common import *

MAX_VARIABLE=8
MIN_CONSTANT=8
RADIUS=2
H='[H][*:1]'


def cut_pairs(m):
    """Single acyclic heavy-atom single bond, both directions, with size constraints."""
    bonds=[b.GetIdx() for b in m.GetBonds() if not b.IsInRing() and b.GetBondType()==Chem.BondType.SINGLE and b.GetBeginAtom().GetAtomicNum()>1 and b.GetEndAtom().GetAtomicNum()>1]
    if not bonds:return []
    pairs=set()
    for _,chains in rdMMPA.FragmentMol(m,bonds,minCuts=1,maxCuts=1,resultsAsMols=False):
        fs=chains.split('.')
        if len(fs)!=2:continue
        a,b=(Chem.MolFromSmiles(s) for s in fs)
        if a is None or b is None:continue
        na,nb=a.GetNumHeavyAtoms(),b.GetNumHeavyAtoms()
        for c,v,nc,nv in ((a,b,na,nb),(b,a,nb,na)):
            if nc>=MIN_CONSTANT and 1<=nv<=MAX_VARIABLE and nc>=nv:
                pairs.add((Chem.MolToSmiles(c),Chem.MolToSmiles(v)))
    return sorted(pairs)


@lru_cache(maxsize=200000)
def cap(constant):
    m=Chem.MolFromSmiles(constant.replace('[*:1]','[H]'))
    return connectivity(m) if m is not None else None


@lru_cache(maxsize=200000)
def context(constant,radius=RADIUS):
    m=Chem.MolFromSmiles(constant)
    dummy=next(a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum()==0)
    # Radius in bonds from attachment atom (one further from dummy).
    bonds=list(Chem.FindAtomEnvironmentOfRadiusN(m,radius+1,dummy,enforceSize=False))
    atoms={dummy}
    for i in bonds:
        b=m.GetBondWithIdx(i); atoms.update((b.GetBeginAtomIdx(),b.GetEndAtomIdx()))
    return Chem.MolFragmentToSmiles(m,atomsToUse=sorted(atoms),bondsToUse=bonds,rootedAtAtom=dummy,canonical=True,isomericSmiles=False)


def h_sites(m):
    """Create one attachment at every eligible H-bearing heavy atom; check round trip."""
    base=connectivity(m); out=set()
    for a in m.GetAtoms():
        if a.GetAtomicNum() not in (6,7,8,16) or a.GetTotalNumHs()==0:continue
        rw=Chem.RWMol(m); anchor=rw.GetAtomWithIdx(a.GetIdx())
        if anchor.GetNumExplicitHs():anchor.SetNumExplicitHs(anchor.GetNumExplicitHs()-1)
        d=Chem.Atom(0);d.SetAtomMapNum(1);i=rw.AddAtom(d);rw.AddBond(a.GetIdx(),i,Chem.BondType.SINGLE)
        try:
            Chem.SanitizeMol(rw);s=Chem.MolToSmiles(rw)
            if cap(s)==base:out.add(s)
        except (ValueError,RuntimeError):pass
    return sorted(out)


def sites(smi):
    m=mol(smi); Chem.RemoveStereochemistry(m); core,_=scaffold(m)
    cuts=[(c,v) for c,v in cut_pairs(m) if Chem.MolFromSmiles(c).HasSubstructMatch(core)]
    if m.GetNumHeavyAtoms()>=MIN_CONSTANT:cuts.extend((c,H) for c in h_sites(m))
    return sorted(set(cuts))


def join(c,v):
    if v==H:return cap(c)
    try:
        m=Chem.MolFromSmiles(c+'.'+v)
        if m is None:return ''
        m=Chem.molzip(m);Chem.SanitizeMol(m)
        return Chem.MolToSmiles(m)
    except (ValueError,RuntimeError):return ''


def _batch_groups(args):
    molecules,needed=args
    groups=defaultdict(set)
    for s in molecules:
        for c,v in cut_pairs(mol(s)):
            if context(c) in needed: groups[c].add(v)
    return dict(groups)

def build_rules(p,workers=4):
    start=perf_counter()
    holdout={connectivity(mol(s)) for s in pd.read_csv(HOLDOUT).smiles}
    training=set();excluded=invalid=0
    for s in pd.read_csv(SOURCE).smiles:
        m=mol(s)
        if m is None:invalid+=1;continue
        c=connectivity(m)
        if c in holdout:excluded+=1;continue
        training.add(c)
    # Only needed environments are indexed; all reference molecules are scanned.
    needed={context(c) for s in p.smiles for c,v in sites(s)}
    groups=defaultdict(set)
    molecules=sorted(training)
    batches=[(molecules[i:i+2500],needed) for i in range(0,len(molecules),2500)]
    # Parallel independent fragmentation; grouping and rule counts are deterministic.
    if workers==1:
        iterator=map(_batch_groups,batches)
        for i,g in enumerate(iterator,1):
            for c,vs in g.items():groups[c].update(vs)
            if i%4==0:print(f'MMPA reference {min(i*2500,len(training))}/{len(training)}',flush=True)
    else:
        with ProcessPoolExecutor(max_workers=workers) as executor:
            for i,g in enumerate(executor.map(_batch_groups,batches),1):
                for c,vs in g.items():groups[c].update(vs)
                if i%4==0:print(f'MMPA reference {min(i*2500,len(training))}/{len(training)}',flush=True)
    rules=defaultdict(Counter);matched_constants=0
    for c,vs in groups.items():
        if cap(c) in training:vs.add(H)
        if len(vs)<2:continue
        matched_constants+=1;env=context(c)
        for a in vs:rules[(env,a)].update(b for b in vs if a!=b)
    metadata=dict(training_unique=len(training),holdout_rows_excluded=excluded,invalid_rows=invalid,
                  shared_holdout_connectivity=len(training&holdout),matched_constants=matched_constants,
                  context_keys=len(rules),directed_context_rules=sum(len(x) for x in rules.values()),
                  build_seconds=perf_counter()-start,source_sha256=sha(SOURCE),radius=RADIUS,
                  min_constant_heavy=MIN_CONSTANT,max_variable_heavy=MAX_VARIABLE,min_constant_support=1,
                  source_release='unknown (provided snapshot)')
    return rules,metadata


def run_mmpa(p,seed=1042,cap_emitted=1000,cache=None):
    rules,metadata=cache if cache is not None else build_rules(p)
    rr=[];cc=[]
    for pid,smi in p.itertuples(index=False,name=None):
        start=perf_counter(); options=set()
        for c,v in sites(smi):options.update((c,t) for t in rules.get((context(c),v),{}))
        options=sorted(options); random.Random(f'{seed}:{pid}').shuffle(options)
        raw=[join(c,v) or '' for c,v in options[:cap_emitted]]
        rr.append((pid,'all','completed',perf_counter()-start,len(raw),len(raw),''))
        cc.extend((pid,'all',s) for s in raw)
    return write_run(f'mmpa_{len(p)}_{seed}','MMPA (single-cut)','blind',seed,p,rr,cc,
                     {'cap_attempts':cap_emitted,'radius':RADIUS,'seed':seed,'size_limit':MAX_VARIABLE,'support':1},metadata)

if __name__=='__main__':
    p=parents(); cache=build_rules(p,workers=int(os.environ.get("ST_N_JOBS","4")))
    print(json.dumps(cache[1],indent=2),flush=True)
    for seed in SEEDS:print(run_mmpa(p,seed,cache=cache),flush=True)

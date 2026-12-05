"""Minimal protected-scaffold CReM experiment with separate development and test panels."""
import sqlite3
from common import *


def reference_smiles():
    excluded={connectivity(mol(s)) for s in pd.read_csv(HOLDOUT).smiles}
    ref=set()
    for s in pd.read_csv(SOURCE).smiles:
        m=mol(s)
        if m is not None:
            c=connectivity(m)
            if c not in excluded:ref.add(c)
    assert not (ref&excluded)
    return sorted(ref)


def preflight():
    """Exercise the installed CReM on a tiny, separate reference DB before the full build."""
    import tempfile
    from crem.db import create_db, get_db_info
    from crem.crem import mutate_mol
    assert version('crem')=='0.3.2'
    with tempfile.TemporaryDirectory() as tmp:
        folder=Path(tmp);db=folder/'test.db';src=folder/'test.smi'
        src.write_text('Cc1ccccc1\nCCc1ccccc1\nCCCc1ccccc1\nCCCCc1ccccc1\nCCOc1ccccc1\n')
        create_db(src,db,set_name='preflight',radii=(1,2,3),ncpu=1,frag_mode='acyclic',max_heavy_atoms=16,keep_stereo=False,mode=0)
        assert {'radius1','radius2','radius3'}<=set(get_db_info(db)['radius_tables'])
        parent='CCc1ccccc1';m=mol(parent);_,ids=scaffold(m)
        for radius in (1,2,3):
            raw=list(mutate_mol(Chem.AddHs(m),db_name=str(db),protected_ids=sorted(ids),radius=radius,min_size=0,max_size=8,min_inc=-8,max_inc=8,max_replacements=100,seed=1042,ncores=1,replace_cycles='no',min_freq=0,return_mol=False))
            records,counts=assess(parent,raw)
            assert records, f'CReM preflight emitted no valid changed molecule (radius={radius})'
            assert counts['lost_core']==0, 'CReM protected scaffold failed preflight'
    print('CReM real-generator preflight passed')


def build_database(workers=4):
    """Build a fixed reference DB; do not silently reuse partial or foreign DBs."""
    from crem.db import create_db, get_db_info
    assert version('crem')=='0.3.2'
    folder=ROOT/'resources';folder.mkdir(exist_ok=True)
    db=folder/'crem_reference_grid.db';meta_path=folder/'crem_reference_grid.json'
    settings={'version':'0.3.2','radii':[1,2,3],'frag_mode':'acyclic','max_heavy_atoms':16,'keep_stereo':False,'mode':0,
              'source_sha256':sha(SOURCE),'holdout_sha256':sha(HOLDOUT),'rdkit':rdBase.rdkitVersion}
    if meta_path.exists():
        meta=json.loads(meta_path.read_text()); assert meta['settings']==settings and meta['db_sha256']==sha(db)
        return db,meta
    if db.exists():raise RuntimeError(f'Incomplete DB: move {db} aside before rebuilding')
    ref=reference_smiles();smi=folder/'crem_reference.smi';smi.write_text('\n'.join(ref)+'\n')
    start=perf_counter()
    create_db(smi,db,set_name='reference',radii=(1,2,3),ncpu=workers,frag_mode='acyclic',max_heavy_atoms=16,keep_stereo=False,mode=0)
    info=get_db_info(db)
    assert {'radius1','radius2','radius3'}<=set(info['radius_tables'])
    meta=dict(settings=settings,training_unique=len(ref),reference_sha256=sha(smi),db_sha256=sha(db),build_seconds=perf_counter()-start)
    meta_path.write_text(json.dumps(meta,indent=2)+'\n')
    return db,meta


def run_crem(p,db,resource,seed=1042,radius=3,max_size=8,inc=10):
    from crem.crem import mutate_mol
    assert version('crem')=='0.3.2'
    settings=dict(radius=radius,min_size=0,max_size=max_size,min_inc=-inc,max_inc=inc,max_replacements=1000,
                  seed=seed,ncores=1,replace_cycles='no',min_freq=0,return_mol=False)
    rr=[];cc=[]
    for pid,smi in p.itertuples(index=False,name=None):
        start=perf_counter();raw=[];status='completed';err=''
        try:
            m=mol(smi);core,ids=scaffold(m); mh=Chem.AddHs(m)
            assert all(mh.GetAtomWithIdx(i).GetAtomicNum()==m.GetAtomWithIdx(i).GetAtomicNum() for i in ids)
            # Protect heavy scaffold atoms, not attached hydrogens.
            for product in mutate_mol(mh,db_name=str(db),protected_ids=sorted(ids),**settings):
                raw.append(product)
            assert all(isinstance(s,str) for s in raw)
        except Exception as e:status='error';err=f'{type(e).__name__}: {e}'
        rr.append((pid,'all',status,perf_counter()-start,len(raw),'',err));cc.extend((pid,'all',s) for s in raw)
    return write_run(f'crem_selected_{len(p)}_{seed}','CReM (tuned)','blind',seed,p,rr,cc,settings,resource)

"""Development-only parameter selection. No final-panel generation or scoring here."""
import itertools, os, argparse
from common import *
from crem_runner import preflight, build_database
from libinvent_runner import local_scaffolds, run_job

OUT=ROOT/'optimization_results'
DEV=DATA/'optimization_panel.csv'
GRID=list(itertools.product((1,2,3),(4,8,12),(2,5,10)))
RL_STEPS=(16,32,64)

def development_panel():
    test=parents(); hold=pd.read_csv(HOLDOUT)
    cores={connectivity(scaffold(mol(s))[0]) for s in test.smiles}
    candidates=hold.loc[~hold.parent_id.isin(test.parent_id),['parent_id','smiles']]
    selected=[(pid,s) for pid,s in candidates.itertuples(index=False,name=None)
              if not specified_stereo(mol(s)) and connectivity(scaffold(mol(s))[0]) not in cores][:50]
    p=pd.DataFrame(selected,columns=['parent_id','smiles'])
    assert len(p)==50 and not set(p.parent_id)&set(test.parent_id)
    if DEV.exists(): assert p.equals(pd.read_csv(DEV))
    else: p.to_csv(DEV,index=False)
    return p

def choose(rows,keys):
    # Macro average across the fixed parent/task/seed grid. Failed configurations cannot win.
    a=rows.groupby(keys,sort=True).agg(success=('success','mean'),strict=('strict_success','mean'),similarity=('top1_similarity','mean'),seconds=('seconds','mean'),errors=('error','sum'),n=('success','size')).reset_index()
    good=a[(a.errors==0)&(a.n==a.n.max())].sort_values(['success','strict','similarity','seconds']+keys,ascending=[False,False,False,True]+[True]*len(keys))
    if len(good)!=len(a) or not len(good):raise RuntimeError('Incomplete/failed development configurations; inspect cached rows before selecting')
    return a,good.iloc[0]

def lock(name,selected,table,extra):
    path=OUT/f'{name}_grid.csv';table.to_csv(path,index=False)
    meta=dict(selected=selected,grid_sha256=sha(path),development_sha256=sha(DEV),test_sha256=sha(PANEL),extra=extra)
    (OUT/f'{name}_selected.json').write_text(json.dumps(meta,indent=2)+'\n')
    if name=='crem':
        import matplotlib.pyplot as plt
        fig,axs=plt.subplots(1,3,figsize=(11,3.5),sharey=True)
        for ax,r in zip(axs,(1,2,3)):
            mat=table[table.radius==r].pivot(index='max_size',columns='inc',values='success')
            im=ax.imshow(mat,vmin=0,vmax=1,cmap='viridis')
            ax.set(xticks=range(3),xticklabels=mat.columns,yticks=range(3),yticklabels=mat.index,title=f'Radius {r}',xlabel='Heavy-atom change limit')
            for i in range(3):
                for j in range(3):ax.text(j,i,f'{mat.iloc[i,j]:.2f}',ha='center',va='center',color='white' if mat.iloc[i,j]<.55 else 'black')
        axs[0].set_ylabel('Maximum replaced heavy atoms');fig.colorbar(im,ax=axs,label='Macro coverage');fig.savefig(OUT/'crem_grid.png',dpi=180,bbox_inches='tight');plt.close(fig)
    return meta

def load_selection(name):
    meta=json.loads((OUT/f'{name}_selected.json').read_text())
    assert meta['grid_sha256']==sha(OUT/f'{name}_grid.csv') and meta['development_sha256']==sha(DEV) and meta['test_sha256']==sha(PANEL)
    return meta

def tune_crem(workers=4):
    from crem.crem import mutate_mol
    OUT.mkdir(exist_ok=True);p=development_panel();preflight();db,resource=build_database(workers)
    rows=[]
    for radius,size,inc in GRID:
        for seed in SEEDS:
            path=OUT/f'crem_r{radius}_s{size}_i{inc}_{seed}.csv'
            fingerprint=dict(radius=radius,max_size=size,inc=inc,seed=seed,db=resource['db_sha256'],dev=sha(DEV))
            marker=path.with_suffix('.json')
            if marker.exists():
                m=json.loads(marker.read_text());assert m['fingerprint']==fingerprint and m['sha256']==sha(path)
                block=pd.read_csv(path)
                if not block.error.any(): rows.append(block);continue
            block=[]
            for pid,smi in p.itertuples(index=False,name=None):
                start=perf_counter();err='';raw=[]
                try:
                    m=mol(smi);_,ids=scaffold(m)
                    raw=list(mutate_mol(Chem.AddHs(m),db_name=str(db),protected_ids=sorted(ids),radius=radius,min_size=0,max_size=size,min_inc=-inc,max_inc=inc,max_replacements=1000,seed=seed,ncores=1,replace_cycles='no',min_freq=0,return_mol=False))
                    assert all(isinstance(s,str) for s in raw)
                    rec,counts=assess(smi,raw)
                except Exception as e:err=str(e);rec=[]
                elapsed=perf_counter()-start
                for task,req in TASKS.items():
                    hits=[r for r in rec if match(r['d'],req)]
                    strict=any(match(r['d'],req,True) for r in hits)
                    best=min(hits,key=lambda r:(sum(abs(v) for k,v in r['d'].items() if k not in req),-r['similarity'],r['smiles'])) if hits else None
                    block.append(dict(radius=radius,max_size=size,inc=inc,seed=seed,parent_id=pid,task=task,success=bool(hits),strict_success=strict,top1_similarity=best['similarity'] if best else np.nan,seconds=elapsed,error=bool(err),message=err,emitted=len(raw)))
            block=pd.DataFrame(block);block.to_csv(path,index=False);marker.write_text(json.dumps(dict(fingerprint=fingerprint,sha256=sha(path))))
            rows.append(block);print(path.name,flush=True)
    allrows=pd.concat(rows,ignore_index=True);assert len(allrows)==27*3*50*9
    table,best=choose(allrows,['radius','max_size','inc'])
    # One compact public audit table; individual restart blocks stay local.
    allrows.to_csv(OUT/'crem_development_rows.csv.gz', index=False, compression={'method':'gzip','mtime':0})
    return lock('crem',{k:int(best[k]) for k in ('radius','max_size','inc')},table,resource)

def tune_rl():
    OUT.mkdir(exist_ok=True);p=development_panel().head(5)
    exe=Path(os.environ['ST_REINVENT_BIN']).resolve();prior=Path(os.environ.get('ST_LIBINVENT_PRIOR',ROOT/'resources/libinvent.prior')).resolve();device=os.environ.get('ST_REINVENT_DEVICE','cpu')
    example='CCc1ccccc1';run_job(exe,prior,RUNS/'libinvent_jobs'/'opt_preflight',example,local_scaffolds(example)[:1],1042,device,'rl',{'HBD':1},steps=2,budget=16)
    rows=[]
    for steps in RL_STEPS:
        for pid,smi in p.itertuples(index=False,name=None):
            for j,(task,req) in enumerate(TASKS.items()):
                raw,seconds=run_job(exe,prior,RUNS/'libinvent_jobs'/'development'/str(steps)/pid/str(j),smi,local_scaffolds(smi),1042,device,'rl',req,steps=steps,budget=1000)
                rec,_=assess(smi,raw);m=task_metrics(rec,req)
                rows.append(dict(steps=steps,parent_id=pid,task=task,success=m['success'],strict_success=m['strict_success'],top1_similarity=m['top1_similarity'],seconds=seconds,error=False,emitted=len(raw)))
    df=pd.DataFrame(rows);df.to_csv(OUT/'rl_development_rows.csv',index=False)
    table,best=choose(df,['steps'])
    return lock('rl',{'steps':int(best.steps)},table,{'prior_sha256':sha(prior),'device':device,'seed':1042,'n_parents':5,'budget_nominal':1000})

if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--method',choices=['crem','rl','both'],default='both');a.add_argument('--workers',type=int,default=4);args=a.parse_args()
    development_panel()
    from presentation import run_logged
    if args.method in ('crem','both'):
        result=run_logged('crem_optimization',tune_crem,args.workers)
        print('Selected CReM:',result['selected'])
    if args.method in ('rl','both'):
        result=run_logged('rl_optimization',tune_rl)
        print('Selected RL:',result['selected'])

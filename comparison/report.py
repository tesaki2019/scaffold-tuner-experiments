"""Evaluate complete runs and produce transparent tables for main text and SI."""
from common import *


def expected_names(n):
    return ([f'st_{n}']+[f'mmpa_{n}_{s}' for s in SEEDS]+[f'crem_selected_{n}_{s}' for s in SEEDS]+
            [f'libinvent_{m}_{n}_{s}' for m in ('prior','rl') for s in SEEDS])


def paired_metrics(rows):
    # Pair on fixed parent; average stochastic repeats within each parent first.
    # Conditional similarity uses only parents with success for BOTH methods.
    base=rows[rows.method=='Scaffold-tuner']; output=[]
    rng=np.random.default_rng(1042)
    for (method,task),group in rows[rows.method!='Scaffold-tuner'].groupby(['method','task'],sort=False):
        if (group.status=='error').any():continue
        b=base[base.task==task].set_index('parent_id')
        v=group.groupby('parent_id').agg(success=('success','mean'),strict_success=('strict_success','mean'),similarity=('top1_similarity','mean'),collateral=('top1_collateral','mean'))
        if set(v.index)!=set(b.index):continue
        b=b.loc[v.index];d=b.success.astype(float).to_numpy()-v.success.to_numpy()
        # 95% paired bootstrap CI, parent as sampling unit (seeds are not independent parents).
        ci=np.quantile(d[rng.integers(0,len(d),size=(2000,len(d)))].mean(axis=1),[.025,.975])
        common=b.top1_similarity.notna()&v.similarity.notna()
        output.append(dict(comparator=method,task=task,n_parents=len(d),difference_ST_minus_comparator=d.mean(),
                           bootstrap_low=ci[0],bootstrap_high=ci[1],common_success_parents=int(common.sum()),
                           mean_similarity_difference=(b.loc[common,'top1_similarity']-v.loc[common,'similarity']).mean(),
                           mean_collateral_difference=(b.loc[common,'top1_collateral']-v.loc[common,'collateral']).mean()))
    return pd.DataFrame(output)


def resources(out,names):
    costs=[];curves=[]
    for name in names:
        folder=RUNS/name
        if not (folder/'manifest.json').exists():continue
        m=json.loads((folder/'manifest.json').read_text());r=pd.read_csv(folder/'runs.csv')
        costs.append(dict(run=name,method=m['method'],seed=m['seed'],parent_task_jobs=len(r),generator_seconds=r.seconds.sum(),reported_rows=r.emitted.sum(),known_attempts=pd.to_numeric(r.attempts,errors='coerce').sum(min_count=1),resource_build_seconds=m['resource'].get('build_seconds'),resource_note='Build cost is shared across repeated seeds; do not sum it repeatedly.'))
        if (folder/'learning_curves.csv').exists():
            c=pd.read_csv(folder/'learning_curves.csv');c['seed']=m['seed'];curves.append(c)
    pd.DataFrame(costs).to_csv(out/'resource_costs.csv',index=False)
    if curves:pd.concat(curves,ignore_index=True).to_csv(out/'rl_learning_curves.csv',index=False)
    else:(out/'rl_learning_curves.csv').unlink(missing_ok=True)


def report(p):
    out=RESULTS/('full_panel' if len(p)==50 else f'smoke_{len(p)}');out.mkdir(parents=True,exist_ok=True)
    names=expected_names(len(p));available=[];status=[]
    for name in names:
        folder=RUNS/name
        if not (folder/'manifest.json').is_file():status.append((name,'not run',None,None));continue
        if name.startswith(('crem_selected','libinvent_')):
            from optimization import load_selection
            kind='crem' if name.startswith('crem') else 'rl'
            lock=load_selection(kind); m=json.loads((folder/'manifest.json').read_text()); q=lock['selected']
            if kind=='crem':
                assert m['resource']['db_sha256']==lock['extra']['db_sha256']
                assert all(m['settings'][k]==v for k,v in dict(radius=q['radius'],max_size=q['max_size'],max_inc=q['inc'],min_inc=-q['inc']).items())
            else:
                assert m['resource']['prior_sha256']==lock['extra']['prior_sha256'] and m['settings']['steps']==q['steps'] and m['settings']['device']==lock['extra']['device']
        df=evaluate(folder,p);available.append(df)
        errors=int((df.status=='error').sum());unsupported=int((df.status=='unsupported').sum())
        status.append((name,'error: not publication-ready' if errors else 'completed',errors,unsupported))
    status=pd.DataFrame(status,columns=['run','status','error_parent_task_rows','unsupported_parent_task_rows'])
    status.to_csv(out/'run_status.csv',index=False)
    if not available:raise RuntimeError('No completed manifests')
    rows=pd.concat(available,ignore_index=True);rows.to_csv(out/'per_parent_task.csv',index=False)
    summary=summarize(rows);summary.to_csv(out/'per_seed_summary.csv',index=False)
    # A method can only enter cross-method tables when every scheduled repeat is present and no runtime error occurred.
    expected_repeats={'Scaffold-tuner':1,'MMPA (single-cut)':3,'CReM (tuned)':3,'LibInvent prior only':3,'LibInvent + RL':3}
    eligible=[]
    for method,g in rows.groupby('method'):
        if g.seed.nunique()==expected_repeats[method] and not (g.status=='error').any():eligible.append(method)
    good=summary[summary.method.isin(eligible)]
    agg=good.groupby(['method','task'],sort=False).mean(numeric_only=True).drop(columns='seed').reset_index()
    agg.to_csv(out/'method_summary.csv',index=False)
    pair=paired_metrics(rows[rows.method.isin(eligible)]) if 'Scaffold-tuner' in eligible else pd.DataFrame()
    pair.to_csv(out/'paired_differences.csv',index=False)
    # Common applicability (completed, no unsupported), for each task across eligible methods and repeats.
    subset=[]
    for task,g in rows[rows.method.isin(eligible)].groupby('task'):
        ok=g.groupby('parent_id').status.apply(lambda x:(x=='completed').all())
        sub=g[g.parent_id.isin(ok[ok].index)]
        for method,v in sub.groupby('method'):
            subset.append(dict(task=task,method=method,n_common=int(ok.sum()),success=v.success.mean(),strict_success=v.strict_success.mean()))
    pd.DataFrame(subset).to_csv(out/'common_applicable.csv',index=False)
    # Paired donor hypotheses: both conditions must be reached for the same parent and seed.
    hyp=rows[rows.task.isin(['HBD +1, HBA 0','HBD +1, HBA +1'])]
    both=hyp.pivot(index=['method','seed','parent_id'],columns='task',values='success').all(axis=1).rename('both_success').reset_index()
    both.groupby(['method','seed']).both_success.mean().reset_index().to_csv(out/'paired_hypothesis.csv',index=False)
    publication_ready=len(p)==50 and (status.status=='completed').all()
    (out/'publication_status.json').write_text(json.dumps({'publication_ready_comparison_runs':bool(publication_ready),'n_parents':len(p),'expected_runs':names,'completed_methods':eligible,
      'warning':'Run completion is not proof of optimality, external independence, stereo retention, or practical utility.'},indent=2)+'\n')
    resources(out,names)
    return rows,agg,status,out


def plots(agg,out):
    import matplotlib.pyplot as plt
    # Only one set of main figures. Prior-only and detailed SI values remain in CSVs.
    for path in out.glob('SI_*.png'):
        path.unlink()
    methods = ['Scaffold-tuner', 'CReM (tuned)', 'MMPA (single-cut)', 'LibInvent + RL']
    table = agg[agg.method.isin(methods)]
    if table.empty:
        return
    for metric in ('success', 'strict_success'):
        ax = table.pivot(index='task', columns='method', values=metric).reindex(TASKS).plot.bar(figsize=(12,5),width=.8)
        ax.set(ylabel='Fraction of all panel parents',ylim=(0,1.05));ax.legend(loc='upper center',bbox_to_anchor=(.5,1.26),ncol=2)
        ax.figure.tight_layout();ax.figure.savefig(out/f'main_{metric}.png',dpi=180,bbox_inches='tight');plt.close(ax.figure)
    for task in ('HBD +1, HBA 0','HBD +1, HBA +1'):
        fig,ax=plt.subplots(figsize=(7,4))
        for row in table[table.task==task].itertuples(index=False):
            ax.plot(BUDGETS,[getattr(row,f'prefix_{k}') for k in BUDGETS],marker='o',label=row.method)
        ax.set(xscale='log',xlabel='Reported emitted candidate rows (prefix)',ylabel='Coverage',ylim=(0,1.05),title=task);ax.legend(fontsize=8)
        fig.tight_layout();fig.savefig(out/f'main_budget_{list(TASKS).index(task)}.png',dpi=180);plt.close(fig)

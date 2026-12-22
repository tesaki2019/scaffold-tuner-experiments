"""Validation, paired intervals and display helpers for the frozen benchmark."""
from pathlib import Path
from hashlib import sha256
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

names = ['Scaffold-tuner','CReM (tuned)','MMPA (single-cut)','LibInvent prior only','LibInvent + RL']
labels = ['Scaffold-tuner','CReM','MMPA','LibINVENT prior','LibINVENT + RL']
tasks = ['HBD +1','HBD -1','HBA +1','HBA -1','RotB +1','RotB -1','AR +1','HBD +1, HBA 0','HBD +1, HBA +1']
metrics = ['prefix_100','strict_prefix_100','random_100','strict_random_100','success','strict_success']
headers = ['First 100','Strict','Random 100','Strict','All','Strict']

def load():
    path = Path('data/per_parent_task.csv')
    assert sha256(path.read_bytes()).hexdigest() == 'f7b6ff6f489600fe64448b69bf07a2d21f5105ec103daef6c4973262c4786612'
    d = pd.read_csv(path)
    assert len(d)==5850 and not d.duplicated(['method','seed','parent_id','task']).any()
    assert set(d.method)==set(names) and set(d.task)==set(tasks) and d.parent_id.nunique()==50
    assert d.groupby(['method','seed']).size().eq(450).all()
    assert d.success.equals(d.n_hits.gt(0)) and d.strict_success.equals(d.n_strict.gt(0))
    assert (d.n_strict<=d.n_hits).all() and not d[metrics].isna().any().any()
    errors = d[d.status!='completed']
    assert len(errors)==108 and set(errors.method)==set(names[3:])
    assert set(errors.parent_id)==set(pd.read_csv('data/input_errors.csv').parent_id)=={'CHEMBL308212','CHEMBL37731'}
    assert not errors[metrics].to_numpy().any()
    return d

def summary(panels):
    rows = ['| Panel | Method | First 100 | Strict | Random 100 | Strict | All | Strict |',
            '|:---|:---|---:|---:|---:|---:|---:|---:|']
    for panel, d in panels.items():
        rates = d.groupby('method')[metrics].mean().loc[names]*100
        for label, values in zip(labels, rates.values):
            rows.append('| '+panel+' | '+label+' | '+' | '.join(f'{v:.2f}' for v in values)+' |')
    return '\n'.join(rows)

def intervals(panels):
    rows = []
    for panel,d in panels.items():
        means = d.groupby(['method','parent_id'])[metrics].mean()
        st = means.loc[names[0]].sort_index()
        rng = np.random.default_rng(20261222)
        idx = rng.integers(len(st),size=(20000,len(st)))
        for name,label in zip(names[1:],labels[1:]):
            diff = 100*(st-means.loc[name].reindex(st.index))
            for key in metrics:
                x = diff[key].to_numpy()
                lo,hi = np.quantile(x[idx].mean(axis=1),[.025,.975])
                rows.append([panel,label,key,x.mean(),lo,hi])
    pd.DataFrame(rows,columns=['panel','comparator','metric','ST_minus_other_pp','low95','high95']).to_csv(
        'paired.csv',index=False,float_format='%.4f')

def figure(d):
    fig, axes = plt.subplots(1,2,figsize=(12,5.5),sharey=True)
    fig.subplots_adjust(left=.17,right=.985,top=.84,bottom=.14,wspace=.07)
    for ax,metric,title in zip(axes,['prefix_100','strict_prefix_100'],['Requested changes','Requested changes + other counts fixed']):
        z = d.groupby(['task','method'])[metric].mean().unstack().loc[tasks,names]*100
        ax.imshow(z,cmap='PuBuGn',vmin=0,vmax=100,aspect='auto')
        ax.set_title(title,pad=13,fontsize=13,fontweight='bold',color='#18304a')
        ax.set_xticks(range(5),['ST','CReM','MMPA','Prior','RL'])
        ax.set_yticks(range(9),tasks)
        ax.tick_params(length=0,pad=7)
        for s in ax.spines.values(): s.set_visible(False)
        for (i,j),v in np.ndenumerate(z.to_numpy()):
            ax.text(j,i,f'{v:.1f}',ha='center',va='center',color='white' if v>=62 else '#12243a',fontsize=10)
    fig.text(.17,.955,'First 100 outputs  /  Success (%)  /  48 common parents',fontsize=14,color='#18304a')
    fig.text(.17,.024,'ST = Scaffold-tuner     •     Prior and RL = LibINVENT modes     •     Darker cells indicate higher success.',fontsize=10)
    fig.savefig('tasks.png',dpi=180)
    plt.close(fig)

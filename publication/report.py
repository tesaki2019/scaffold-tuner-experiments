"""Validation, paired intervals and display helpers for the frozen benchmark."""
from pathlib import Path
from hashlib import sha256
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
LIMITS = (10, 100, 500, 1000)
names = ['Scaffold-tuner','CReM (tuned)','MMPA (single-cut)','LibInvent prior only','LibInvent + RL']
labels = ['Scaffold-tuner','CReM','MMPA','LibINVENT prior','LibINVENT + RL']
tasks = ['HBD +1','HBD -1','HBA +1','HBA -1','RotB +1','RotB -1','AR +1','HBD +1, HBA 0','HBD +1, HBA +1']
metrics = ['prefix_100','strict_prefix_100','random_100','strict_random_100','success','strict_success']


def frozen_csv(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f'Expected the frozen input: {path.name}')
    return pd.read_csv(path)


def load():
    """Read the published snapshot, independently of the current directory."""
    d = frozen_csv(HERE / 'data/per_parent_task.csv',
                   'f7b6ff6f489600fe64448b69bf07a2d21f5105ec103daef6c4973262c4786612')
    assert len(d) == 5850 and not d.duplicated(['method', 'seed', 'parent_id', 'task']).any()
    assert set(d.method) == set(names) and set(d.task) == set(tasks) and d.parent_id.nunique() == 50
    assert d.groupby(['method', 'seed']).size().eq(450).all()
    assert d.success.equals(d.n_hits.gt(0)) and d.strict_success.equals(d.n_strict.gt(0))
    assert (d.n_strict <= d.n_hits).all() and not d[metrics].isna().any().any()
    errors = d[d.status != 'completed']
    assert len(errors) == 108 and set(errors.method) == set(names[3:])
    audit = frozen_csv(HERE / 'data/input_errors.csv',
                       '30d88b23319552eb5814afa53f15c39acc7980e1ea63a6ef6f25546457850a1a')
    assert set(errors.parent_id) == set(audit.parent_id) == {'CHEMBL308212', 'CHEMBL37731'}
    assert not errors[metrics].to_numpy().any()
    return d


def panels():
    """Keep input failures as misses in Full. Drop both parents for all methods in Common."""
    full = load()
    failed = full.loc[full.status != 'completed', 'parent_id']
    common = full[~full.parent_id.isin(failed)]
    assert common.parent_id.nunique() == 48 and len(common) == 48 * 9 * 13
    return {'Full (50)': full, 'Common (48)': common}


def budgets(panels):
    """The frozen grid is balanced: each parent has the same seeds within a setting."""
    keys = ['prefix', 'strict_prefix', 'random', 'strict_random']
    rows = []
    for panel, d in panels.items():
        for k in LIMITS:
            cols = [f'{key}_{k}' for key in keys]
            rates = d.groupby(['method', 'task'])[cols].mean()
            rows.append(rates.set_axis(keys, axis=1).assign(panel=panel, k=k))
    return pd.concat(rows).reset_index()


def write_table_s3(common):
    """One top-ranked similarity per successful parent–request–seed run."""
    assert common.parent_id.nunique() == 48
    assert common.success.equals(common.top1_similarity.notna())
    hits = common.loc[common.success]
    assert hits.top1_similarity.between(0, 1).all()
    by_cell = hits.groupby(['task', 'method']).top1_similarity
    rows = []
    for task in tasks:
        for method, label in zip(names, labels):
            x = by_cell.get_group((task, method))
            q1, median, q3 = np.quantile(x, [.25, .50, .75])
            rows.append([task, label, median, q1, q3, len(x)])
    table = pd.DataFrame(rows, columns=['request', 'method', 'median', 'q1', 'q3', 'n'])
    table.to_csv(HERE / 'table_s3.csv', index=False, float_format='%.3f')


def table4():
    """Optional HBA −1 diagnostic. HA denotes heteroatom count, not heavy atoms."""
    h = frozen_csv(HERE / 'data/hba.csv',
                   '1d3e7a97e328d37da1e7e61b33c6bceb41c3aa77fa5b4c473696ee184234c21c')
    labels = {'HA': 'Heteroatoms', 'RotB': 'Rotatable bonds',
              'HBD': 'Hydrogen-bond donors', 'AR': 'Aromatic rings'}
    rows = []
    for key, name in labels.items():
        only = h['only_' + key]
        rows.append([name, h['changed_' + key].sum(), only.sum(), only.gt(0).sum()])
    return pd.DataFrame(rows, columns=['Count', 'Changed', 'Only other change', 'Parents'])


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
        HERE / 'paired.csv',index=False,float_format='%.4f')

def figure(d, output=HERE / 'tasks.png'):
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
    fig.savefig(output,dpi=180)
    plt.close(fig)


def rebuild_report(panels, budget):
    """Rebuild the original public report files; the figures CLI never calls this."""
    budget.to_csv(HERE / 'budget.csv', index=False, float_format='%.10g')
    intervals(panels)
    write_table_s3(panels['Common (48)'])
    with plt.ioff(), plt.rc_context(plt.rcParamsDefault):
        figure(panels['Common (48)'])
    template = (HERE / 'guide.md').read_text(encoding='utf-8')
    (HERE / 'README.md').write_text(template.replace('{{TABLE}}', summary(panels)), encoding='utf-8')

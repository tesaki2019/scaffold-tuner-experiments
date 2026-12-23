import json, subprocess, sys, tomllib
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'comparison'))
from common import *
from mmpa import cut_pairs,cap,context,join,h_sites,sites,build_rules,run_mmpa
from libinvent_runner import local_scaffolds,rl_config,sampling_config
from libinvent_reward import make_reward
from report import expected_names


def test_panel():
    p=parents(); assert len(p)==50
    assert len(set(p.parent_id))==50
    assert all(not specified_stereo(mol(s)) for s in p.smiles)


def test_common_filter():
    rec,counts=assess('Cc1ccccc1',['invalid','CC','Cc1ccccc1','Oc1ccccc1','Oc1ccccc1'])
    assert counts==dict(invalid=1,lost_core=1,duplicate_or_unchanged=2)
    assert len(rec)==1 and rec[0]['emit_index']==4 and rec[0]['exact']
    assert rec[0]['d']['HBD']==1 and rec[0]['d']['HBA']==1
    a=task_metrics(rec,{'HBD':1,'HBA':0});b=task_metrics(rec,{'HBD':1,'HBA':1})
    assert not a['success'] and b['success'] and not b['strict_success']
    assert b['prefix_10'] and b['unique_prefix_10']


def test_stereo_only_ignored():
    rec,counts=assess('CC(O)c1ccccc1',['C[C@H](O)c1ccccc1','C[C@@H](O)c1ccccc1'])
    assert not rec and counts['duplicate_or_unchanged']==2


@pytest.mark.parametrize('n,h,k,expected',[(4,1,2,.5),(4,2,2,5/6),(4,0,2,0),(4,2,4,1),(0,0,2,0)])
def test_random_probability(n,h,k,expected):assert prob(n,h,k)==pytest.approx(expected)


def test_mmpa_roundtrip():
    for s in ['COc1ccc(CC)cc1','CCOc1ccc(CC)cc1','Cc1ccc2[nH]ccc2c1']:
        pairs=cut_pairs(mol(s));assert pairs
        assert all(connectivity(mol(join(c,v)))==connectivity(mol(s)) for c,v in pairs)
        for c in h_sites(mol(s)):assert cap(c)==connectivity(mol(s))
    a=next((c,v) for c,v in cut_pairs(mol('COc1ccc(CC)cc1')) if v=='CO[*:1]')
    b=next((c,v) for c,v in cut_pairs(mol('CCOc1ccc(CC)cc1')) if v=='CCO[*:1]')
    assert a[0]==b[0] and context(a[0])==context(b[0])
    assert join(a[0],b[1])==connectivity(mol('CCOc1ccc(CC)cc1'))


def test_libinvent_inputs():
    for s in parents().smiles:
        xs=local_scaffolds(s);assert xs
        for x in xs:
            m=Chem.MolFromSmiles(x);assert sum(a.GetAtomicNum()==0 for a in m.GetAtoms())==1
            assert m.HasSubstructMatch(scaffold(mol(s))[0])


def test_rl_configuration_and_reward(tmp_path):
    c=tomllib.loads(rl_config(tmp_path/'model.prior',5,'cpu'))
    assert c['run_type']=='staged_learning' and c['stage'][0]['max_steps']==32
    assert c['parameters']['batch_size']==32
    assert 'unique_sequences' not in c['parameters']
    assert tomllib.loads(sampling_config(tmp_path/'model.prior',10,'cpu'))['parameters']['num_smiles']==10
    score=make_reward('Cc1ccccc1',{'HBD':1,'HBA':1})
    assert score('invalid')==score('CC')==score('Cc1ccccc1')==0
    assert score('Oc1ccccc1')>score('FCc1ccccc1')
    f=tmp_path/'reward.json';f.write_text(json.dumps({'parent':'Cc1ccccc1','request':{'HBD':1,'HBA':1}}))
    r=subprocess.run([sys.executable,str(Path(__file__).resolve().parents[1]/'comparison/libinvent_reward.py'),str(f)],input='Oc1ccccc1\ninvalid\n',text=True,capture_output=True,check=True)
    assert json.loads(r.stdout)['payload']['predictions']==[score('Oc1ccccc1'),0.]


def test_schedule():
    names=expected_names(50)
    assert len(names)==13 and len(set(names))==13


def test_development_split():
    from optimization import development_panel,GRID
    dev=development_panel();test=parents()
    assert len(dev)==len(test)==50 and len(GRID)==27
    assert not set(dev.parent_id)&set(test.parent_id)
    cores=lambda p:{connectivity(scaffold(mol(s))[0]) for s in p.smiles}
    assert not cores(dev)&cores(test)


def test_selection_priority():
    from optimization import choose
    rows=pd.DataFrame([dict(steps=16,success=True,strict_success=False,top1_similarity=.9,seconds=1,error=False),dict(steps=32,success=True,strict_success=True,top1_similarity=.5,seconds=2,error=False)])
    _,best=choose(rows,['steps']);assert best.steps==32
    rows.loc[1,'error']=True
    with pytest.raises(RuntimeError):choose(rows,['steps'])


def test_concise_plots(tmp_path):
    from report import plots
    # Use actual saved summary; only display/output policy is tested.
    old = tmp_path/'SI_success.png'
    old.touch()
    table = pd.read_csv(ROOT/'publication/data/per_parent_task.csv').groupby(['method','task'],as_index=False).mean(numeric_only=True)
    plots(table, tmp_path)
    assert {p.name for p in tmp_path.glob('*.png')} == {
        'main_success.png','main_strict_success.png','main_budget_7.png','main_budget_8.png'}


def test_local_logging(tmp_path, monkeypatch, capsys):
    import presentation
    monkeypatch.setattr(presentation, 'ROOT', tmp_path)
    def work():
        print('internal progress')
        return 7
    assert presentation.run_logged('test', work) == 7
    assert 'internal progress' not in capsys.readouterr().out
    assert 'internal progress' in (tmp_path/'local_logs/test.log').read_text()
    def fail():
        raise ValueError('test error')
    with pytest.raises(ValueError, match='test error'):
        presentation.run_logged('failure', fail)

@pytest.mark.parametrize("method,keys,count,n", [
    ("crem", ["radius","max_size","inc"], 27, 1350),
    ("rl", ["steps"], 3, 45),
])
def test_frozen_grid(method,keys,count,n):
    from optimization import load_selection, OUT
    meta=load_selection(method)
    grid=pd.read_csv(OUT/f"{method}_grid.csv")
    assert len(grid)==count and not grid.duplicated(keys).any()
    assert grid.errors.eq(0).all() and grid.n.eq(n).all()
    best=grid.sort_values(["success","strict","similarity","seconds"]+keys,
        ascending=[False,False,False,True]+[True]*len(keys)).iloc[0]
    assert best[keys].to_dict()==meta["selected"]

def test_frozen_panel():
    folder=ROOT/"publication/data"
    rows=pd.read_csv(folder/"per_parent_task.csv")
    assert len(rows)==5850 and not rows.duplicated(["parent_id","method","seed","task"]).any()
    assert set(rows.parent_id)==set(pd.read_csv(PANEL).parent_id)
    errors=rows[rows.status!="completed"]
    assert len(errors)==108 and set(errors.parent_id)=={"CHEMBL308212","CHEMBL37731"}
    assert not errors.success.any()
    assert len(pd.read_csv(folder/"input_errors.csv"))==60
    assert sha(folder/"input_errors.csv")==sha(RESULTS/"fair_review/input_errors.csv")

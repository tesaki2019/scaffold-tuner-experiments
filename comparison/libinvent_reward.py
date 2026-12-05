"""REINVENT ExternalProcess contract: one SMILES per line, JSON scores on stdout."""
import json, math, sys
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Lipinski
from rdkit.Chem.Scaffolds import MurckoScaffold
RDLogger.DisableLog('rdApp.error')
KEYS=('HBA','HBD','AR','RotB','HA')
FNS=(Lipinski.NumHAcceptors,Lipinski.NumHDonors,Descriptors.NumAromaticRings,Descriptors.NumRotatableBonds,Descriptors.NumHeteroatoms)


def features(m):return dict(zip(KEYS,(f(m) for f in FNS)))


def make_reward(parent,request):
    p=Chem.MolFromSmiles(parent);Chem.RemoveStereochemistry(p);pc=Chem.MolToSmiles(p)
    core=MurckoScaffold.GetScaffoldForMol(p);pv=features(p)
    def score(s):
        m=Chem.MolFromSmiles(s) if s else None
        if m is None or not m.GetNumAtoms() or len(Chem.GetMolFrags(m))!=1 or any(a.GetAtomicNum()==0 for a in m.GetAtoms()):return 0.
        Chem.RemoveStereochemistry(m)
        for a in m.GetAtoms():a.SetAtomMapNum(0)
        if not m.HasSubstructMatch(core) or Chem.MolToSmiles(m)==pc:return 0.
        v=features(m);d={k:v[k]-pv[k] for k in KEYS}
        # Smooth target reward; mild preference for fewer collateral count changes.
        return math.exp(-sum(abs(d[k]-x) for k,x in request.items())-0.1*sum(abs(d[k]) for k in KEYS if k not in request))
    return score


def main():
    config=json.loads(Path(sys.argv[1]).read_text());score=make_reward(config['parent'],config['request'])
    smiles=[line.strip() for line in sys.stdin.read().splitlines()]
    predictions=[score(s) for s in smiles]
    print(json.dumps({'version':1,'payload':{'predictions':predictions,'metadata':['descriptor_reward']*len(predictions)}}))

if __name__=='__main__':main()

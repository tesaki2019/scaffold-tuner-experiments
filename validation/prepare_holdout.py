"""Freeze a molecule-disjoint holdout from the supplied ChEMBL snapshot."""
from pathlib import Path
import csv
import hashlib
import json
import random
from rdkit import Chem, RDLogger, rdBase
from rdkit.Chem import Descriptors, Lipinski
from rdkit.Chem.Scaffolds import MurckoScaffold

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / 'data'
SEED, N = 1042, 1000
RDLogger.DisableLog('rdApp.error')


def read(name):
    with (DATA / name).open(newline='') as f:
        return list(csv.DictReader(f))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def identities(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    for atom in mol.GetAtoms():
        atom.SetAtomMapNum(0)
    return mol, Chem.MolToSmiles(mol), Chem.MolToSmiles(mol, isomericSmiles=False)


def main():
    assert rdBase.rdkitVersion == '2025.09.4', rdBase.rdkitVersion
    dev = read('chembl_1000_parents.csv')
    source = read('chembl_parent_candidates.csv')
    dev_ids = {r['chembl_id'] for r in dev}
    dev_keys, dev_scaffolds = set(), set()
    for r in dev:
        parsed = identities(r['smiles'])
        if parsed is not None:
            mol, _, key = parsed
            dev_keys.add(key)
            dev_scaffolds.add(Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(mol), isomericSmiles=False))
    seen_ids, seen_keys = set(dev_ids), set(dev_keys)
    # Sort before a seeded shuffle: no dependency on source CSV row ordering.
    source.sort(key=lambda r: (r['chembl_id'], r['smiles']))
    random.Random(SEED).shuffle(source)
    rows = []
    for r in source:
        if r['chembl_id'] in seen_ids:
            continue
        parsed = identities(r['smiles'])
        if parsed is None:
            continue
        mol, smi, key = parsed
        if (key in seen_keys or len(Chem.GetMolFrags(mol)) != 1
                or mol.GetStereoGroups() or any(a.GetAtomicNum() == 0 for a in mol.GetAtoms())):
            continue
        core = MurckoScaffold.GetScaffoldForMol(mol)
        if not core.GetNumAtoms():
            continue
        mw, logp = Descriptors.MolWt(mol), Descriptors.MolLogP(mol)
        hbd, hba, rotb = Lipinski.NumHDonors(mol), Lipinski.NumHAcceptors(mol), Descriptors.NumRotatableBonds(mol)
        if not (100 <= mw <= 500 and hbd <= 10 and hba <= 20 and rotb <= 10 and logp <= 5):
            continue
        scaffold = Chem.MolToSmiles(core, isomericSmiles=False)
        rows.append(dict(parent_id=r['chembl_id'], smiles=smi, connectivity_smiles=key,
                         scaffold=scaffold, mw=round(mw, 6), logp=round(logp, 6),
                         HBD=hbd, HBA=hba, RotB=rotb, AR=Descriptors.NumAromaticRings(mol),
                         HA=Descriptors.NumHeteroatoms(mol), shared_dev_scaffold=scaffold in dev_scaffolds))
        seen_keys.add(key)
        seen_ids.add(r['chembl_id'])
        if len(rows) == N:
            break
    assert len(rows) == N
    output = DATA / 'chembl_holdout_v2_1_2.csv'
    with output.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader(); writer.writerows(rows)
    meta = dict(seed=SEED, source_rows=len(source), development_rows=len(dev), holdout_rows=N,
                shared_development_ids=0, shared_development_connectivity=0,
                parents_with_shared_development_scaffold=sum(r['shared_dev_scaffold'] for r in rows),
                unique_holdout_scaffolds=len({r['scaffold'] for r in rows}),
                rdkit=rdBase.rdkitVersion,
                sha256={p.name:sha(p) for p in (DATA/'chembl_1000_parents.csv', DATA/'chembl_parent_candidates.csv', output)},
                note='Same supplied ChEMBL candidate snapshot; molecule-disjoint, not an external or scaffold-disjoint set. Source release and extraction date not verified.')
    (DATA/'holdout_metadata.json').write_text(json.dumps(meta, indent=2)+'\n')
    print(json.dumps(meta, indent=2))


if __name__ == '__main__':
    main()

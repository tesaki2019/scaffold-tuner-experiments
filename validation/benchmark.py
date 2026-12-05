"""Shared validation metrics. No molecular-generation code is reimplemented."""
from math import prod
from time import perf_counter
import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, Lipinski, rdFingerprintGenerator
from rdkit.Chem.Scaffolds import MurckoScaffold
import scaffold_tuner as st

KEYS = ('HBA', 'HBD', 'AR', 'RotB', 'HA')
FUNCTIONS = (Lipinski.NumHAcceptors, Lipinski.NumHDonors,
             Descriptors.NumAromaticRings, Descriptors.NumRotatableBonds,
             Descriptors.NumHeteroatoms)
TASKS = {'HBD +1': {'HBD': 1}, 'HBD -1': {'HBD': -1},
         'HBA +1': {'HBA': 1}, 'HBA -1': {'HBA': -1},
         'RotB +1': {'RotB': 1}, 'RotB -1': {'RotB': -1},
         'AR +1': {'AR': 1}, 'HBD +1, HBA 0': {'HBD': 1, 'HBA': 0},
         'HBD +1, HBA +1': {'HBD': 1, 'HBA': 1}}
BUDGETS = (1, 5, 10, 20, 50, 100)


def features(mol):
    return dict(zip(KEYS, (fn(mol) for fn in FUNCTIONS)))


def matches(deltas, request, strict=False):
    required = {k: request.get(k, 0) for k in KEYS} if strict else request
    return all(deltas[k] == value for k, value in required.items())


def hit_probability(n, h, k):
    """Expected hit probability in a uniformly shuffled set of n unique candidates."""
    k = min(k, n)
    if h == 0 or k == 0:
        return 0.0
    if k > n - h:
        return 1.0
    return 1 - prod((n - h - i) / (n - i) for i in range(k))


def evaluate_parent(parent_id, smiles):
    RDLogger.DisableLog('rdApp.error')  # failed edit sanitization is counted by library
    p = Chem.MolFromSmiles(smiles)
    core = MurckoScaffold.GetScaffoldForMol(p)
    core_smi = Chem.MolToSmiles(core)
    pvalues = features(p)
    start = perf_counter()
    raw, stats = st.generate_candidates(smiles, return_stats=True)
    seconds = perf_counter() - start
    assert stats['attempted'] == stats['rejected'] + stats['unchanged'] + stats['duplicate'] + stats['unique_valid']
    assert len(raw) == stats['unique_valid']
    parent_canon = Chem.MolToSmiles(p)
    assert len({r['generated_smiles'] for r in raw}) == len(raw)
    assert all(r['generated_smiles'] != parent_canon for r in raw)
    fpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=True)
    pfp = fpgen.GetFingerprint(p)
    fps, checked = {}, []
    for r in raw:
        smi = r['generated_smiles']
        m = Chem.MolFromSmiles(smi)
        assert m is not None and len(Chem.GetMolFrags(m)) == 1
        assert m.HasSubstructMatch(core) and r['scaffold_preserved']
        assert r['specified_stereo_preserved']  # library flag, not independent stereo proof
        d = {k: v - pvalues[k] for k, v in features(m).items()}
        assert d == r['descriptor_deltas']
        assert (Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)) == core_smi) == r['exact_murcko_match']
        fp = fpgen.GetFingerprint(m)
        assert abs(DataStructs.TanimotoSimilarity(pfp, fp) - r['parent_similarity']) < 1e-12
        fps[smi] = fp
        checked.append(d)
    # Actually rerun ablations; tier labels can be affected by cross-tier deduplication.
    tier1 = st.generate_candidates(smiles, tiers=(1,))
    tier12 = st.generate_candidates(smiles, tiers=(1, 2))
    assert {r['generated_smiles'] for r in tier1} <= {r['generated_smiles'] for r in tier12} <= {r['generated_smiles'] for r in raw}
    generation = dict(parent_id=parent_id, seconds=seconds, status=stats['status'],
                      attempts=stats['attempted'], rejected=stats['rejected'], unchanged=stats['unchanged'],
                      duplicate=stats['duplicate'], n_unique=len(raw), tier1_unique=len(tier1),
                      tier12_unique=len(tier12), exact_murcko=sum(r['exact_murcko_match'] for r in raw))
    task_rows = []
    for task, req in TASKS.items():
        hits = st.select_candidates(raw, descriptor_changes=req, max_candidates=None)
        strict_hits = st.select_candidates(raw, descriptor_changes=req, strict=True, max_candidates=None)
        # Independent generate-and-filter of the identical raw candidate set.
        assert {r['generated_smiles'] for r in hits} == {r['generated_smiles'] for r,d in zip(raw, checked) if matches(d, req)}
        assert {r['generated_smiles'] for r in strict_hits} == {r['generated_smiles'] for r,d in zip(raw, checked) if matches(d, req, True)}
        best = hits[0] if hits else None
        top_fps = [fps[r['generated_smiles']] for r in hits[:10]]
        distances = [1-s for i,fp in enumerate(top_fps) for s in DataStructs.BulkTanimotoSimilarity(fp, top_fps[:i])]
        row = dict(parent_id=parent_id, task=task, n_hits=len(hits), n_strict=len(strict_hits),
                   tier1_success=any(matches(r['descriptor_deltas'], req) for r in tier1),
                   tier12_success=any(matches(r['descriptor_deltas'], req) for r in tier12),
                   success=bool(hits), strict_success=bool(strict_hits),
                   top1_smiles=best['generated_smiles'] if best else None,
                   top1_similarity=best['parent_similarity'] if best else None,
                   top1_collateral=best['collateral_change'] if best else None,
                   top1_edit_size=best['edit_size'] if best else None,
                   top10_diversity=float(np.mean(distances)) if distances else None)
        row.update({f'random_k{k}': hit_probability(len(raw), len(hits), k) for k in BUDGETS})
        task_rows.append(row)
    return generation, task_rows

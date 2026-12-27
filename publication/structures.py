"""Draw the published, top-ranked products from saved SMILES, not screenshots."""
from io import BytesIO
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from PIL import Image
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Lipinski, rdDepictor, rdFingerprintGenerator
from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.Scaffolds import MurckoScaffold

from artwork import save
from report import frozen_csv, labels, names, tasks

PANEL = Path(__file__).resolve().parents[1] / 'data' / 'comparison_panel.csv'
FP = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048, includeChirality=False)
COUNTS = (Lipinski.NumHDonors, Lipinski.NumHAcceptors, Descriptors.NumRotatableBonds,
          Descriptors.NumAromaticRings, Descriptors.NumHeteroatoms)


def _counts(mol):
    return np.array([fn(mol) for fn in COUNTS])


def _examples(common, earlier):
    # Lowest numerical ChEMBL ID with both donor-addition requests met by ST.
    requests = tasks[-2:]
    st = common.loc[(common.method == names[0]) & common.task.isin(requests) & common.success]
    count = st.groupby('parent_id').task.nunique()
    eligible = count.index[count == 2]
    if len(eligible) != common.parent_id.nunique():
        raise ValueError('Not all common parents met both HBD +1 requests as reported.')
    pid = min(eligible, key=lambda s: int(s.removeprefix('CHEMBL')))
    panel = frozen_csv(PANEL, '359200e54f62c024cefbd910ff1e8bf7859098cbaa7a4eafc5f8581e037c00d1')
    panel = panel.set_index('parent_id')
    parent = Chem.MolFromSmiles(panel.at[pid, 'smiles'])
    core = MurckoScaffold.GetScaffoldForMol(parent)
    ref = core if earlier else parent
    rdDepictor.Compute2DCoords(ref)
    if earlier:
        rdDepictor.GenerateDepictionMatching2DStructure(parent, core)
    baseline = _counts(parent)
    records = common.loc[common.parent_id == pid].set_index(['method', 'seed', 'task'])
    examples = [(f'Parent: {pid}', parent, baseline, None)]
    choices = [(0, 0), (0, 1)] if earlier else [(i, 0) for i in range(len(names))]
    for method, hba in choices:
        task = requests[hba]
        row = records.loc[names[method], 1042 if method else 0, task]
        mol = Chem.MolFromSmiles(row.top1_smiles)
        delta = _counts(mol) - baseline
        sim = DataStructs.TanimotoSimilarity(FP.GetFingerprint(parent), FP.GetFingerprint(mol))
        if not (row.success and mol.HasSubstructMatch(core) and tuple(delta[:2]) == (1, hba)
                and abs(delta[2:]).sum() == row.top1_collateral
                and bool(row.strict_success) == (row.top1_collateral == 0)
                and np.isclose(sim, row.top1_similarity)):
            raise ValueError(f'Inconsistent top-ranked product: {pid}, {names[method]}, {task}')
        pairs = list(zip(ref.GetSubstructMatch(core), mol.GetSubstructMatch(core)))
        rdDepictor.GenerateDepictionMatching2DStructure(mol, ref, pairs, -1, True)
        examples.append((task if earlier else labels[method], mol, _counts(mol) if earlier else delta, sim))
    return examples, core


def _draw(mol, core, earlier, press):
    size = (650, 495) if earlier else (1200, 750)
    if press:
        size = (2700, 1688)  # Draw each molecule at or above its final pixel size.
    drawer = rdMolDraw2D.MolDraw2DCairo(*size)
    opts = drawer.drawOptions()
    atoms = list(mol.GetSubstructMatch(core))
    if earlier:
        opts.setHighlightColour((.73, .87, .97))
        drawer.DrawMolecule(mol, highlightAtoms=atoms, highlightBonds=[])
    else:
        if press:
            opts.updateAtomPalette({7: (.04, .15, .57), 8: (.66, .06, .06),
                                    17: (.0, .35, .18)})
        opts.bondLineWidth = 11 if press else 4.7
        opts.fixedFontSize = 151 if press else 54
        opts.padding = .069
        opts.highlightBondWidthMultiplier = 3 if press else 5
        opts.fixedBondLength = 178 if press else 79
        opts.setHighlightColour((.74, .89, .96))
        drawer.DrawMolecule(mol, highlightAtoms=atoms)
    drawer.FinishDrawing()
    if earlier or press:
        return Image.open(BytesIO(drawer.GetDrawingText()))
    return plt.imread(BytesIO(drawer.GetDrawingText()), format='png')


def plot_structures(common, output, *, earlier=False):
    """Figure 4 (five methods/settings), or the earlier Figure 1 (two ST requests)."""
    press = output.suffix == ".tif"
    examples, core = _examples(common, earlier)
    with plt.rc_context():
        plt.rcdefaults()
        fig = plt.figure(figsize=(2260/190, 3.5) if earlier else (7.4, 4.64))
        for i, (title, mol, values, sim) in enumerate(examples):
            x, y = (i % 3 + .5) / 3, 1 - (i // 3) / 2
            if earlier:
                x = (380 + i * 750.5) / 2260
                box = [x-360.9/2260, 50/665, 721.8/2260, 550/665]
            else:
                box = [x-.164, y-.375, .328, .30]
            ax = fig.add_axes(box)
            ax.imshow(_draw(mol, core, earlier, press), interpolation='antialiased')
            ax.axis('off')
            if earlier:
                fig.text(x, .942, title, size=15, ha='center', va='center')
                fig.text(x, .059, '    '.join(map(str, values)), size=16, ha='center', va='center')
                continue
            style = dict(ha='center', va='center', color='#102f42')
            fig.text(x, y-.0355, title, weight='bold', size=9.35, **style)
            if i == 0:
                hbd, hba, rotb, ar, het = values
                line1 = f'RotB {rotb}    AR {ar}    Het {het}'
                line2 = f'HBD {hbd}    HBA {hba}'
            else:
                line1 = '   '.join(f'Δ{key} {v:+d}' if v else f'Δ{key} 0'
                                   for key, v in zip(('RotB', 'AR', 'Het'), values[2:]))
                line2 = f'Tanimoto {sim:.3f}'
            fig.text(x, y-.4015, line1, size=8.65, **style)
            fig.text(x, y-.456, line2, size=8.65, **style)
            if i % 3 < 2:
                fig.add_artist(plt.Line2D([x+1/6]*2, [y-.464, y-.031], transform=fig.transFigure,
                                          color='#c8d7dc', lw=.5))
        if not earlier:
            fig.add_artist(plt.Line2D([.01, .99], [.5, .5], transform=fig.transFigure,
                                      color='#b4c5cc', lw=.55))
        save(fig, output, 190 if earlier else 480)

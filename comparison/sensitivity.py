"""Secondary diagnostics for the frozen descriptor benchmark. No model tuning."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit.Chem import Lipinski

import common as c
import fair_report as fair
from fair_report import check

DECREASE = {"HBD -1": "HBD", "HBA -1": "HBA", "RotB -1": "RotB"}
OTHER = ("HBD", "RotB", "AR", "HA")
NITRILE = c.Chem.MolFromSmarts("[#6]-[C]#[N]")


def checked(folder, relative, manifest):
    path = folder / relative
    check(c.sha(path) == manifest[relative], f"Changed input: {path}")
    return path


def read_panel():
    base = c.RESULTS / "full_panel"
    review = json.loads((base / "review_manifest.json").read_text())
    source = checked(c.ROOT, "comparison_results/full_panel/per_parent_task.csv", review)
    rows = pd.read_csv(source)
    check(list(c.TASKS) == fair.TASKS, "Task definitions/order changed")
    fair.audit(c.ROOT, rows)  # complete grid, locked manifests and confirmed errors only
    check(rows.success.eq(rows.n_hits > 0).all() and
          rows.strict_success.eq(rows.n_strict > 0).all(), "Hit counts disagree")
    check(((rows.n_unique >= rows.n_hits) & (rows.n_hits >= rows.n_strict) &
           (rows.n_strict >= 0)).all(), "Inconsistent counts")
    panel = c.parents()
    descriptors = pd.DataFrame([c.features(c.mol(s)) for s in panel.smiles],
                               index=panel.parent_id)
    return rows, panel, descriptors


def panels(rows):
    complete = rows.status.eq("completed").groupby(rows.parent_id).all()
    check(complete.any(), "No common parents")
    yield "full", rows
    yield "common", rows[rows.parent_id.isin(complete[complete].index)]


def decreases(rows, descriptors):
    output = []
    for label, part in panels(rows):
        for task, key in DECREASE.items():
            for method, g in part[part.task == task].groupby("method", sort=False):
                base = g.parent_id.map(descriptors[key])
                check(base.notna().all() and base.ge(0).all(), "Missing or negative baseline")
                check(not g.loc[base == 0, "success"].any(), "Impossible decrement reported")
                subset = g[base >= 1]
                output.append(dict(panel=label, method=method, task=task,
                                   parents=g.parent_id.nunique(), seeds=g.seed.nunique(),
                                   zero=g.loc[base == 0, "parent_id"].nunique(),
                                   eligible=subset.parent_id.nunique(),
                                   full_rate=g.success.mean(), eligible_rate=subset.success.mean(),
                                   strict_full=g.strict_success.mean(),
                                   strict_eligible=subset.strict_success.mean()))
    return pd.DataFrame(output)


def budgets(rows):
    blocks = []
    for k in c.BUDGETS:
        columns = [f"{name}_{k}" for name in ("prefix", "strict_prefix", "random", "strict_random")]
        check(rows[columns].notna().all().all(), "Incomplete budget columns")
        for name, hits in [("random", rows.n_hits), ("strict_random", rows.n_strict)]:
            expected = [c.prob(n, h, k) for n, h in zip(rows.n_unique, hits)]
            check(np.allclose(rows[f"{name}_{k}"], expected, rtol=0, atol=1e-10),
                  f"Invalid random coverage: {name}_{k}")
        p, s, r, t = [rows[col].astype(float) for col in columns]
        check(((s <= p) & (p <= rows.success) & (s <= rows.strict_success) &
               (t <= r + 1e-10) & (r <= rows.success + 1e-10) &
               (t <= rows.strict_success + 1e-10)).all(), "Inconsistent budget success")
        if blocks:
            check((p >= blocks[-1].prefix).all() and (s >= blocks[-1].strict_prefix).all(),
                  "Prefix must be monotonic")
        blocks.append(rows[["method", "parent_id", "task", "status"]].assign(
            k=k, prefix=p, strict_prefix=s, random_unique=r, strict_random_unique=t,
            mean_rows_used=rows.evaluated_emitted.clip(upper=k),
            mean_unique_drawn=rows.n_unique.clip(upper=k)))
    return pd.concat([
        part.groupby(["method", "task", "k"], sort=False).mean(numeric_only=True)
        .reset_index().assign(panel=label)
        for label, part in panels(pd.concat(blocks, ignore_index=True))
    ], ignore_index=True)


def replay_st(smiles, saved):
    """Optional provenance check only. Never use replayed candidates to change scores."""
    import scaffold_tuner as st
    check(st.__version__ == "2.1.2", "Replay requires Scaffold-tuner 2.1.2")
    records = st.generate_candidates(smiles)
    check([r["generated_smiles"] for r in records] == saved, "ST replay differs from archive")
    hits = [r for r in records if r["descriptor_deltas"]["HBA"] == -1]
    selected = st.select_candidates(records, descriptor_changes={"HBA": -1},
                                    strict=True, max_candidates=None)
    return hits, {c.connectivity(c.mol(r["generated_smiles"])) for r in selected}


def hba_audit(rows, panel, replay=False):
    folder = c.RUNS / "st_50"
    meta = json.loads((folder / "manifest.json").read_text())
    check(meta["settings"]["version"] == "2.1.2" and meta["holdout_sha256"] == c.sha(c.HOLDOUT),
          "Unexpected ST version or parent set")
    candidates = pd.read_csv(checked(folder, "candidates.csv", meta["file_sha256"]),
                             keep_default_na=False)
    check(candidates.task.eq("all").all() and set(candidates.parent_id) <= set(panel.parent_id),
          "Unexpected ST candidates")
    ref = rows[(rows.method == "Scaffold-tuner") & (rows.task == "HBA -1")].set_index("parent_id")
    summary = []
    for pid, smiles in panel[["parent_id", "smiles"]].itertuples(index=False, name=None):
        mol = c.mol(smiles)
        _, core = c.scaffold(mol)
        acceptors = {i for (i,) in mol.GetSubstructMatches(Lipinski.HAcceptorSmarts)}
        check(len(acceptors) == Lipinski.NumHAcceptors(mol), f"Ambiguous HBA mapping: {pid}")
        raw = candidates.loc[candidates.parent_id == pid, "generated_smiles"].tolist()
        rec, _ = c.assess(smiles, raw)
        hit = [r for r in rec if r["d"]["HBA"] == -1]
        changed = [tuple(k for k in OTHER if r["d"][k] != 0) for r in hit]
        strict = {r["smiles"] for r, keys in zip(hit, changed) if not keys}
        old = ref.loc[pid]
        check(old.status == "completed" and (len(raw), len(rec), len(hit), len(strict)) ==
              (old.emitted, old.n_unique, old.n_hits, old.n_strict), f"ST mismatch: {pid}")
        item = dict(parent_id=pid, parent_hba=len(acceptors), outside_core=len(acceptors-core),
                    candidates=len(rec), hits=len(hit), strict=len(strict),
                    min_other_changed=min(map(len, changed), default=None))
        for key in OTHER:
            item[f"changed_{key}"] = sum(key in keys for keys in changed)
            item[f"only_{key}"] = changed.count((key,))
        if replay:
            regen, selected = replay_st(smiles, raw)
            check(strict == selected and len(regen) == len(hit), f"Replay HBA mismatch: {pid}")
            for tier in (1, 2, 3):
                item[f"tier_{tier}"] = sum(r["tier"] == tier for r in regen)
        summary.append(item)
    return pd.DataFrame(summary)


def broader_check(panel):
    folder = c.ROOT / "validation_results/full"
    manifest = json.loads((folder / "review_manifest.json").read_text())
    meta = json.loads(checked(folder, "run_metadata.json", manifest).read_text())
    check(meta["holdout_sha256"] == c.sha(c.HOLDOUT) and meta["scaffold_tuner"] == "2.1.2"
          and meta["rdkit"] == c.rdBase.rdkitVersion, "Different validation inputs")
    v = pd.read_csv(checked(folder, "task_per_parent.csv", manifest))
    g = pd.read_csv(c.HOLDOUT).merge(v[v.task == "HBA -1"], on="parent_id", validate="1:1")
    check(len(g) == 1000 and set(panel.parent_id) <= set(g.parent_id), "Unexpected validation set")
    check(g.strict_success.eq(g.n_strict > 0).all(), "Strict validation status mismatch")
    g["nitrile"] = g.smiles.map(lambda s: c.mol(s).HasSubstructMatch(NITRILE))
    g["in_panel"] = g.parent_id.isin(panel.parent_id)
    return g.groupby(["in_panel", "nitrile"]).agg(
        parents=("parent_id", "size"), hits=("success", "sum"),
        strict_hits=("strict_success", "sum")).reset_index()


def plot(curves, path):
    avg = curves[curves.panel == "full"].groupby(["method", "k"]).mean(numeric_only=True)
    fig, axes = plt.subplots(2, 2, figsize=(9.4, 6.4), sharex=True, sharey=True)
    metrics = ["prefix", "random_unique", "strict_prefix", "strict_random_unique"]
    for ax, metric in zip(axes.flat, metrics):
        for method, marker, color in zip(fair.METHODS.values(), "os^DX",
                                        ["#006658","#D26911","#3160A5","#A23F77","#777777"]):
            values = avg.loc[method, metric]
            ax.plot(values.index, values, marker=marker, color=color, label=method,
                    ls="--" if "prior" in method else "-", lw=1.7, ms=4)
        ax.set_xscale("log")
        ax.set_xticks(c.BUDGETS, labels=[str(k) for k in c.BUDGETS])
        ax.minorticks_off()
        ax.set_ylim(0, 1.04)
        ax.grid(axis="y", alpha=.25)
    axes[0, 0].set_title("First K emitted rows")
    axes[0, 1].set_title("Uniform draw from final unique pool")
    axes[0, 0].set_ylabel("Success rate")
    axes[1, 0].set_ylabel("Strict success rate")
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False)
    fig.supxlabel("Candidate cap K (up to available count)", y=.099, fontsize=10)
    fig.tight_layout(rect=(0, .13, 1, 1))
    fig.savefig(path, dpi=220)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--replay", action="store_true", help="Verify ST enumeration and tier labels")
    args = parser.parse_args()
    rows, panel, desc = read_panel()
    dec, curves = decreases(rows, desc), budgets(rows)
    hba = hba_audit(rows, panel, args.replay)
    broader = broader_check(panel)
    out = c.RESULTS / "sensitivity"
    out.mkdir(exist_ok=True)
    plot(curves, out / "coverage.png")
    for name, data in [("decrements", dec), ("budget", curves), ("hba", hba), ("context", broader)]:
        data.to_csv(out / f"{name}.csv", index=False)
    print("Full panel: starting count >= 1 (success fraction)")
    print(dec[dec.panel == "full"].pivot(index="method", columns="task", values="eligible_rate").round(4))
    print(f"ST HBA -1: {hba.hits.sum()} hits, {hba.strict.sum()} strict; {len(hba)} parents.")
    print("Full panel: nine-task mean success (first K emitted / random unique)")
    avg = curves[curves.panel == "full"].groupby(["method", "k"])[["prefix", "random_unique"]].mean()
    print(avg.unstack().round(4).to_string())
    print("Report:", out)


if __name__ == "__main__":
    main()

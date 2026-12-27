"""Rebuild the manuscript and SI figures from the frozen evaluation rows."""
from argparse import ArgumentParser
from tempfile import TemporaryDirectory
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
import numpy as np

from artwork import save, verify
from report import HERE, LIMITS, budgets, figure, labels, names, panels, tasks
from structures import plot_structures


def plot_limits(budget, output):
    """Plot a single panel's mean rates across the nine equally weighted tasks."""
    titles = {
        'prefix': 'Success: first K outputs',
        'random': 'Success: random K from final pool',
        'strict_prefix': 'Strict: first K outputs',
        'strict_random': 'Strict: random K from final pool',
    }
    legend = ['Scaffold-tuner', 'CReM', 'MMPA', 'Prior', 'RL']
    colors = ['#006958', '#cf561c', '#6654a3', '#3581c2', '#28272e']
    press = output.suffix == '.tif'
    if press:
        legend = labels
        colors = ['#006c70', '#a74610', '#755091', '#336ca5', '#435466']
    limits = list(LIMITS)
    rates = budget.groupby(['method', 'k'])[list(titles)].mean() * 100
    with plt.rc_context(plt.rcParamsDefault):
        fig, axes = plt.subplots(2, 2, figsize=(10, 6.6), sharex=True, sharey=True)
        for ax, (key, title) in zip(axes.flat, titles.items()):
            for i, (method, label, color, marker) in enumerate(zip(names, legend, colors, 'os^xD')):
                y = rates.loc[method, key].loc[limits]
                style = dict(lw=1.15, ms=4.6, mew=.9,
                             ls=['-', '--', '-.', ':', (0, (5, 2, 1, 2, 1, 2))][i]) if press else {
                                 'lw': 2 if i == 0 else 1.5}
                ax.plot(range(len(limits)), y, label=label, color=color, marker=marker, **style,
                        markerfacecolor='none' if marker == 'D' else color)
            ax.spines[['right', 'top']].set_visible(False)
            ax.set_title(title, fontsize=13)
            ax.set_ylim(-3, 103)
            ax.set_xticks(range(len(limits)), [f'{k:,}' for k in limits])
            ax.grid(axis='y', alpha=.25)
            if press:
                ax.set_yticks([0, 25, 50, 75, 100])
                ax.tick_params(labelsize=12)
                ax.set_axisbelow(True)
        for ax in axes[:, 0]:
            ax.set_ylabel('Parent success (%)', fontsize=12 if press else 10)
        for ax in axes[1, :]:
            ax.set_xlabel('Output limit, K' if press else 'Candidate limit, K', fontsize=12 if press else 10)
        opts = dict(columnspacing=1.25, handlelength=2, handletextpad=.5) if press else {}
        fig.legend(*axes[0, 0].get_legend_handles_labels(), ncol=5, loc='upper center',
                   frameon=False, fontsize=12, **opts)
        fig.tight_layout(rect=(0, 0, 1, .91))
        save(fig, output, 200)


def task_rates(common, metric):
    """Weight seeds equally within parent, then average over the 48 parents."""
    by_parent = common.groupby(['task', 'method', 'parent_id'])[metric].mean()
    rates = by_parent.groupby(['task', 'method']).mean().unstack()
    return rates.loc[tasks, names] * 100


def plot_curves(budget, common, output):
    """Figure 1: four limits, followed by a distinct point for complete output."""
    press = output.suffix == '.tif'
    fig, axes = plt.subplots(5, 2, figsize=(7.4, 5.25))
    fig.subplots_adjust(left=.212, right=.992, bottom=.104, top=.858, hspace=.192, wspace=.09)
    styles = [('Success', 'o', '#006C70'), ('Strict success', 's', '#BD4800')]
    handles = [Line2D([0], [0], label=t, marker=m, color=c, ms=4.3, lw=1.5)
               for t, m, c in styles]
    fig.legend(handles=handles, ncol=2, bbox_to_anchor=(.598, .988 if press else .999), loc='upper center',
               frameon=False, fontsize=10.1, borderpad=0, borderaxespad=.08)
    short = ['Scaffold-tuner', 'CReM', 'MMPA', 'LibINVENT\nprior', 'LibINVENT\n+ RL']
    keys = ['prefix', 'strict_prefix', 'random', 'strict_random']
    means = budget.groupby(['method', 'k'])[keys].mean() * 100
    final = [task_rates(common, m).mean() for m in ('success', 'strict_success')]
    for i, method in enumerate(names):
        vals = means.loc[method].loc[list(LIMITS)]
        for j, which in enumerate(['prefix', 'random']):
            ax = axes[i, j]
            if i == 0:
                part = ('ab' if press else 'AB')[j]
                title = ['First K outputs', 'Random K from final pool'][j]
                ax.set_title(f'{part}   {title}', pad=8, fontsize=10)
            ax.set(xlim=(-.15, 4.66), ylim=(-9, 109))
            ax.axvspan(3.61, 4.67, color='#eaf0f3', lw=0, zorder=-2)
            ax.set_yticks([0, 50, 100], ['0', '50', '100'] if not j else ['']*3)
            ticks = [f'{k:,}' for k in LIMITS] + ['All']
            ax.set_xticks([0, 1, 2, 3, 4.14], ticks if i == 4 else ['']*5)
            ax.tick_params(axis='both', length=0, labelsize=8.35, pad=3)
            if not j:
                ax.text(-.175, .5, short[i], ha='right', va='center', weight='semibold',
                        fontsize=9.2, transform=ax.transAxes)
            ax.grid(axis='y', color='#D8E3E7', lw=.65)
            for k, (_, marker, color) in enumerate(styles):
                key = 'strict_' + which if k else which
                ax.plot(range(4), vals[key], marker=marker, color=color, markeredgewidth=.35,
                        markeredgecolor='white', markersize=4.9, lw=1.65)
                ax.plot([4.14], [final[k][method]], marker=marker, color=color, markersize=5.4,
                        markeredgewidth=.35, markeredgecolor='white')
            if i == 4:
                ax.get_xticklabels()[-1].set_weight('bold')
    fig.text(.6, .009, 'Output limit, K', ha='center', va='bottom', fontsize=9.4)
    fig.text(.014, .924, 'Mean rate (%)', ha='left', va='center', fontsize=9.3, weight='semibold')
    save(fig, output, 480)


def plot_tasks(common, output):
    """Figure 2: requested and strict success within the first 100 reported rows."""
    press = output.suffix == '.tif'
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.15))
    fig.subplots_adjust(left=.167, right=.989 if press else .996, top=.875, bottom=.111, wspace=.04)
    colors = ['#f2f6f9', '#c8e4ec', '#86c5ce', '#408d9c', '#115c78', '#003949']
    cmap = LinearSegmentedColormap.from_list('h', colors)
    for j, col in enumerate(['prefix_100', 'strict_prefix_100']):
        ax = axes[j]
        values = task_rates(common, col).to_numpy()
        ax.imshow(values, cmap=cmap, vmin=0, vmax=100, aspect='auto')
        ax.set_yticks(range(9), [t.replace('-', '−') for t in tasks] if j == 0 else ['']*9)
        ax.set_xticks(range(5), ['ST', 'CReM', 'MMPA', 'Prior', 'RL'])
        ax.tick_params(axis='both', labelsize=8.7, length=0, pad=4)
        part = ('ab' if press else 'AB')[j]
        title = ['Success (%)', 'Strict success (%)'][j]
        ax.set_title(f'{part}   {title}', pad=8, fontsize=10.4)
        for r in range(1, 9):
            ax.axhline(r-.5, color='white', lw=.6)
        for r in range(1, 5):
            ax.axvline(r-.5, color='white', lw=.6)
        for (y, x), value in np.ndenumerate(values):
            if press:
                # Pick whichever ink has the higher WCAG contrast on this cell.
                rgb = np.asarray(cmap(value / 100)[:3])
                lin = np.where(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055)**2.4)
                ink = 'black' if lin @ [.2126, .7152, .0722] > .179 else 'white'
            else:
                ink = 'white' if value >= 57 else '#0a2839'
            ax.text(x, y, f'{value:.1f}', va='center', ha='center', fontsize=8.85, color=ink)
    save(fig, output, 480)


X = np.linspace(0., 1., 501)


def density(values, h=0.04):
    """Gaussian kernels reflected across both boundaries and normalized on [0, 1]."""
    centers = np.concatenate((values, -values, 2 - values))
    y = np.exp(-0.5 * ((X[:, None] - centers) / h)**2).sum(axis=1)
    return y / np.trapezoid(y, X)


def plot_similarity(common, output):
    """Figure S2: one top-ranked match per successful run, not a seed mean."""
    hits = common.loc[common.success]
    assert common.success.equals(common.top1_similarity.notna())
    assert hits.top1_similarity.between(0, 1).all()
    values = {key: group.top1_similarity.to_numpy()
              for key, group in hits.groupby(['task', 'method'])}
    order = [tasks[i] for i in (0, 7, 8, 2, 4, 6, 1, 3, 5)]
    colors = ['#006c70', '#a74610', '#755091', '#336ca5', '#435466']
    curves = {key: density(v) for key, v in values.items()}
    height = 0.90 / max(y.max() for y in curves.values())  # Same scale throughout.
    ink = '#172f3e'
    fig, axes = plt.subplots(3, 3, figsize=(7.5, 6.55))
    fig.subplots_adjust(left=.162, right=.951, top=.946, bottom=.092,
                        hspace=.415, wspace=.318)
    for j, (ax, task) in enumerate(zip(axes.flat, order)):
        ax.set(xlim=(0, 1), ylim=(-.09, 5.0), yticks=[])
        ax.set_xticks([0, .25, .5, .75, 1], ['0', '0.25', '0.5', '0.75', '1'])
        ax.tick_params(axis='x', length=0, pad=3, labelsize=8.5, colors=ink)
        ax.spines[:].set_visible(False)
        ax.grid(axis='x', color='#dfe6ea', linewidth=.55)
        ax.set_axisbelow(True)
        ax.set_title(task.replace('-', '−'), fontsize=10.25, color=ink, weight='bold', pad=6)
        ax.text(1.155, 5.1, 'n', ha='right', va='bottom', fontsize=9,
                color=ink, fontstyle='italic')
        for i, (method, label, color) in enumerate(zip(names, labels, colors)):
            key = task, method
            y, base = curves[key] * height, 4 - i
            median = np.median(values[key])
            ax.axhline(base, lw=.5, color='#afc1cb')
            ax.fill_between(X, base, base+y, color=color, alpha=.32, lw=0)
            ax.plot(X, base+y, color=color, lw=1.18)
            ax.vlines(median, base-.035, base+np.interp(median, X, y)+.06,
                      color='#111111', lw=1.45, zorder=4)
            if j % 3 == 0:
                ax.text(-.055, base+.28, label, ha='right', va='center',
                        color=ink, fontsize=9.15)
            ax.text(1.155, base+.28, str(len(values[key])), ha='right',
                    va='center', color=ink, fontsize=8.6)
    fig.text(.56, .012, 'Tanimoto similarity to the parent', ha='center',
             va='bottom', fontsize=10.5, color=ink)
    save(fig, output, 480)


def write_figures(common, budget, *, edition='print'):
    """Generate one complete set. The two archival PNG modes are optional."""
    folder = HERE / {'print': 'artwork', 'png': 'figures', 'earlier': 'figures_earlier'}[edition]
    press = edition == 'print'
    numbers = ['1', '2', '3', 'S1'] + (['S2'] if edition != 'earlier' else [])
    full_k = budget[budget.panel == 'Full (50)']
    common_k = budget[budget.panel == 'Common (48)']
    with TemporaryDirectory(dir=HERE) as tmp, plt.ioff(), plt.rc_context(plt.rcParamsDefault):
        paths = {n: Path(tmp) / (f'Fig{n}.tif' if press else f'Figure_{n}.png') for n in numbers}
        plot_limits(full_k, paths['S1'])
        if edition == 'earlier':
            plot_structures(common, paths['1'], earlier=True)
            plot_limits(common_k, paths['2'])
            figure(common, paths['3'])
        else:
            with plt.rc_context({'font.size': 8.8, 'axes.titleweight': 'semibold',
                                 'text.color': '#132c3c', 'axes.axisbelow': True,
                                 'xtick.color': '#243843', 'ytick.color': '#243843',
                                 **{f'axes.spines.{side}': False
                                    for side in ['top', 'bottom', 'left', 'right']}}):
                plot_curves(common_k, common, paths['1'])
                plot_tasks(common, paths['2'])
            plot_structures(common, paths['3'])
            plot_similarity(common, paths['S2'])
        if set(Path(tmp).iterdir()) != set(paths.values()):
            raise RuntimeError('Incomplete figure set; no files published.')
        if press:
            for path in paths.values():
                verify(path)
        folder.mkdir(exist_ok=True)
        for path in paths.values():
            path.replace(folder / path.name)
    return folder


if __name__ == '__main__':
    plt.switch_backend('Agg')
    parser = ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument('--png', action='store_const', dest='edition', const='png',
                         help='Rebuild the five original Word PNGs instead of the print TIFFs.')
    options.add_argument('--earlier', action='store_const', dest='edition', const='earlier',
                         help='Rebuild the four PNGs from the earlier manuscript instead.')
    parser.set_defaults(edition='print')
    args = parser.parse_args()
    data = panels()
    out = write_figures(data['Common (48)'], budgets(data), edition=args.edition)
    print(f"Saved {4 if args.edition == 'earlier' else 5} figures in {out}")

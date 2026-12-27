"""Rebuild the manuscript and SI figures from the frozen evaluation rows."""
from argparse import ArgumentParser
from tempfile import TemporaryDirectory
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.path import Path as MarkerPath
import numpy as np

from artwork import save, verify
from report import HERE, LIMITS, budgets, figure, labels, names, panels, tasks, write_table_s3
from structures import plot_structures


# Consistent encodings across the common-panel plots.
COLORS = ['#007B62', '#C84D04', '#995099', '#236FC1', '#293441']
MARKERS = 'os^vD'


def final_summary(common):
    """Means per parent and request, not a sum of nine candidate pools."""
    cols = ['n_unique', 'success', 'strict_success']
    cells = common.groupby(['method', 'parent_id', 'task'])[cols].mean()
    assert cells.notna().all().all() and cells.groupby(level=0).size().eq(48 * 9).all()
    means = cells.groupby(level=0).mean().loc[names]
    means[['success', 'strict_success']] *= 100
    return means


def plot_final(common, output):
    """Figure 1: eligible pool sizes and final rates for the same 48 parents."""
    data = final_summary(common)
    fig, (pool, rate) = plt.subplots(1, 2, figsize=(174/25.4, 100/25.4))
    fig.subplots_adjust(left=.193, right=.967, bottom=.171, top=.812, wspace=.18)
    ink = '#1A2F3C'
    for ax, title in zip((pool, rate), ('a   Candidate pool size', 'b   Final success rates')):
        ax.set_title(title, loc='left', pad=31, fontsize=11)
        ax.set_ylim(4.53, -.65)
        ax.set_yticks(range(5), labels if ax is pool else [])
        ax.tick_params(length=0, labelsize=9, pad=6)
        ax.grid(axis='x', color='#D2DFE4', lw=.55)
        for y in (1, 3):
            ax.axhspan(y-.5, y+.5, color='#F2F6F8', lw=0, zorder=-1)
    pool.set_xscale('log')
    pool.set_xlim(100, 10000)
    pool.set_xticks([100, 300, 1000, 3000, 10000], ['100', '300', '1,000', '3,000', '10,000'])
    pool.minorticks_off()
    pool.set_xlabel('Unique eligible products (log scale)', fontsize=9, labelpad=8)
    rate.set_xlim(0, 100)
    rate.set_xticks(range(0, 101, 20))
    rate.set_xlabel('Mean parent success (%)', fontsize=9, labelpad=8)
    key = [Line2D([], [], marker='o', ls='none', ms=5, mew=1.3, color=ink,
                  mfc=face, label=lab) for face, lab in [(ink, 'Success'), ('white', 'Strict success')]]
    rate.legend(handles=key, loc='lower left', bbox_to_anchor=(0, 1.012), borderaxespad=0,
                ncol=2, frameon=False, fontsize=8.8, handlelength=1, handletextpad=.4)
    for i, (count, success, strict) in enumerate(data.to_numpy()):
        c = COLORS[i]
        point = dict(marker=MARKERS[i], ms=6.2, mew=1.35, mec=c, ls='none', zorder=3)
        pool.plot(count, i, mfc=c, **point)
        left = count > 3000
        pool.annotate(f'{count:,.1f}', (count, i), xytext=(-8 if left else 8, 0),
                      textcoords='offset points', va='center', ha='right' if left else 'left',
                      color=ink, fontsize=9)
        rate.plot([strict, success], [i, i], color=c, lw=1.5)
        for x, face in ((strict, 'white'), (success, c)):
            rate.plot(x, i, mfc=face, **point)
            rate.annotate(f'{x:.2f}', (x, i), xytext=(0, 6), textcoords='offset points',
                          va='bottom', ha='center', color=ink, fontsize=8.6)
    save(fig, output, 480)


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


def rate_intervals(common):
    """Pointwise intervals for Fig. 2; use the same parent draws as Table 3."""
    cols = [f'{mode}_{k}' for mode in ('prefix', 'random') for k in LIMITS]
    keys = cols + ['strict_' + c for c in cols]
    # All nine requests and all observed seeds travel with a sampled parent.
    by_parent = common.groupby(['method', 'parent_id'])[keys].mean()
    parents = sorted(common.parent_id.unique())
    n = len(parents)
    assert n == 48 and common.groupby(['method', 'seed', 'parent_id']).size().eq(9).all()
    draw = np.random.default_rng(20261222).integers(n, size=(20_000, n))
    estimates = {}
    for method in names:
        x = by_parent.loc[method].loc[parents].to_numpy() * 100
        samples = x[draw].mean(axis=1)
        bounds = np.quantile(samples, [.025, .975], axis=0)
        for key, mean, lo, hi in zip(keys, x.mean(axis=0), *bounds):
            estimates[method, key] = (mean, lo, hi)
    return estimates


def plot_curves(common, output):
    """Figure 2: each panel compares the same five settings at four fixed K values."""
    rates = rate_intervals(common)
    colors, marks = COLORS, MARKERS
    ink = '#1A2F3C'
    fig, axes = plt.subplots(2, 1, figsize=(174/25.4, 225/25.4))
    fig.subplots_adjust(left=.105, right=.985, top=.865, bottom=.072, hspace=.285)

    methods = [Line2D([], [], color=c, marker=m, lw=1.5, ms=5.2, label=lab)
               for c, m, lab in zip(colors, marks, labels)]
    fig.legend(handles=methods, ncol=5, loc='upper center', bbox_to_anchor=(.5, .994),
               frameon=False, fontsize=9.4, handlelength=1.75, handletextpad=.55,
               borderaxespad=.1, columnspacing=1.5)
    bar = MarkerPath([(-.33, -.5), (.33, -.5), (0, -.5), (0, .5), (-.33, .5), (.33, .5)])
    measures = [
        Line2D([], [], color=ink, lw=1.4, label='Success'),
        Line2D([], [], color=ink, lw=1.4, ls='--', label='Strict success'),
        Line2D([], [], marker=bar, color=ink, ls='none', mfc='none', ms=9, label='95% CI')]
    fig.legend(handles=measures, ncol=3, loc='upper center', bbox_to_anchor=(.5, .959),
               frameon=False, fontsize=9.35, handlelength=2.5, columnspacing=2.1)
    fig.add_artist(Line2D([.022, .985], [.918, .918], transform=fig.transFigure,
                          color='#B6C7CE', lw=.6))

    x = np.arange(len(LIMITS))
    # Horizontal separation only: the five estimates at each tick use the same K.
    offsets = np.linspace(-.138, .138, len(names))
    halo = [patheffects.withStroke(linewidth=2.3, foreground='white')]
    for ax, key, title in zip(axes, ('prefix', 'random'),
                              ('a   First K outputs', 'b   Random draws from the final pool')):
        ax.set_title(title, loc='left', fontsize=11.5, pad=9)
        ax.set(xlim=(-.30, len(x)-.70), ylim=(-2, 100))
        ax.set_yticks(range(0, 101, 10))
        ax.set_ylabel('Mean success rate (%)', fontsize=10, labelpad=7)
        ax.set_xticks(x, [f'{k:,}' for k in LIMITS])
        ax.tick_params(axis='both', labelsize=9, length=0, pad=5)
        ax.grid(axis='y', lw=.5, color='#D1DCE1')
        for center in x:
            ax.axvspan(center-.19, center+.19, color='#F2F6F8', lw=0, zorder=-1)
        for i, method in enumerate(names):
            for strict in (False, True):
                col = ('strict_' if strict else '') + key
                y, lo, hi = np.array([rates[method, f'{col}_{k}'] for k in LIMITS]).T
                c = colors[i]
                ax.plot(x+offsets[i], y, color=c, lw=1.35, ls='--' if strict else '-', zorder=2)
                _, caps, bars = ax.errorbar(x+offsets[i], y, yerr=[y-lo, hi-y], fmt='none',
                                            ecolor=c, capsize=2.2, capthick=1, elinewidth=1, zorder=3)
                for item in (*caps, *bars):
                    item.set_path_effects(halo)
                ax.plot(x+offsets[i], y, ls='none', marker=marks[i], ms=4.3, mew=1, mec=c,
                        mfc='white' if strict else c, zorder=4, path_effects=halo)
    axes[1].set_xlabel('Limit, K', fontsize=10, labelpad=6)
    save(fig, output, 480)


def plot_tasks(common, output):
    """Figure 3: requested and strict success within the first 100 reported rows."""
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


def write_figures(common, budget, *, edition='print'):
    """Generate one complete set. Use PNG previews or the earlier set only on request."""
    folder = HERE / {'print': 'artwork', 'png': 'figures', 'earlier': 'figures_earlier'}[edition]
    press = edition == 'print'
    numbers = ['1', '2', '3', 'S1'] if edition == 'earlier' else ['1', '2', '3', '4', 'S1']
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
                plot_final(common, paths['1'])
                plot_curves(common, paths['2'])
                plot_tasks(common, paths['3'])
            plot_structures(common, paths['4'])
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
                         help='Generate five PNG previews instead of the print TIFFs.')
    options.add_argument('--earlier', action='store_const', dest='edition', const='earlier',
                         help='Rebuild the four PNGs from the earlier manuscript instead.')
    parser.set_defaults(edition='print')
    args = parser.parse_args()
    data = panels()
    out = write_figures(data['Common (48)'], budgets(data), edition=args.edition)
    if args.edition == 'print':
        write_table_s3(data['Common (48)'])
    count = 4 if args.edition == 'earlier' else 5
    print(f"Saved {count} figures in {out}" + (" and Table S3 in publication/" if args.edition == 'print' else ""))

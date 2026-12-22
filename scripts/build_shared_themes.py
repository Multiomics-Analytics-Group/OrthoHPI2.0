'''
The host orthologous groups most parasites reach and the processes most parasites are enriched
for, in one figure over the parasites of one host, grouped by theme. The themes are the
clusters of build_parasite_go_themes, some merged (THEMES). A host group of the shared groups
figure (build_shared_ogs_blocks) joins a theme when at least --min-cover of the host proteins
reached in it are reached in the theme's processes, and its proteins are in at least two of
them. Each theme shows its groups as heatmap rows, then up to
--per-theme of its processes as dot rows, skipping a process that largely repeats one shown.
The groups that join no theme follow in their own block: those common to both lifestyles and
reached by at least --other-min parasites, and those named in OTHER_GROUPS.
Reads paper/tables/shared_ogs_blocks.csv, paper/tables/parasite_go_themes.csv and
paper/tables/parasite_go_enriched.csv. Writes paper/tables/shared_themes.csv (the rows) and
paper/figures/shared_themes.svg/.png.
'''
import argparse
import os
import sys
import textwrap

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.transforms import blended_transform_factory
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, 'app')]

import utils
import web_utils
from scripts import build_shared_ogs, figure_style
from scripts.build_parasite_go_common import LIFESTYLES
from scripts.build_parasite_go_themes import reached
from scripts.build_shared_ogs import (CELL_CAP, CELL_SCALE, LIFESTYLE_COLORS, LOC_COLORS, LOC_NONE,
                                      UNREACHABLE)
from scripts.build_shared_ogs_blocks import reached_localisation

# the themes of the figure, in order: {title: the clusters of build_parasite_go_themes in it}
THEMES = {
    'Extracellular matrix adhesion': ['Cell–matrix adhesion and integrins'],
    'Lipids and lipoproteins': ['Lipoprotein remodelling and phospholipases', 'Sterol metabolism'],
    'Membrane fusion': ['Endolysosomal transport and fusion', 'SNARE-mediated exocytosis'],
    'Autophagy': ['Autophagy and starvation response'],
}
OTHER = 'Others'
# groups that join no theme but the text discusses, shown though not common to both lifestyles
OTHER_GROUPS = ['KOG1480']  # netrin receptors UNC5
DOT_COLOR = '#b35806'
LABEL_CHARS = 42
BLOCK_GAP = 1.3
LOC_WIDTH = 1
LOC_GAP = 0.3


def assign_groups(groups, edges, processes, proteins, min_cover):
    '''{group: theme} for the groups whose reached proteins the theme's processes cover.'''
    out = {}
    for group in groups:
        targets = set(edges.loc[edges['group2'] == group, 'target'])
        best, score = None, 0
        for theme, terms in processes.items():
            covered = set().union(*(proteins[t] for t in terms))
            share = len(targets & covered) / len(targets)
            spread = sum(bool(targets & proteins[t]) for t in terms)
            if share >= min_cover and spread >= 2 and share > score:
                best, score = theme, share
        if best:
            out[group] = best

    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', default='config.yml')
    parser.add_argument('--data-dir', default='data')
    parser.add_argument('--host', type=int, default=9606, help='host taxid (default: human)')
    parser.add_argument('--groups', default='paper/tables/shared_ogs_blocks.csv')
    parser.add_argument('--themes', default='paper/tables/parasite_go_themes.csv')
    parser.add_argument('--enriched', default='paper/tables/parasite_go_enriched.csv')
    parser.add_argument('--min-cover', type=float, default=0.5)
    parser.add_argument('--per-theme', type=int, default=2, help='processes shown per theme')
    parser.add_argument('--other-min', type=int, default=28,
                        help='parasites that must reach a group of no theme for it to be shown')
    parser.add_argument('--table', default='paper/tables/shared_themes.csv')
    parser.add_argument('--figure', default='paper/figures/shared_themes',
                        help='output path without extension')
    args = parser.parse_args()

    figure_style.apply()
    config = utils.read_config(filepath=args.config)
    parasites = config['parasites']
    predictions = pd.read_parquet(os.path.join(args.data_dir, 'predictions.parquet'))
    _, edges = build_shared_ogs.count_ogs(config, predictions, args.host)
    groups = pd.read_csv(args.groups, keep_default_na=False)
    clusters = pd.read_csv(args.themes)
    enriched = pd.read_csv(args.enriched)
    backgrounds = {l: web_utils.go_background(args.data_dir, (str(args.host),), l) for l in LIFESTYLES}
    members = utils.go_term_members(backgrounds.values())
    testable = {l: set(utils.testable_terms(utils.prepare_go_background(b))) for l, b in backgrounds.items()}

    # the processes of each theme, the most widespread over both lifestyles first
    genera = pd.Series([l for l, _ in {(parasites[t]['lifestyle'], parasites[t]['label'].split()[0])
                                       for t in set(enriched['taxid'])}]).value_counts()
    clusters = clusters.assign(mean_share=(clusters['intracellular_genera'] / genera['intracellular']
                                           + clusters['extracellular_genera'] / genera['extracellular']) / 2)
    clusters = clusters.assign(size=clusters['go_id'].map(lambda t: len(members[t])))
    # on a tie the more specific process
    clusters = clusters.sort_values(['mean_share', 'size'], ascending=[False, True])
    processes = {theme: list(clusters.loc[clusters['theme'].isin(parts), 'go_id'])
                 for theme, parts in THEMES.items()}
    proteins = reached(enriched, [t for terms in processes.values() for t in terms])
    theme_of = assign_groups(groups['orthologous_group'], edges, processes, proteins, args.min_cover)

    # rows: (theme, kind, id), kind 'group' or 'process'
    rows = []
    for theme in THEMES:
        own = groups[groups['orthologous_group'].map(theme_of) == theme]
        rows += [(theme, 'group', g) for g in own.sort_values('parasites', ascending=False)['orthologous_group']]
        shown = utils.first_distinct_terms(processes[theme], members, args.per_theme)
        rows += [(theme, 'process', t) for t in shown]
    other = groups[~groups['orthologous_group'].isin(theme_of)
                   & (((groups['block'] == 'Common to both lifestyles') & (groups['parasites'] >= args.other_min))
                      | groups['orthologous_group'].isin(OTHER_GROUPS))]
    rows += [(OTHER, 'group', g) for g in other.sort_values('parasites', ascending=False)['orthologous_group']]

    family = dict(zip(groups['orthologous_group'], groups['family']))
    term = enriched.drop_duplicates('go_id').set_index('go_id')['go_term']
    pd.DataFrame([{'theme': th, 'kind': kind, 'id': i,
                   'name': family[i] if kind == 'group' else term[i]} for th, kind, i in rows]
                 ).to_csv(args.table, index=False)
    print(f'Wrote {args.table}: ' + ', '.join(
        f"{th}: {sum(1 for r in rows if r[0] == th and r[1] == 'group')} groups, "
        f"{sum(1 for r in rows if r[0] == th and r[1] == 'process')} processes"
        for th in [*THEMES, OTHER]))

    # columns as in the shared groups figure
    taxids = sorted({int(t) for t in edges['taxid1']},
                    key=lambda t: (list(LIFESTYLE_COLORS).index(parasites[t]['lifestyle']),
                                   list(config['parasite_groups']).index(parasites[t]['group']),
                                   parasites[t]['label']))
    col_of = {t: i for i, t in enumerate(taxids)}
    n_cols = len(taxids)
    labels = [textwrap.fill(family[i] if kind == 'group' else term[i], LABEL_CHARS) for _, kind, i in rows]
    ys = figure_style.row_positions(labels, figure_style.DENSE_ROW)
    titles, theme_start = [], 0
    for k, (theme, _, _) in enumerate(rows):
        if k == 0 or rows[k - 1][0] != theme:
            ys[k:] = [y + BLOCK_GAP for y in ys[k:]]
            titles.append((theme, ys[k] - 1))

    header, legend_h = 1.2, 1.5
    height = figure_style.DENSE_ROW * (ys[-1] + 1) + header + legend_h
    fig, ax = plt.subplots(figsize=(figure_style.WIDTH, height))
    left = 0.335
    fig.subplots_adjust(left=left, right=0.985, top=1 - header / height, bottom=legend_h / height)

    cmap = LinearSegmentedColormap.from_list('proteins', CELL_SCALE)
    norm = LogNorm(vmin=1, vmax=CELL_CAP)
    cells = edges.groupby(['group2', 'taxid1'])['source'].nunique()
    unreachable = dict(zip(groups['orthologous_group'], groups['unreachable']))
    localisation = reached_localisation(args.data_dir, edges, [i for _, kind, i in rows if kind == 'group'])
    dots = enriched[enriched['go_id'].isin([i for _, kind, i in rows if kind == 'process'])]
    dot_size = lambda n: 3 + 1.0 * n
    for (theme, kind, i), y in zip(rows, ys):
        if kind == 'group':
            for t, x in col_of.items():
                n = cells.get((i, str(t)))
                if n:
                    ax.add_patch(Rectangle((x - 0.5, y - 0.5), 1, 1, edgecolor='white', linewidth=0.5,
                                           facecolor=cmap(norm(min(n, CELL_CAP)))))
            lost = [l.strip() for l in unreachable[i].split(',') if l.strip()]
            ax.add_patch(Rectangle((-0.5 - LOC_GAP - LOC_WIDTH, y - 0.5), LOC_WIDTH, 1, edgecolor='white',
                                   linewidth=0.5, clip_on=False,
                                   facecolor=LOC_COLORS[localisation.get(i, LOC_NONE)]))
        else:
            ax.axhline(y, color='#eeeeee', linewidth=0.5, zorder=0)
            own = dots[dots['go_id'] == i]
            ax.scatter([col_of[t] for t in own['taxid']], [y] * len(own),
                       s=dot_size(own['n_proteins'].clip(upper=60)), color=DOT_COLOR, linewidths=0, zorder=3)
            lost = [l for l in LIFESTYLES if i not in testable[l]]
        for lifestyle in lost:
            own_cols = [x for t, x in col_of.items() if parasites[t]['lifestyle'] == lifestyle]
            ax.add_patch(Rectangle((min(own_cols) - 0.5, y - 0.5), len(own_cols), 1, **UNREACHABLE))

    ax.set_xlim(-0.5, n_cols - 0.5)
    ax.set_ylim(ys[-1] + 0.6, -0.6)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, linespacing=1.05)
    for tick, (_, kind, _) in zip(ax.get_yticklabels(), rows):
        if kind == 'process':
            tick.set_color('#7a3d04')
    ax.set_xticks(range(n_cols))
    ax.set_xticklabels([figure_style.short_name(parasites[t]['label']) for t in taxids], rotation=90,
                       style='italic')
    cell_pt = fig.get_figwidth() * (0.985 - left) / n_cols * 72
    ax.tick_params(length=0)
    ax.tick_params(axis='y', pad=2 + (LOC_GAP + LOC_WIDTH) * cell_pt)
    for side in ax.spines.values():
        side.set_visible(False)
    ax.xaxis.tick_top()
    for title, y in titles:
        ax.text(0.01, y, title, ha='left', va='center', fontweight='bold', clip_on=False,
                transform=blended_transform_factory(fig.transFigure, ax.transData))
    strip = 0.085 / figure_style.DENSE_ROW
    for i, t in enumerate(taxids):
        p = parasites[t]
        ax.add_patch(Rectangle((i - 0.5, -0.6 - strip), 1, strip * 0.8, color=config['parasite_groups'][p['group']],
                               linewidth=0, clip_on=False))
        ax.add_patch(Rectangle((i - 0.5, -0.6 - 2 * strip), 1, strip * 0.8,
                               color=LIFESTYLE_COLORS[p['lifestyle']], linewidth=0, clip_on=False))
    ax.tick_params(axis='x', pad=4 + 2 * 0.085 * 72)

    # legends: a row of keys under the matrix
    taxa = [Patch(color=c, label=g) for g, c in config['parasite_groups'].items()
            if any(parasites[t]['group'] == g for t in taxids)]
    lifestyles = [Patch(color=c, label=l) for l, c in LIFESTYLE_COLORS.items()]
    shown = [c for c in LOC_COLORS if c in set(localisation.values())]
    kinds = [Patch(facecolor=CELL_SCALE[2], label='host orthologous group'),
             Line2D([], [], ls='', marker='o', color=DOT_COLOR, ms=np.sqrt(dot_size(20)),
                    label='enriched process'),
             Patch(label='out of reach of the lifestyle', **UNREACHABLE)]
    used = figure_style.stack_legends(fig, left=0.01, bottom=0.02, blocks=[
        ('Rows', kinds, 3), ('Taxonomic group', taxa, 4), ('Localisation of the members reached (DeepLoc)',
                                                             [Patch(color=LOC_COLORS[c], label=c) for c in shown], 5)])
    fig.legend(handles=lifestyles, title='Lifestyle', loc='lower left', ncol=2, frameon=False, handlelength=0.9,
               alignment='left', bbox_to_anchor=(0.7, (used - 0.45) / height), title_fontsize=figure_style.FONT)
    key = fig.add_axes([0.72, (used - 0.7) / height, 0.22, 0.07 / height])
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=key, orientation='horizontal')
    bar.set_ticks([1, 2, 5, 10, CELL_CAP], labels=['1', '2', '5', '10', f'{CELL_CAP}+'])
    bar.minorticks_off()
    bar.set_label('Parasite proteins', labelpad=2)
    bar.ax.xaxis.set_label_position('top')
    bar.outline.set_visible(False)
    sizes = [Line2D([], [], ls='', marker='o', color=DOT_COLOR, ms=np.sqrt(dot_size(n)), label=str(n))
             for n in (5, 20, 60)]
    fig.legend(handles=sizes, title='Annotated host proteins', loc='lower left', ncol=3, frameon=False,
               handlelength=0.9, alignment='left', bbox_to_anchor=(0.7, -0.03 / height),
               title_fontsize=figure_style.FONT)
    print(f'legend height {used:.2f} in, figure {height:.2f} in, {len(rows)} rows')
    for ext in ('svg', 'png'):
        fig.savefig(f'{args.figure}.{ext}', dpi=300)
    print(f'Wrote {args.figure}.svg and .png')

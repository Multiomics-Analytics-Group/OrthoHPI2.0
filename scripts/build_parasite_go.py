'''
The host processes the parasites of one host reach. For each parasite, the GO biological
processes over-represented among its predicted host interactors are tested as the app
tests them: one-sided Fisher's exact test against the host proteins of the parasite's
lifestyle the pipeline passed (web_utils.go_background), Benjamini-Hochberg corrected. Each
parasite contributes its most significant processes as rows, skipping a process whose
host proteins largely repeat one already shown, and the rows are clustered by the
parasites they are enriched for.
Writes paper/tables/parasite_go.csv (every process enriched for every parasite, and
whether it is a row of the figure) and paper/figures/parasite_go.svg/.png (the dot
matrix).
'''
import argparse
import os
import sys
import textwrap

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, 'app')]

import utils
import web_utils
from scripts import figure_style

LIFESTYLE_COLORS = {'intracellular': '#3d3d3d', 'extracellular': '#c7c7c7'}
# the colour ramp of the app's enrichment figures
GO_SEQUENTIAL = ['#bcdcec', '#7fc0dd', '#3f9fca', '#2b8cbe', '#12587d', '#08324a']
# process names wrap onto lines of at most this many characters
LABEL_CHARS = 44
# the left margin, a figure fraction, that the wrapped names take
LEFT = 0.37
# how a process that cannot be tested in a lifestyle is drawn
UNTESTED = {'facecolor': '#f0f0f0', 'edgecolor': '#c4c4c4', 'hatch': '////', 'linewidth': 0}
# the ring of a process a parasite reaches but is not enriched for
RING = '#9a9a9a'
# the rows a block's title takes above the block
BLOCK_GAP = 1.4


def enrich(config, data_dir, predictions, host, min_score):
    '''Every process tested for every parasite of the host, one row per parasite and term.'''
    edges = predictions[(predictions['taxid2'] == str(host))
                        & (predictions['weight'].astype(float) >= min_score)]
    backgrounds, tests = {}, []
    for taxid, rows in edges.groupby('taxid1'):
        lifestyle = web_utils.parasite_lifestyle(config, taxid)
        if lifestyle not in backgrounds:
            backgrounds[lifestyle] = web_utils.go_background(data_dir, (str(host),), lifestyle)
        test = utils.calculate_enrichment(set(rows['target']), backgrounds[lifestyle])
        if not test.empty:
            tests.append(test.drop(columns=['B', 'C', 'D'])
                         .rename(columns={'A': 'n_proteins'})
                         .assign(taxid=int(taxid), lifestyle=lifestyle))

    return pd.concat(tests, ignore_index=True), backgrounds


def draw(config, enriched, rows, columns, backgrounds, output_stem, blocks=(), reached=None):
    '''
    The dot matrix; `blocks` is [(title, rows in it)], in the order of `rows`, to title groups of
    rows. `reached` holds the tests of the processes that are not enriched (taxid, go_id,
    n_proteins), drawn as rings, so that a parasite reaching a process apart from enriched for
    it shows.
    '''
    figure_style.apply()
    parasites = config['parasites']
    taxon_colors = config['parasite_groups']
    col_of = {t: i for i, t in enumerate(columns)}
    names = dict(zip(enriched['go_id'], enriched['go_term']))

    dots = enriched[enriched['go_id'].isin(rows)].copy()
    odds = dots['odds_ratio'].astype(float)
    cap = odds[np.isfinite(odds)].max()
    # an infinite ratio is drawn at the largest finite one
    dots['log_odds'] = np.log2(odds.where(np.isfinite(odds), cap).clip(lower=1))

    labels = [textwrap.fill(names[r], LABEL_CHARS) for r in rows]
    ys = figure_style.row_positions(labels, figure_style.DENSE_ROW)
    titles, start = [], 0
    for title, n in blocks:
        ys[start:] = [y + BLOCK_GAP for y in ys[start:]]
        titles.append((title, ys[start] - 1))
        start += n
    y_of = dict(zip(rows, ys))
    n_cols = len(columns)
    fig, ax = plt.subplots(figsize=(figure_style.WIDTH, figure_style.DENSE_ROW * (ys[-1] + 1) + 1.98))
    cmap = LinearSegmentedColormap.from_list('go', GO_SEQUENTIAL)
    norm = Normalize(vmin=0, vmax=np.ceil(dots['log_odds'].max()))
    # the area of a dot grows with the proteins annotated
    size = lambda n: 4 + 1.1 * n
    points = ax.scatter([col_of[t] for t in dots['taxid']], [y_of[r] for r in dots['go_id']],
                        s=size(dots['n_proteins'].clip(upper=60)), c=dots['log_odds'],
                        cmap=cmap, norm=norm, linewidths=0, zorder=3)
    if reached is not None:
        rings = reached[reached['go_id'].isin(rows) & reached['taxid'].isin(col_of)]
        ax.scatter([col_of[t] for t in rings['taxid']], [y_of[r] for r in rings['go_id']],
                   s=size(rings['n_proteins'].clip(upper=60)), facecolors='none', edgecolors=RING,
                   linewidths=0.6, zorder=2)
    # a process outside the term size limits in a lifestyle's pool cannot be enriched there
    for lifestyle, background in backgrounds.items():
        testable = set(utils.testable_terms(utils.prepare_go_background(background)))
        own = [col_of[t] for t in columns if parasites[t]['lifestyle'] == lifestyle]
        for row in rows:
            if row not in testable:
                ax.add_patch(Rectangle((min(own) - 0.5, y_of[row] - 0.5), max(own) - min(own) + 1, 1,
                                       **UNTESTED))
    ax.set_xlim(-0.6, n_cols - 0.4)
    ax.set_ylim(ys[-1] + 0.6, -0.6)
    ax.set_yticks(ys)
    ax.set_yticklabels(labels, linespacing=1.05)
    ax.set_xticks(range(n_cols))
    ax.set_xticklabels([figure_style.short_name(parasites[t]['label']) for t in columns],
                       rotation=90, style='italic')
    ax.tick_params(length=0, pad=2)
    ax.grid(color='#eeeeee', linewidth=0.5)
    ax.set_axisbelow(True)
    for side in ax.spines.values():
        side.set_visible(False)
    ax.xaxis.tick_top()
    for title, y in titles:
        ax.text(-0.9, y, title, ha='right', va='center', fontweight='bold', clip_on=False)

    # two strips over the columns: lifestyle, then taxonomic group
    strip = 0.55
    for i, t in enumerate(columns):
        p = parasites[t]
        ax.add_patch(Rectangle((i - 0.5, -0.6 - 2 * strip), 1, strip * 0.8,
                               color=LIFESTYLE_COLORS[p['lifestyle']], linewidth=0, clip_on=False))
        ax.add_patch(Rectangle((i - 0.5, -0.6 - strip), 1, strip * 0.8,
                               color=taxon_colors[p['group']], linewidth=0, clip_on=False))
    ax.tick_params(axis='x', pad=2 + 2 * strip * figure_style.DENSE_ROW * 72)

    groups = [Patch(color=color, label=group) for group, color in taxon_colors.items()
              if any(parasites[t]['group'] == group for t in columns)]
    lifestyles = [Patch(color=color, label=lifestyle) for lifestyle, color in LIFESTYLE_COLORS.items()]
    sizes = [Line2D([], [], linestyle='', marker='o', color='#7fc0dd',
                    markersize=np.sqrt(size(n)), label=str(n)) for n in (5, 20, 60)]
    # the keys take the full width: the colour key sits beside the taxonomic groups and
    # the size key under it, beside the lifestyles
    legends = figure_style.stack_legends(fig, left=0.01, blocks=[
        ('Taxonomic group', groups), ('Lifestyle', lifestyles)])
    height = fig.get_figheight()
    blanks = [Patch(label='Term size outside the limits', **UNTESTED)]
    if reached is not None:
        blanks = [Patch(label='not testable', **UNTESTED)]
        blanks.insert(0, Line2D([], [], linestyle='', marker='o', markerfacecolor='none',
                                markeredgecolor=RING, markeredgewidth=0.6, markersize=np.sqrt(size(20)),
                                label='proteins reached'))
    fig.legend(handles=blanks, ncol=len(blanks), columnspacing=1.0,
               title='Not enriched' if reached is not None else 'Not testable in this lifestyle', loc='lower left', frameon=False, handlelength=0.9,
               alignment='left', bbox_to_anchor=(0.33, 0.02 / height),
               title_fontsize=figure_style.FONT)
    fig.legend(handles=sizes, title='Annotated host proteins', loc='lower left',
               ncol=len(sizes), frameon=False, handlelength=0.9, columnspacing=1.2,
               alignment='left', bbox_to_anchor=(0.705, 0.02 / height),
               title_fontsize=figure_style.FONT)
    fig.subplots_adjust(left=LEFT, right=0.98, top=1 - 1.15 / height,
                        bottom=(legends + 0.13) / height)
    key = fig.add_axes([0.72, (legends - 0.2) / height, 0.22, 0.07 / height])
    colorbar = fig.colorbar(points, cax=key, orientation='horizontal')
    colorbar.set_label('log$_2$ odds ratio', labelpad=2)
    colorbar.ax.xaxis.set_label_position('top')
    colorbar.outline.set_visible(False)
    for extension in ('svg', 'png'):
        fig.savefig(f'{output_stem}.{extension}', dpi=300)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', default='config.yml')
    parser.add_argument('--data-dir', default='data')
    parser.add_argument('--host', type=int, default=9606, help='host taxid (default: human)')
    parser.add_argument('--min-score', type=float, default=0.35,
                        help='links below this confidence score are left out')
    parser.add_argument('--fdr', type=float, default=0.05)
    parser.add_argument('--per-parasite', type=int, default=2,
                        help='distinct processes each parasite contributes as rows')
    parser.add_argument('--table', default='paper/tables/parasite_go.csv')
    parser.add_argument('--figure', default='paper/figures/parasite_go',
                        help='output path without extension')
    args = parser.parse_args()

    config = utils.read_config(filepath=args.config)
    predictions = pd.read_parquet(os.path.join(args.data_dir, 'predictions.parquet'))
    tested, backgrounds = enrich(config, args.data_dir, predictions, args.host,
                                 args.min_score)
    enriched = tested[tested['fdr_bh'] <= args.fdr]
    parasites = config['parasites']
    # by lifestyle, then taxonomic group, then name, as the similarity figure orders them
    columns = sorted(enriched['taxid'].unique(),
                     key=lambda t: (list(LIFESTYLE_COLORS).index(parasites[t]['lifestyle']),
                                    list(config['parasite_groups']).index(parasites[t]['group']),
                                    parasites[t]['label']))
    members = utils.go_term_members(backgrounds.values())
    rows = utils.cluster_terms(enriched,
                               utils.pick_distinct_terms(enriched, 'taxid', members,
                                                         args.per_parasite),
                               'taxid', columns)

    table = enriched.assign(parasite=enriched['taxid'].map(lambda t: parasites[t]['label']),
                            in_figure=enriched['go_id'].isin(rows))
    table[['parasite', 'taxid', 'lifestyle', 'go_id', 'go_term', 'n_proteins', 'odds_ratio',
           'p_value', 'fdr_bh', 'in_figure', 'nodes']].to_csv(args.table, index=False)
    print(f"Wrote {args.table}: {len(table)} enriched processes over {len(columns)} "
          f"parasites, {table['go_id'].nunique()} distinct")
    draw(config, enriched, rows, columns, backgrounds, args.figure)
    print(f"Wrote {args.figure}.svg and .png: {len(rows)} processes")

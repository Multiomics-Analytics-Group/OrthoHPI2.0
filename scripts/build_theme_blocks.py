'''
The shared groups figure (build_shared_ogs_blocks) and the common processes figure
(build_parasite_go_common) with their rows grouped by theme instead of by lifestyle. The
rows are those of the two figures; the themes are the clusters of build_parasite_go_themes,
merged as build_shared_themes merges them. A process joins the theme of its cluster, and a
host group or a process of no cluster joins the theme whose processes cover at least
--min-cover of the host proteins reached in it, in at least two of them. The rows of no theme
close each figure. Within a theme the rows keep the order of their figure.
Writes paper/tables/shared_ogs_themes.csv and paper/tables/parasite_go_common_themes.csv
(the rows and their theme) and the two figures, paper/figures/shared_ogs_themes.svg/.png and
paper/figures/parasite_go_common_themes.svg/.png, the latter with a ring where a parasite reaches
at least two proteins of a process without being enriched for it.
'''
import argparse
import os
import sys

import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path[:0] = [ROOT, os.path.join(ROOT, 'app')]

import utils
from scripts import build_parasite_go, build_shared_ogs, figure_style
from scripts.build_parasite_go_common import LIFESTYLES
from scripts.build_parasite_go_themes import reached
from scripts.build_shared_ogs_blocks import reached_localisation
from scripts.build_shared_themes import THEMES, assign_groups

OTHER_GROUPS = 'Others'
OTHER_PROCESSES = 'Others'


def by_theme(rows, theme_of, other):
    '''The rows ordered theme by theme, in the order of THEMES, and the blocks [(title, rows in it)].'''
    ordered, blocks = [], []
    for theme in [*THEMES, other]:
        own = [r for r in rows if theme_of.get(r, other) == theme]
        if own:
            ordered += own
            blocks.append((theme, len(own)))

    return ordered, blocks


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--config', default='config.yml')
    parser.add_argument('--data-dir', default='data')
    parser.add_argument('--host', type=int, default=9606, help='host taxid (default: human)')
    parser.add_argument('--groups', default='paper/tables/shared_ogs_blocks.csv')
    parser.add_argument('--processes', default='paper/tables/parasite_go_common.csv')
    parser.add_argument('--themes', default='paper/tables/parasite_go_themes.csv')
    parser.add_argument('--enriched', default='paper/tables/parasite_go_enriched.csv')
    parser.add_argument('--min-cover', type=float, default=0.5)
    parser.add_argument('--min-score', type=float, default=0.35,
                        help='links below this confidence score are left out, as in build_parasite_go_common')
    parser.add_argument('--fdr', type=float, default=0.05)
    parser.add_argument('--groups-out', default='paper/figures/shared_ogs_themes')
    parser.add_argument('--processes-out', default='paper/figures/parasite_go_common_themes')
    args = parser.parse_args()

    figure_style.apply()
    config = utils.read_config(filepath=args.config)
    parasites = config['parasites']
    predictions = pd.read_parquet(os.path.join(args.data_dir, 'predictions.parquet'))
    ogs, edges = build_shared_ogs.count_ogs(config, predictions, args.host)
    groups = pd.read_csv(args.groups, keep_default_na=False)
    processes = pd.read_csv(args.processes)
    clusters = pd.read_csv(args.themes)
    enriched = pd.read_csv(args.enriched)

    # the processes of each theme, and the theme of each process of a cluster
    merged = {part: theme for theme, parts in THEMES.items() for part in parts}
    cluster_theme = {t: merged.get(c) for t, c in zip(clusters['go_id'], clusters['theme']) if merged.get(c)}
    theme_terms = {theme: [t for t, th in cluster_theme.items() if th == theme] for theme in THEMES}
    proteins = reached(enriched, list(set(cluster_theme) | set(processes['go_id'])))

    # the host groups figure
    group_theme = assign_groups(groups['orthologous_group'], edges, theme_terms, proteins, args.min_cover)
    rows, blocks = by_theme(list(groups['orthologous_group']), group_theme, OTHER_GROUPS)
    unreachable = {g: {l.strip() for l in u.split(',') if l.strip()}
                   for g, u in zip(groups['orthologous_group'], groups['unreachable'])}
    table = groups.set_index('orthologous_group').loc[rows].reset_index()
    table.insert(0, 'theme', [group_theme.get(g, OTHER_GROUPS) for g in rows])
    table.drop(columns='block').to_csv(f"paper/tables/{os.path.basename(args.groups_out)}.csv", index=False)
    build_shared_ogs.draw(config, ogs.set_index('orthologous_group').loc[rows].reset_index(), edges,
                          args.groups_out, row=figure_style.DENSE_ROW, blocks=blocks, unreachable=unreachable,
                          localisation=reached_localisation(args.data_dir, edges, rows))
    print(f'Wrote {args.groups_out}.svg and .png: ' + ', '.join(f'{n} {t}' for t, n in blocks))

    # the processes figure: a process of no cluster joins a theme as a host group would
    process_theme = {t: cluster_theme[t] for t in processes['go_id'] if t in cluster_theme}
    for term in processes['go_id']:
        if term in process_theme:
            continue
        targets = proteins[term]
        best = max(THEMES, key=lambda th: len(targets & set().union(*(proteins[t] for t in theme_terms[th]))))
        covered = set().union(*(proteins[t] for t in theme_terms[best]))
        spread = sum(bool(targets & proteins[t]) for t in theme_terms[best])
        if len(targets & covered) / len(targets) >= args.min_cover and spread >= 2:
            process_theme[term] = best
    rows, blocks = by_theme(list(processes['go_id']), process_theme, OTHER_PROCESSES)
    table = processes.set_index('go_id').loc[rows].reset_index()
    table.insert(0, 'theme', [process_theme.get(t, OTHER_PROCESSES) for t in rows])
    table.drop(columns='block').to_csv(f"paper/tables/{os.path.basename(args.processes_out)}.csv", index=False)
    tested, backgrounds = build_parasite_go.enrich(config, args.data_dir, predictions, args.host, args.min_score)
    taxids = {int(t) for t in enriched['taxid']} | {int(t) for t in edges['taxid1']}
    columns = sorted(taxids, key=lambda t: (LIFESTYLES.index(parasites[t]['lifestyle']),
                                            list(config['parasite_groups']).index(parasites[t]['group']),
                                            parasites[t]['label']))
    build_parasite_go.draw(config, enriched, rows, columns, backgrounds, args.processes_out, blocks=blocks,
                           reached=tested[tested['fdr_bh'] > args.fdr])
    print(f'Wrote {args.processes_out}.svg and .png: ' + ', '.join(f'{n} {t}' for t, n in blocks))

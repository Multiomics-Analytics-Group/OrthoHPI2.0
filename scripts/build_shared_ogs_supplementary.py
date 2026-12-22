'''
The supplementary table of the shared host groups: every human orthologous group reached by two
or more parasites (build_shared_ogs), and for the rows of the shared groups figure
(build_theme_blocks) their theme, protein family, genera without the largest parasite group and
the lifestyles that cannot reach them. Those columns are empty for the groups not in the figure.
Writes paper/tables/shared_ogs_supplementary.csv.
'''
import argparse

import pandas as pd

FIGURE_COLUMNS = ['theme', 'family', 'intracellular_genera_without_largest',
                  'extracellular_genera_without_largest', 'unreachable']


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--groups', default='paper/tables/shared_ogs.csv')
    parser.add_argument('--figure-rows', default='paper/tables/shared_ogs_themes.csv')
    parser.add_argument('--table', default='paper/tables/shared_ogs_supplementary.csv')
    args = parser.parse_args()

    # read as text, so that the counts stay integers beside the empty cells
    groups = pd.read_csv(args.groups, dtype=str, keep_default_na=False)
    rows = pd.read_csv(args.figure_rows, dtype=str, keep_default_na=False)
    missing = set(rows['orthologous_group']) - set(groups['orthologous_group'])
    if missing:
        raise SystemExit(f'Rows of the figure not in {args.groups}: {sorted(missing)}')

    table = groups.merge(rows[['orthologous_group', *FIGURE_COLUMNS]], on='orthologous_group',
                         how='left', validate='one_to_one').fillna('')
    table.insert(0, 'in_figure', table['orthologous_group'].isin(rows['orthologous_group']).map({True: 'yes', False: 'no'}))
    table.to_csv(args.table, index=False)
    print(f'Wrote {args.table}: {len(table)} groups, {len(rows)} in the figure')

import sys, os
import functools
import io
import json
import re
import textwrap
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import utils
import web_utils
import streamlit as st
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import numpy as np
import networkx as nx
from pyvis.network import Network
from pyvis.edge import Edge
import plotly.express as px
import plotly.graph_objects as pgo
import structure_visualizer as strv
import body_figure
import section_nav
from ppi_network import ppi_network

df_select = None
networks = []
# named before the column that draws them, so the sections below can say what they show
selected_tissues = []
selected_cell_types = []
expression = web_utils.CELL_TYPE_CUTOFF
selected_surface = []
surface_options = []
selected_rows = []
selected_terms = []
enrichment_table = None
enrichment_view = None
enrichment = None
# characters per line of a node label
LABEL_WRAP_WIDTH = 22
LABEL_FONT_SIZE = 22  # vis.js defaults to 14, too small to read the protein names
LABEL_FONT_COLOR = '#2f3a46'
LABEL_FONT_FACE = "'Source Sans Pro', -apple-system, 'Segoe UI', sans-serif"
# halo behind the labels, so they are not read through the edges
NETWORK_BACKGROUND = '#fbfcfd'
# how far toward white a node's species colour is washed out to fill it, so the label stays
# readable
NODE_FILL_TINT = 0.74
NODE_HIGHLIGHT_TINT = 0.5
# edges are neutral until hovered
EDGE_COLOR = '#c7cfd9'
EDGE_ACCENT_COLOR = '#2b8cbe'
# the enrichment view, where selected processes are picked out of a dimmed network
HIGHLIGHT_COLOR = '#e7298a'
MUTED_COLOR = '#c8ced6'
# significance is a magnitude, so a single hue running light to dark
GO_SEQUENTIAL = ['#bcdcec', '#7fc0dd', '#3f9fca', '#2b8cbe', '#12587d', '#08324a']
GO_AXIS_COLOR = '#8d97a3'
# fewer proteins than this and the cell-type bars say nothing the table does not
CELL_TYPE_MIN_PROTEINS = 3
# the bars do not grow with the host proteins
BARS_HEIGHT = 420
# joins tissue and cell type, a cell type name being unique only inside its tissue
CELL_TYPE_SEPARATOR = ' | '
GO_GRID_COLOR = '#e6eaef'
# processes the ranked plot shows; beyond this the names stop being readable
GO_TOP_N = 20
# characters per line of a GO term name on the ranked plot
GO_LABEL_WRAP_WIDTH = 42
# an FDR that underflows to 0 would be an infinite -log10
GO_MIN_FDR = 1e-300
# the treemap root, in the data so plotly does not paint it grey
GO_TREEMAP_ROOT_ID = '__all_enriched_processes__'
GO_TREEMAP_ROOT_LABEL = 'All enriched processes'
# the layout spaces the proteins widely; a shorter canvas only shrinks the whole network
NETWORK_HEIGHT = 750
# steps of physics before the network is drawn and frozen. The repulsion layout compares
# every pair of nodes on each step, so the largest networks take seconds per hundred steps;
# past this many their look hardly changes
LAYOUT_ITERATIONS = 400
# height of each structure viewer in the interaction dialog
VIEWER_HEIGHT = 400

# columns of the interactions table; both STRING ids are carried since the host one cannot
# be assembled from the rest
TABLE_COLUMNS = ['source_name', 'source_full_name', 'source', 'source_uniprot',
                 'target_name', 'target_full_name', 'target', 'target_uniprot',
                 'Tissues', 'cell_types', 'experimental_evidence_score',
                 'databases_evidence_score', 'weight', 'group1', 'group2']

# `source` is the parasite and `target` the host throughout the pipeline; the names here are
# the ones the rest of the app uses
TABLE_COLUMN_NAMES = {
    'source_name': 'Parasite protein',
    'source_full_name': 'Parasite protein description',
    'source': 'Parasite STRING id',
    'source_uniprot': 'Parasite UniProt id',
    'source_surface': 'Parasite DeepLoc class',
    'taxid2_label': 'Host species',
    'target_name': 'Host protein',
    'target_full_name': 'Host protein description',
    'target': 'Host STRING id',
    'target_uniprot': 'Host UniProt id',
    'target_surface': 'Host DeepLoc class',
    'cell_types': 'Host cell types',
    'experimental_evidence_score': 'Experimental evidence',
    'databases_evidence_score': 'Database evidence',
    'weight': 'Confidence score',
    'group1': 'Parasite orthologous group',
    'group2': 'Host orthologous group'}

# GO_TERM_COLUMN is read back out of the grid when rows are picked
ENRICHMENT_COLUMN_NAMES = {
    'go_term': 'Biological process',
    'n_proteins': 'Proteins of the network',
    'odds_ratio': 'Odds ratio',
    'p_value': 'P value',
    'fdr_bh': 'FDR (BH)'}
GO_TERM_COLUMN = ENRICHMENT_COLUMN_NAMES['go_term']

# filters written as badges above each section, one colour per kind; the score is always one
# of them
FILTER_BADGES = {'tissue': 'blue', 'expression': 'green', 'cell type': 'green',
                 'localisation': 'violet'}
# names of one kind in a download filename before they are counted instead
FILENAME_MAX_NAMES = 2

# height in pixels of the box either table scrolls in
TABLE_HEIGHT = 400

# the two sides of the network, tested separately for enrichment and shown side by side
HOST, PARASITE = 'Host proteins', 'Parasite proteins'
SIDES = (HOST, PARASITE)
SIDE_COLUMN = 'Side'
# the choice of the enrichment table that leaves both sides in
ALL_SIDES = 'All'

# named so a click on the body figure can set it on the following run
TISSUE_FILTER_KEY = 'net_tissues'

# keyed so the choice survives a change in the protein counts its labels carry
CELL_TYPE_FILTER_KEY = 'net_cell_types'

# named so their state can be read where the predictions are filtered, before they are drawn
# again
SURFACE_FILTER_KEYS = {web_utils.CELL_MEMBRANE: 'net_surface_membrane',
                       web_utils.EXTRACELLULAR: 'net_surface_extracellular',
                       web_utils.CYTOPLASM: 'net_surface_cytoplasm',
                       web_utils.NUCLEUS: 'net_surface_nucleus'}

# mature red cells and platelets have no nucleus, so Nucleus is not offered when only these
# are selected; the erythroid precursors keep theirs
ANUCLEATE_CELL_TYPES = {'erythrocyte', 'erythrocytes', 'platelets'}

config = utils.read_config(web_utils.get_config_file())
data_dir = web_utils.get_data_dir()


# loaded by web_utils, so the pages share one cached copy
load_predictions = web_utils.load_predictions


# shared rather than copied on every rerun, as cache_data would: the caller filters it
# into a new frame before changing anything
@st.cache_resource(show_spinner=False, max_entries=5)
def get_parasite_tissues(data_dir, parasite, host_taxids):
    '''
    Annotates the predictions of one parasite against the selected host with the tissues
    and cell types its host targets are expressed in.
    '''
    predictions = load_predictions(data_dir)
    predictions = predictions[(predictions['taxid1_label'] == parasite)
                              & (predictions['taxid2'].isin(host_taxids))]
    # only the rows of these targets: the whole table is several hundred MB in memory
    tissues = pd.read_parquet(f'{data_dir}/tissues_cell_types.parquet',
                              filters=pc.field('Gene').isin(
                                  pa.array(predictions['target'].unique(), pa.string())))

    return pd.merge(predictions, tissues.rename({'Gene': 'target'}, axis=1), on='target', how='left')


@st.cache_data(show_spinner=False)
def load_ontology(data_dir):
    return utils.read_parquet_file(input_file=f'{data_dir}/go_ontology.parquet')


def tint(color, amount):
    '''
    Mixes a colour toward white, so the colour a species is identified by can also be
    used as a fill light enough to write on.
    '''
    color = str(color)
    if not color.startswith('#') or len(color) != 7:
        return color
    channels = [int(color[i:i + 2], 16) for i in (1, 3, 5)]

    return '#%02x%02x%02x' % tuple(round(c + (255 - c) * amount) for c in channels)


def node_color(color):
    '''
    The fill, border and hover colours of a node from the one colour its species is
    drawn in: a wash of the colour inside a border of the colour itself, which reads as
    a group at a glance and keeps the protein name on top of it legible.
    '''
    return {'background': tint(color, NODE_FILL_TINT),
            'border': color,
            'highlight': {'background': tint(color, NODE_HIGHLIGHT_TINT), 'border': color},
            'hover': {'background': tint(color, NODE_HIGHLIGHT_TINT), 'border': color}}


class GraphNetwork(Network):
    '''
    pyvis' Network without the scan for a duplicate that add_edge makes over every edge
    so far, which is quadratic in the edges; a networkx Graph has no duplicates to find.
    '''
    def add_edge(self, source, to, **options):
        self.edges.append(Edge(source, to, self.directed, **options).options)


def style_network(net):
    '''
    Applies the look of the network: the label font, the node fills and the edge
    colours.
    '''
    net.options.nodes = {
        'font': {'size': LABEL_FONT_SIZE, 'color': LABEL_FONT_COLOR,
                 'face': LABEL_FONT_FACE,
                 # the halo that lifts the label off the edges
                 'strokeWidth': 4, 'strokeColor': NETWORK_BACKGROUND},
        'borderWidth': 2, 'borderWidthSelected': 3}
    net.options.edges = {
        # vis.js spreads the scores over 1-15 px by default, which turns the best
        # interactions into bars
        'scaling': {'min': 1, 'max': 6},
        # pyvis asks for dynamic curves, which hang a support node off every edge for the
        # physics
        'smooth': {'enabled': True, 'type': 'continuous', 'roundness': 0.15},
        # the edges are thin, so hovering or picking one thickens it
        'hoverWidth': 2, 'selectionWidth': 3}
    net.options.interaction = {'hover': True, 'selectConnectedEdges': False,
                               'tooltipDelay': 120}
    for node in net.nodes:
        node['color'] = node_color(node.get('color', '#8899aa'))
    for edge in net.edges:
        # as an object: vis.js reads a plain string as the colour whatever happens to the
        # edge
        edge['color'] = {'color': EDGE_COLOR,
                         'highlight': EDGE_ACCENT_COLOR,
                         'hover': EDGE_ACCENT_COLOR}


def set_layout(net):
    '''The physics that lays the network out.'''
    net.repulsion(node_distance=420, central_gravity=0.33,
                  spring_length=110, spring_strength=0.10,
                  damping=0.95)
    net.options.physics.stabilization.iterations = LAYOUT_ITERATIONS
    # vis.js starts the nodes at random; seeded, a network comes out the same on every draw,
    # and the enrichment network as the one above it
    net.options.layout = {'randomSeed': 1}


def generate_node_labels(df, annotations):
    '''
    Draws the descriptive protein name on the node instead of the short name STRING
    prefers.
    '''
    labels = {}
    for prefix in ['source', 'target']:
        for protein, name in df[[prefix, f'{prefix}_name']].drop_duplicates(subset=prefix).values:
            description = annotations.get(protein, '')
            if not description or description.lower().startswith('uncharacterized'):
                labels[protein] = str(name)
            else:
                labels[protein] = '\n'.join(textwrap.wrap(description, width=LABEL_WRAP_WIDTH))

    return labels


@st.cache_data(show_spinner=False)
def get_surface_calls(data_dir, host_taxids):
    '''
    What DeepLoc 2 called each protein and how sure it was of that call, keyed by STRING
    id.
    '''
    localisations = web_utils.load_deeploc_localisations(data_dir)
    if localisations.empty:
        return pd.DataFrame(columns=['surface'] + list(web_utils.DEEPLOC_SCORES.values()))

    hosts = localisations['protein'].str.split('.').str[0].isin(host_taxids)
    surface = pd.Series(index=localisations.index, dtype=object)
    surface[hosts] = web_utils.classify_localisation(
        localisations[hosts], web_utils.HOST_CLASSES, web_utils.SEVERAL)
    surface[~hosts] = web_utils.classify_localisation(
        localisations[~hosts], web_utils.SURFACE_CLASSES, web_utils.BOTH_SURFACE)
    scores = {column: localisations[column].values
              for column in web_utils.DEEPLOC_SCORES.values() if column in localisations}

    return pd.DataFrame({'surface': surface.values, **scores},
                        index=localisations['protein'].values)


def generate_node_titles(df, annotations, surface_calls=None):
    '''
    Builds the hover text of each node: the short name, the descriptive protein name,
    where DeepLoc puts the protein and the identifiers needed to look it up elsewhere.
    '''
    calls = {} if surface_calls is None or surface_calls.empty else surface_calls.to_dict('index')
    titles = {}
    # each side is read on the classes its own filter was made of
    for prefix, taxid_col, classes in [('source', 'taxid1_label', web_utils.SURFACE_CLASSES),
                                       ('target', 'taxid2_label', web_utils.HOST_CLASSES)]:
        cols = [prefix, f'{prefix}_name', f'{prefix}_uniprot', taxid_col]
        for protein, name, uniprot, species in df[cols].drop_duplicates(subset=prefix).values:
            lines = [str(name)]
            description = annotations.get(protein)
            if description and description != name:
                lines.append(description)
            lines.append(str(species))
            call = calls.get(protein)
            if call:
                # every class the protein was called for, each at its own probability
                called = [(c, call[web_utils.DEEPLOC_SCORES[c]]) for c in classes
                          if web_utils.DEEPLOC_SCORES[c] in call
                          and call[web_utils.DEEPLOC_SCORES[c]] > web_utils.DEEPLOC_CUTOFFS[c]]
                if called:
                    lines.append('DeepLoc: '
                                 + ', '.join(f'{c} (p={p:.2f})' for c, p in called))
                else:
                    lines.append(f"DeepLoc: {call['surface']}")
            lines.append(f'STRING: {protein}')
            if pd.notna(uniprot):
                lines.append(f'UniProt: {uniprot}')
            titles[protein] = '\n'.join(lines)

    return titles


def generate_interactions_table(df, score, annotations, expression):
    '''Builds the table of predicted interactions above the chosen score.'''
    table = df[df['weight'] >= score]
    if table.empty:
        return table[TABLE_COLUMNS[:1]].rename(columns=TABLE_COLUMN_NAMES)

    tissues = table.groupby(['source', 'target'])['Tissue'].apply(
        lambda t: ', '.join(sorted(t.dropna().unique()))).rename('Tissues').reset_index()
    # the cell types the host protein is expressed in, a cell type being counted once per
    # tissue; left empty for a host without cell-type annotation
    annotated = table[table['Cell type'].notna()]
    cell_types = (web_utils.keep_expressed_cell_types(annotated, expression)
                           .drop_duplicates(['target', 'Tissue', 'Cell type'])
                           .groupby('target').size())
    cell_types = cell_types.reindex(annotated['target'].unique(), fill_value=0)
    table = pd.merge(table.drop_duplicates(subset=['source', 'target']), tissues,
                     on=['source', 'target'])
    table = table.assign(cell_types=table['target'].map(cell_types).astype('Int64'))
    # the descriptive protein name, of which the predictions only keep the short version
    table = table.assign(
        source_full_name=table['source'].map(annotations).fillna(''),
        target_full_name=table['target'].map(annotations).fillna(''))

    columns = list(TABLE_COLUMNS)
    if table['taxid2_label'].nunique() > 1:
        columns.insert(columns.index('target_name'), 'taxid2_label')
    # where DeepLoc puts each side; only when the data directory has the localisations. The
    # parasite call is not a criterion
    if 'source_surface' in table.columns:
        columns.insert(columns.index('target_name'), 'source_surface')
    if 'target_surface' in table.columns:
        columns.insert(columns.index('Tissues'), 'target_surface')

    return (table[columns].sort_values(by='weight', ascending=False)
                          .rename(columns=TABLE_COLUMN_NAMES))


def search_table(table, search):
    '''
    Keeps the rows of the interactions table holding the searched text in any of their
    columns, ignoring case.
    '''
    search = search.strip()
    if not search or table.empty:
        return table

    matches = table.astype(str).apply(
        lambda column: column.str.contains(search, case=False, regex=False))

    return table[matches.any(axis=1)]


def name_the_selection(table, parasite, host):
    '''The parasite and the host as two columns at the front of the table.'''
    if table.empty:
        return table

    named = table.assign(**{'Parasite species': parasite, 'Host species': host})
    front = ['Parasite species', 'Host species']

    return named[front + [c for c in named.columns if c not in front]]


def active_filters(score, tissues, expression, cell_types, surface):
    '''The filters narrowing what the page shows, as (kind, name) pairs.'''
    active = [('score', f'confidence \u2265 {score:g}')]
    # the expression cutoff is named only once it is raised above the default
    expression = [f'nCPM > {expression:g}'] if expression > web_utils.CELL_TYPE_CUTOFF else []
    for kind, selected in (('tissue', tissues), ('expression', expression),
                           ('cell type', cell_types), ('localisation', surface)):
        active.extend((kind, str(name)) for name in selected)

    return active


def show_active_filters(filters):
    '''Writes the filters above a section, so it says what it is showing.'''
    badges = ' '.join(f':{FILTER_BADGES.get(kind, "gray")}-badge[{name}]'
                      for kind, name in filters)
    st.markdown(f'Showing {badges}')


def download_name(parasite, filters, suffix):
    '''
    Names a download after the filters it was taken under, rather than after the
    parasite alone: an exported table of one tissue is otherwise indistinguishable from
    the whole network of that parasite once it is on disk.
    '''
    parts = [parasite]
    for kind in ('score', 'tissue', 'expression', 'cell type', 'localisation'):
        names = [name for active_kind, name in filters if active_kind == kind]
        if not names:
            continue
        if kind == 'score':
            parts.append(names[0].split()[-1])
        elif kind == 'expression':
            parts.append(names[0].replace(' ', ''))
        elif len(names) <= FILENAME_MAX_NAMES:
            parts.extend(names)
        else:
            parts.append(f'{len(names)} {kind}s')

    slug = '_'.join(re.sub(r'[^A-Za-z0-9.]+', '-', part).strip('-') for part in parts)

    return f'{slug}_{suffix}'


def generate_tissue_filters(df, score):
    '''
    The tissues on offer, the one holding the most host proteins at the score first, and
    how many each holds. A tissue the score empties stays on offer with none.
    '''
    tissues = df['Tissue'].dropna()
    counts = (df[df['weight'] >= score].groupby('Tissue')['target_name'].nunique()
                .reindex(tissues.unique(), fill_value=0))

    return counts.sort_index().sort_values(ascending=False, kind='stable')

def protein_count_label(option, proteins):
    '''A filter option with the number of host proteins it holds.'''
    return f'{option} ({proteins} protein{"" if proteins == 1 else "s"})'

def generate_cell_type_filters(df, score, expression):
    '''
    The cell types on offer, the one holding the most host proteins first, and how many
    each holds.
    '''
    annotated = df[(df['weight'] >= score) & df['Cell type'].notna()]
    if annotated.empty:
        return pd.Series(dtype=int)

    return (web_utils.keep_expressed_cell_types(annotated, expression)
                     .groupby('Cell type')['target_name'].nunique()
                     .sort_values(ascending=False, kind='stable'))

def generate_surface_filters(df, surface_calls, lifestyle, cell_types=()):
    '''
    The DeepLoc classes offered as tickboxes: the surface of the host cell and the space
    around it, and for a parasite with an intracellular stage the cytosol and the
    nucleus as well, those being the classes its lifestyle let the filter keep a host
    protein for. Nucleus is left out when every selected cell type is anucleate.
    '''
    if surface_calls is None or surface_calls.empty or 'target' not in df.columns:
        return []
    called = surface_calls.reindex(df['target'].dropna().unique())
    classes = web_utils.lifestyle_classes(lifestyle)
    if cell_types and set(cell_types) <= ANUCLEATE_CELL_TYPES:
        classes = [c for c in classes if c != web_utils.NUCLEUS]

    return [c for c in classes
            if web_utils.DEEPLOC_SCORES[c] in called
            and (called[web_utils.DEEPLOC_SCORES[c]] > web_utils.DEEPLOC_CUTOFFS[c]).any()]


def cell_type_marks(df, score, expression):
    '''
    The host proteins of the network against the cell types they are expressed in
    (web_utils.keep_expressed_cell_types), which the cell type bars are drawn from, and
    the tissues those cell types are grouped into.
    '''
    annotated = df[(df['weight'] >= score) & df['Cell type'].notna()]
    if annotated.empty:
        return None, None

    marks = web_utils.keep_expressed_cell_types(annotated, expression).copy()
    marks['column'] = marks['Tissue'] + CELL_TYPE_SEPARATOR + marks['Cell type']
    if (marks['target_name'].nunique() < CELL_TYPE_MIN_PROTEINS
            or marks['column'].nunique() < 2):
        return None, None

    held = marks.groupby(['Tissue', 'column'])['target_name'].nunique()
    blocks = [(tissue, list(held[tissue].sort_values(ascending=False, kind='stable').index))
              for tissue in (marks.groupby('Tissue')['target_name'].nunique()
                                  .sort_values(ascending=False, kind='stable').index)]

    return marks, blocks


def label_tissue_blocks(figure, blocks):
    '''
    Names each tissue above the columns of its cell types and parts one block from the
    next with a rule, rather than repeating the tissue under every column of it.
    '''
    columns = [column for _, block in blocks for column in block]
    start = 0
    for tissue, block in blocks:
        if start:
            figure.add_vline(x=start - 0.5, line_width=1, line_color=GO_AXIS_COLOR)
        figure.add_annotation(x=start + (len(block) - 1) / 2, y=1.0, yref='paper',
                              yanchor='bottom', text=tissue, showarrow=False,
                              font=dict(color=LABEL_FONT_COLOR, size=13))
        start += len(block)

    figure.update_xaxes(tickmode='array', tickvals=columns, tickangle=-60, title=None,
                        showgrid=False,
                        ticktext=[column.split(CELL_TYPE_SEPARATOR)[1] for column in columns])

    return figure


def style_cell_type_figure(figure, blocks):
    '''
    The cell type bars need room above the plot for the names of their blocks, which
    style_go_axes leaves only the margin of a plain figure for.
    '''
    figure = style_go_axes(label_tissue_blocks(figure, blocks))
    figure.update_layout(margin=dict(l=10, r=10, t=34, b=40))

    return figure


def generate_cell_type_bars(marks, blocks, selected=()):
    '''
    The predicted interactions of the network counted per cell type, in the blocks of
    the tissue the cell types belong to: where the parasite is predicted to meet the
    host most often, read in one glance. Selected cell types are coloured and the rest
    muted.
    '''
    columns = [column for _, block in blocks for column in block]
    counted = (marks.drop_duplicates(['column', 'source', 'target_name'])
                    .groupby(['column', 'Tissue', 'Cell type'], observed=True).size()
                    .rename('interactions').reset_index())
    # in the order of the columns, so the colours below line up with the bars
    counted = counted.set_index('column').loc[columns].reset_index()

    figure = px.bar(counted, x='column', y='interactions',
                    category_orders={'column': columns},
                    custom_data=['Cell type', 'Tissue'])
    colors = [EDGE_ACCENT_COLOR if not selected or cell_type in selected else MUTED_COLOR
              for cell_type in counted['Cell type']]
    figure.update_traces(marker_color=colors,
                         hovertemplate='<b>%{customdata[0]}</b> (%{customdata[1]})<br>'
                                       'Predicted interactions: %{y}<extra></extra>')
    figure.update_yaxes(title='predicted interactions')
    web_utils.count_ticks(figure, counted['interactions'].max(), axis='y')
    figure.update_layout(height=BARS_HEIGHT)

    return style_cell_type_figure(figure, blocks)


@st.cache_data(max_entries=6, ttl=1800, show_spinner=False)
def get_enrichment(pred_df, data_dir, side, config_file):
    '''
    The processes over-represented among one side of the network, against the proteins
    of that side's species the network could have been drawn from.
    '''
    column, taxid_column = (('target', 'taxid2') if side == HOST else ('source', 'taxid1'))
    species = tuple(str(s) for s in pred_df[taxid_column].unique())
    # the background pool is read from the species of the view and the lifestyle of its
    # parasite; several parasites at once are left on the union
    lifestyle = None
    if side == HOST:
        lifestyles = {web_utils.parasite_lifestyle(utils.read_config(config_file), taxid)
                  for taxid in pred_df['taxid1'].unique()}
        lifestyle = lifestyles.pop() if len(lifestyles) == 1 else None
    go_df = web_utils.go_background(data_dir, species, lifestyle, descriptions=False)
    enrichment = utils.calculate_enrichment(set(pred_df[column]), go_df,
                                            names=web_utils.load_go_names(data_dir))
    # A is the number of proteins of the side annotated to the term
    enrichment = enrichment.rename(columns={'A': 'n_proteins'})

    return enrichment


def prepare_enrichment_view(enrichment_df):
    '''
    The columns the enrichment figures are drawn from: a plottable odds ratio (Fisher's
    exact test returns an infinite ratio for a term whose proteins are all in the
    network) and significance as -log10(FDR), which is what makes the significant terms
    spread out instead of piling up against zero.
    '''
    view = enrichment_df.copy()
    odds = pd.to_numeric(view['odds_ratio'], errors='coerce')
    finite = odds[np.isfinite(odds)]
    # an infinite ratio is drawn at the largest finite one and said so in the hover
    cap = finite.max() if not finite.empty else 1.0
    view['capped'] = ~np.isfinite(odds)
    view['odds_ratio_plot'] = odds.where(np.isfinite(odds), cap).clip(lower=np.nextafter(0, 1))
    fdr = pd.to_numeric(view['fdr_bh'], errors='coerce')
    smallest = fdr[fdr > 0].min()
    floor = smallest if pd.notna(smallest) else GO_MIN_FDR
    view['significance'] = -np.log10(fdr.clip(lower=max(floor, GO_MIN_FDR)))

    return view


def wrap_term(term):
    '''A GO term name broken over as many lines as it takes to fit beside an axis.'''
    return '<br>'.join(textwrap.wrap(str(term), width=GO_LABEL_WRAP_WIDTH)) or str(term)


def style_go_axes(fig):
    '''
    The grid and axes of the enrichment figures are a background to read the marks
    against, not lines to be read themselves.
    '''
    fig.update_layout(plot_bgcolor='rgba(0,0,0,0)', paper_bgcolor='rgba(0,0,0,0)',
                      font_color=LABEL_FONT_COLOR,
                      margin=dict(l=10, r=10, t=10, b=40), hovermode='closest')
    fig.update_xaxes(gridcolor=GO_GRID_COLOR, zeroline=False, linecolor=GO_AXIS_COLOR,
                     ticks='outside', tickcolor=GO_AXIS_COLOR, automargin=True)
    fig.update_yaxes(gridcolor=GO_GRID_COLOR, zeroline=False, linecolor=GO_AXIS_COLOR,
                     automargin=True)

    return fig


def get_enrichment_dotplot(enrichment_df, top_n=GO_TOP_N, selected_terms=None):
    '''
    The enriched processes as a ranked dot plot: the most significant terms, named on
    the axis, placed by odds ratio, sized by how many proteins of the network carry them
    and shaded by significance. A term sharing half its network proteins (Jaccard) with a
    more significant one is left out. The processes in `selected_terms` are ringed in the
    colour they are highlighted in on the network, and added where they fall outside the top.
    '''
    selected_terms = set(selected_terms or [])
    view = prepare_enrichment_view(enrichment_df)
    members = {t: set(n.split(',')) for t, n in zip(view['go_id'], view['nodes'])}
    order = view.sort_values(['fdr_bh', 'go_id'])['go_id'].tolist()
    top = view[view['go_id'].isin(utils.first_distinct_terms(order, members, top_n))]
    view = pd.concat([top, view[view['go_term'].isin(selected_terms)
                                & ~view.index.isin(top.index)]])
    view = view.sort_values('odds_ratio_plot')
    view['label'] = view['go_term'].map(wrap_term)
    view['odds_ratio_text'] = np.where(view['capped'], 'infinite (all proteins in the network)',
                                       view['odds_ratio_plot'].map('{:.1f}'.format))

    fig = px.scatter(view, x='odds_ratio_plot', y='label', size='n_proteins',
                     color='significance', color_continuous_scale=GO_SEQUENTIAL,
                     size_max=26,
                     custom_data=['go_term', 'odds_ratio_text', 'n_proteins', 'fdr_bh'])
    chosen = view['go_term'].isin(selected_terms).tolist()
    fig.update_traces(marker=dict(line=dict(
                          color=[HIGHLIGHT_COLOR if c else NETWORK_BACKGROUND for c in chosen],
                          width=[3 if c else 1.5 for c in chosen])),
                      hovertemplate='<b>%{customdata[0]}</b><br>'
                                    'Odds ratio: %{customdata[1]}<br>'
                                    'Proteins in the network: %{customdata[2]}<br>'
                                    'FDR: %{customdata[3]:.2e}<extra></extra>')
    fig.update_xaxes(type='log', title='Odds ratio')
    fig.update_yaxes(title=None, showgrid=True, ticksuffix='  ')
    fig.update_coloraxes(colorbar=dict(title='-log<sub>10</sub> FDR', thickness=12,
                                       outlinewidth=0, len=0.6))
    # one row per process
    fig.update_layout(height=max(260, 90 + 34 * len(view)))

    return style_go_axes(fig)


def get_enrichment_volcano(enrichment_df, fdr, selected_terms=None, label_n=5):
    '''
    Every tested process, significant or not: effect size against significance, with the
    terms that pass the chosen FDR picked out of the ones that do not.
    '''
    selected_terms = set(selected_terms or [])
    view = prepare_enrichment_view(enrichment_df)
    view['log2_odds'] = np.log2(view['odds_ratio_plot'])
    view['significant'] = view['fdr_bh'] <= fdr
    view['odds_ratio_text'] = np.where(view['capped'], 'infinite (all proteins in the network)',
                                       view['odds_ratio_plot'].map('{:.1f}'.format))

    fig = pgo.Figure()
    # scaled by area from a reference shared by the three groups
    sizeref = 2.0 * view['n_proteins'].max() / (17.0 ** 2)
    groups = [('Not significant', view[~view['significant']], MUTED_COLOR),
              ('Significant', view[view['significant'] & ~view['go_term'].isin(selected_terms)],
               EDGE_ACCENT_COLOR),
              ('Selected', view[view['go_term'].isin(selected_terms)], HIGHLIGHT_COLOR)]
    for name, group, color in groups:
        if group.empty:
            continue
        fig.add_trace(pgo.Scatter(
            x=group['log2_odds'], y=group['significance'], mode='markers', name=name,
            marker=dict(color=color, size=group['n_proteins'], sizemode='area',
                        sizeref=sizeref, sizemin=4,
                        line=dict(color=NETWORK_BACKGROUND, width=1.2)),
            customdata=np.stack([group['go_term'], group['odds_ratio_text'],
                                 group['n_proteins'], group['fdr_bh']], axis=-1),
            hovertemplate='<b>%{customdata[0]}</b><br>'
                          'Odds ratio: %{customdata[1]}<br>'
                          'Proteins in the network: %{customdata[2]}<br>'
                          'FDR: %{customdata[3]:.2e}<extra></extra>'))

    # the most significant terms are named on the plot
    labelled = view[view['go_term'].isin(selected_terms)] if selected_terms else \
        view[view['significant']].nsmallest(label_n, 'fdr_bh')
    for i, (_, row) in enumerate(labelled.head(label_n).iterrows()):
        # staggered left and right so neighbouring labels do not overlap
        side = 1 if i % 2 == 0 else -1
        fig.add_annotation(x=row['log2_odds'], y=row['significance'],
                           text=textwrap.shorten(row['go_term'], width=34, placeholder='…'),
                           showarrow=True, arrowhead=0, arrowwidth=1,
                           arrowcolor=GO_AXIS_COLOR, ax=24 * side, ay=-16 - 12 * (i % 3),
                           xanchor='left' if side > 0 else 'right',
                           font=dict(size=11, color=LABEL_FONT_COLOR), align='left')

    fig.add_hline(y=-np.log10(fdr), line_dash='dot', line_color=GO_AXIS_COLOR,
                  annotation_text=f'FDR {fdr}', annotation_position='top left',
                  annotation_font=dict(size=11, color=GO_AXIS_COLOR))
    fig.update_xaxes(title='log<sub>2</sub> odds ratio')
    fig.update_yaxes(title='-log<sub>10</sub> FDR', rangemode='nonnegative')
    fig.update_layout(height=450, legend=dict(orientation='h', yanchor='bottom', y=1.02,
                                              x=0, title=None))

    return style_go_axes(fig)


# shared rather than copied on every rerun; only ever read
@st.cache_resource(show_spinner=False)
def load_ontology_parents(data_dir):
    '''child GO id -> its parent GO ids, the shape the ontology is walked upward in.'''
    ontology = load_ontology(data_dir)

    return ontology.groupby('child')['parent'].apply(list).to_dict()


def nearest_enriched_ancestors(terms, parents_of):
    '''
    For each enriched term, the closest term above it in the ontology that is also
    enriched, so the processes can be nested in each other.
    '''
    enriched = set(terms)
    ancestors = {}
    for term in terms:
        seen = {term}
        frontier = [p for p in parents_of.get(term, []) if p != term]
        found = ''
        while frontier:
            hits = sorted({p for p in frontier if p in enriched})
            if hits:
                found = hits[0]
                break
            next_frontier = []
            for node in frontier:
                if node in seen:
                    continue
                seen.add(node)
                next_frontier.extend(parents_of.get(node, []))
            frontier = [n for n in next_frontier if n not in seen]
        ancestors[term] = found

    # a cycle in the ontology would make the treemap undrawable, so the loop is cut at the
    # top
    for term in terms:
        walked = {term}
        node = ancestors[term]
        while node:
            if node in walked:
                ancestors[term] = ''
                break
            walked.add(node)
            node = ancestors.get(node, '')

    return ancestors


def picked(enrichment_df, selected_rows):
    '''
    Which rows of the enrichment the rows picked out of the grid are: by process and by
    side, since one process can be enriched on either.
    '''
    picks = set(zip(selected_rows[SIDE_COLUMN], selected_rows[GO_TERM_COLUMN]))
    return pd.Series(list(zip(enrichment_df['side'], enrichment_df['go_term'])),
                     index=enrichment_df.index).isin(picks)


def get_enrichment_summary(enrichment_df, parents_of):
    '''
    The enriched processes nested in the ontology: each term sits inside the closest
    enriched term above it, and the area of a block is the number of proteins of the
    network annotated to it.
    '''
    view = prepare_enrichment_view(enrichment_df).drop_duplicates(subset='go_id')
    terms = view['go_id'].tolist()
    labels = view['go_term'].tolist()
    ancestors = nearest_enriched_ancestors(terms, parents_of)
    odds_text = np.where(view['capped'], 'infinite',
                         view['odds_ratio_plot'].map('{:.1f}'.format))
    fdr_text = view['fdr_bh'].map('{:.2e}'.format)
    significance = view['significance']
    # the darker half of the ramp is too dark to write on in ink
    span = significance.max() - significance.min()
    midpoint = significance.min() + span / 2 if span > 0 else np.inf
    text_colors = np.where(significance > midpoint, '#ffffff', LABEL_FONT_COLOR)

    # the root gets the palest step of the ramp, and the scale is pinned to the terms
    fig = pgo.Figure(pgo.Treemap(
        # held by GO id and named by term, so two processes cannot collide
        ids=[GO_TREEMAP_ROOT_ID] + terms,
        # unwrapped: a block drops its name when it does not fit
        labels=[GO_TREEMAP_ROOT_LABEL] + labels,
        parents=[''] + [ancestors[t] or GO_TREEMAP_ROOT_ID for t in terms],
        values=[0] + view['n_proteins'].tolist(),
        # a parent term keeps its own proteins on top of those nested in it
        branchvalues='remainder',
        marker=dict(colors=[significance.min()] + significance.tolist(),
                    colorscale=GO_SEQUENTIAL,
                    cmin=significance.min(), cmax=significance.max(),
                    line=dict(color=NETWORK_BACKGROUND, width=2),
                    colorbar=dict(title='-log<sub>10</sub> FDR', thickness=12,
                                  outlinewidth=0, len=0.6)),
        customdata=[[GO_TREEMAP_ROOT_LABEL, '--', '--', '--']] +
                   np.stack([view['go_term'], odds_text,
                             view['n_proteins'].astype(str), fdr_text], axis=-1).tolist(),
        hovertemplate='<b>%{customdata[0]}</b><br>'
                      'Odds ratio: %{customdata[1]}<br>'
                      'Proteins in the network: %{customdata[2]}<br>'
                      'FDR: %{customdata[3]}<extra></extra>',
        insidetextfont=dict(color=[LABEL_FONT_COLOR] + text_colors.tolist()),
        # three levels of processes at a time (the root is the fourth); the rest by clicking
        # in
        maxdepth=4,
        pathbar=dict(visible=True, side='top', thickness=22),
        tiling=dict(pad=2)))
    fig.update_layout(height=700, margin=dict(l=0, r=0, t=10, b=10),
                      font_color=LABEL_FONT_COLOR, paper_bgcolor='rgba(0,0,0,0)',
                      # a name that does not fit is left out rather than shrunk
                      uniformtext=dict(minsize=9, mode='hide'))

    return fig

@st.cache_data(show_spinner=False, max_entries=20)
def get_centrality(edges):
    '''Betweenness centrality of every node, over the edges before the score threshold.'''
    G = nx.from_pandas_edgelist(edges, 'source', 'target', 'weight')

    return nx.betweenness_centrality(G, weight='weight')


def generate_graph(df, score, annotations=None, surface_calls=None):
    if df.empty:
        return nx.Graph()

    G = nx.from_pandas_edgelist(df, 'source', 'target', 'weight')
    colors = dict(df[['source', 'source_color']].drop_duplicates().values)
    colors.update(dict(df[['target', 'target_color']].drop_duplicates().values))
    nx.set_node_attributes(G, colors, 'color')
    labels = dict(df[['source', 'source_name']].drop_duplicates().values)
    labels.update(dict(df[['target', 'target_name']].drop_duplicates().values))
    nx.set_node_attributes(G, labels, 'label')
    shapes = dict(df[['source', 'source_shape']].drop_duplicates().values)
    shapes.update(dict(df[['target', 'target_shape']].drop_duplicates().values))
    nx.set_node_attributes(G, shapes, 'shape')
    if annotations is not None:
        nx.set_node_attributes(G, generate_node_labels(df, annotations), 'label')
        nx.set_node_attributes(G, generate_node_titles(df, annotations, surface_calls), 'title')
    centrality = get_centrality(df[['source', 'target', 'weight']])
    max_centrality = max(centrality.values(), default=0)
    sizes = {}
    for k,v in centrality.items():
        value = v*60/max_centrality if max_centrality > 0 else 20
        if value < 20:
            value = 20
        sizes[k] =  value
    nx.set_node_attributes(G, sizes, 'size')
    

    rm_edges = [(n1, n2) for n1,n2,w in G.edges.data('weight') if w < score]
    G.remove_edges_from(rm_edges)
    G.remove_nodes_from(list(nx.isolates(G)))

    widths = {}
    for n1,n2,w in df[['source', 'target', 'weight']].values:
        value = w*0.5/0.9
        if value < 0.05:
            value = 0.05
        widths[(n1, n2)] = value
    nx.set_edge_attributes(G, widths, 'value')
    nx.set_edge_attributes(G, EDGE_COLOR, 'color')


    return G


def title_edges(edges, df):
    '''
    Writes the hover text onto each edge, the one thing saying the edges can be clicked;
    what the click shows is looked up in Python by edge_interaction.
    '''
    pairs = {frozenset((row.source, row.target)): row for row in
             df[['source', 'source_name', 'target', 'target_name', 'weight']]
             .drop_duplicates(subset=['source', 'target']).itertuples(index=False)}

    titled = []
    for edge in edges:
        edge = dict(edge)
        row = pairs.get(frozenset((edge['from'], edge['to'])))
        if row is not None:
            edge['title'] = (f"{row.source_name} -- {row.target_name}\n"
                             f"confidence {float(row.weight):.3f}\n"
                             'click to see the AlphaFold models')
        titled.append(edge)

    return titled


def edge_interaction(edge, df, annotations):
    '''The two proteins of the clicked edge, with everything the structures dialog shows.'''
    ends = {edge['from'], edge['to']}
    rows = df[df['source'].isin(ends) & df['target'].isin(ends)]
    if rows.empty:
        return None

    row = rows.iloc[0]
    return {
        'parasite': str(row['source_name']),
        'parasite_id': str(row['source']),
        # NaN does not survive into the dialog's text
        'parasite_uniprot': None if pd.isna(row['source_uniprot']) else str(row['source_uniprot']),
        'parasite_full': annotations.get(row['source'], ''),
        'parasite_species': str(row['taxid1_label']),
        'host': str(row['target_name']),
        'host_id': str(row['target']),
        'host_uniprot': None if pd.isna(row['target_uniprot']) else str(row['target_uniprot']),
        'host_full': annotations.get(row['target'], ''),
        'host_species': str(row['taxid2_label']),
        'weight': float(row['weight']),
        'parasite_group': str(row['group1']),
        'host_group': str(row['group2']),
        # the two scores the weight is the mean of, kept apart
        'experimental': float(row['experimental_evidence_score']),
        'databases': float(row['databases_evidence_score'])}


def fasta_header(protein, name, species, uniprot):
    '''Names a protein in a FASTA file by its STRING id, then what a reader knows it by.'''
    parts = [f'{protein} {name}', str(species)]
    if uniprot:
        parts.append(f'UniProt {uniprot}')

    return ' | '.join(parts)


def graphml_bytes(G):
    '''The network as GraphML, for its download button.'''
    out = io.BytesIO()
    nx.write_graphml_lxml(G, out)

    return out.getvalue()


def cytoscape_json(G):
    '''The network as Cytoscape JSON, for its download button.'''
    return json.dumps(nx.cytoscape_data(G))


def network_options(net):
    '''The vis.js options pyvis built, which style_network has already filled in.'''
    return json.loads(net.get_network_data()[5])


def get_structures(query_proteins):
    '''
    The AlphaFold model of each of the two proteins. Not cached here, so a failed fetch is
    retried on the next click; the model url and file are cached in strv.
    '''
    return strv.get_alphafold_structure(query_proteins=query_proteins)


def show_structure(pdb_file):
    xyzview = strv.generate_mol_structure(pdb_file=pdb_file, height=VIEWER_HEIGHT)
    # same as stmol.showmol, which embeds through the deprecated st.components.v1.html
    st.iframe(xyzview._make_html(), height=VIEWER_HEIGHT + 20)


@st.dialog('AlphaFold models of the interacting proteins', width='large')
def show_structures_dialog(edge):
    '''
    Shows the AlphaFold model of each of the two proteins of the interaction that was
    clicked in the network, over the orthologous groups the interaction was transferred
    from.
    '''
    st.markdown(f"**{edge['parasite']}** ({edge['parasite_species']}) &ndash; "
                f"**{edge['host']}** ({edge['host_species']}) &nbsp;·&nbsp; "
                f"interaction confidence score {edge['weight']:.2f}", unsafe_allow_html=True)
    st.caption(f"Transferred from the STRING link between orthologous groups "
               f"**{edge['parasite_group']}** (parasite) and **{edge['host_group']}** "
               f"(host), scored on experimental evidence {edge['experimental']:.2f} and "
               f"database evidence {edge['databases']:.2f}.")
    st.markdown(strv.plddt_legend(), unsafe_allow_html=True)

    # parasite then host, so the species stays attached even if the two proteins share a name
    proteins = [(edge['parasite'], edge['parasite_uniprot'],
                 edge['parasite_full'], edge['parasite_species']),
                (edge['host'], edge['host_uniprot'],
                 edge['host_full'], edge['host_species'])]
    sequences = web_utils.load_protein_sequences(data_dir)
    # parasite then host, ready to paste into AlphaFold Server as a two-chain job
    fasta = {side: (fasta_header(edge[f'{side}_id'], protein, species, uniprot),
                       sequences.get(edge[f'{side}_id']))
             for side, (protein, uniprot, _, species) in zip(('parasite', 'host'), proteins)}
    if all(sequence for _, sequence in fasta.values()):
        # a download would otherwise rerun the page, which closes the dialog
        st.download_button('Download both sequences as FASTA',
                           web_utils.to_fasta(fasta.values()),
                           file_name=f"{edge['parasite']}_{edge['host']}.fasta",
                           mime='text/plain', on_click='ignore')
    # keyed by side, since the two proteins can share a name
    query_proteins = {'parasite': edge['parasite_uniprot'], 'host': edge['host_uniprot']}
    with st.spinner('Fetching the AlphaFold models...'):
        structures = get_structures(query_proteins)

    cols = st.columns(2)
    for i, (protein, uniprot, full_name, species) in enumerate(proteins):
        pdb_file, url, website, reason = structures[('parasite', 'host')[i]]
        with cols[i % len(cols)]:
            st.markdown(f'''<h4>{protein} ({species})</h4>''', unsafe_allow_html=True)
            subtitle = f'{full_name} · {uniprot}' if full_name else str(uniprot)
            st.caption(subtitle)
            if pdb_file is not None:
                show_structure(pdb_file=pdb_file)
                bcol1, bcol2, bcol3 = st.columns(3)
                with bcol1:
                    st.link_button('PDB file', url)
                with bcol2:
                    st.link_button('AlphaFold EBI', website)
            else:
                st.markdown('''<h5>No AlphaFold model</h5>''', unsafe_allow_html=True)
                st.caption(reason)
                bcol3 = st.container()
            header, sequence = fasta[('parasite', 'host')[i]]
            if sequence:
                with bcol3:
                    st.download_button('FASTA', web_utils.to_fasta([(header, sequence)]),
                                       file_name=f'{protein}.fasta', mime='text/plain',
                                       on_click='ignore', key=f'fasta_{i}')


# the sections on the left, with the filters that set all of them under them; the title
# heads the column of figures
nav = section_nav.SectionNav('network', [
    ('Network of host-parasite PPIs', 'network'),
    ('Cell types expressing the host proteins', 'cell-types'),
    ('Table of host-parasite PPIs', 'table'),
    ('Functional enrichment (GO)', 'enrichment')])
with nav.body:
    selected_host, selected_parasite = web_utils.require_selection(
        'Host-parasite network', host=True, parasite=True, back=nav.back)
selected_taxids = web_utils.host_taxids(config, selected_host)

df_select = get_parasite_tissues(data_dir, selected_parasite, selected_taxids)
df_select = web_utils.filter_tissues(config, df_select)
# carried on the predictions so the filter, the table and the network read the same call
surface_calls = get_surface_calls(data_dir, tuple(str(t) for t in selected_taxids))
if not surface_calls.empty:
    df_select = df_select.assign(
        source_surface=df_select['source'].map(surface_calls['surface']),
        target_surface=df_select['target'].map(surface_calls['surface']))

with nav.side:
    score = web_utils.score_slider()

    tissue_counts = generate_tissue_filters(df_select, score)
    if len(tissue_counts) > 0:
        tissues_options = list(tissue_counts.index)
        # a click on the body figure is read here, on the run after it, before the
        # filter is created
        body_figure.apply_organ_click(config, selected_taxids, tissues_options,
                                      TISSUE_FILTER_KEY)
        selected_tissues = st.multiselect(
            'Tissues', tissues_options,
            format_func=lambda t: protein_count_label(t, tissue_counts[t]),
            key=TISSUE_FILTER_KEY, placeholder='All tissues')
        if len(selected_tissues) > 0:
            df_select = df_select[df_select['Tissue'].isin(selected_tissues)]

    # cell types are offered on their own; picking tissues first narrows what is offered
    expression = web_utils.expression_slider('net_expression')
    # the cell type bars are drawn before the cell type filter, which they highlight
    df_cell_bars = df_select
    cell_type_counts = generate_cell_type_filters(df_select, score, expression)
    if len(cell_type_counts) > 0:
        # a cell type the new score or expression leaves empty drops out of the choice
        if CELL_TYPE_FILTER_KEY in st.session_state:
            st.session_state[CELL_TYPE_FILTER_KEY] = [
                c for c in st.session_state[CELL_TYPE_FILTER_KEY]
                if c in cell_type_counts.index]

        selected_cell_types = st.multiselect(
            'Cell types', list(cell_type_counts.index),
            format_func=lambda c: protein_count_label(c, cell_type_counts[c]),
            key=CELL_TYPE_FILTER_KEY, placeholder='All cell types',
            help='Available for human (HPA), mouse (Tabula Muris Senis) and pig '
                 '(Pig Cell Atlas).')
        if len(selected_cell_types) > 0:
            expressed = web_utils.keep_expressed_cell_types(
                df_select[df_select['Cell type'].notna()], expression)
            df_select = expressed[expressed['Cell type'].isin(selected_cell_types)]

    surface_options = generate_surface_filters(
        df_select, surface_calls,
        web_utils.get_lifestyles(config).get(selected_parasite, web_utils.UNKNOWN_LIFESTYLE),
        selected_cell_types)
    if len(surface_options) > 0:
        # sized as the labels of the widgets around it
        st.markdown('<p style="font-size: 0.875rem;">Host protein localization</p>',
                    unsafe_allow_html=True,
                    help='A protein predicted in several classes stays if any of '
                         'them is ticked.')
    # in a row that wraps when the column is too narrow for all of them
    with st.container(horizontal=True, key='surface_filters'):
        ticked = [c for c in surface_options
                  if st.checkbox(c, key=SURFACE_FILTER_KEYS[c])]
    # ticking every class leaves every host protein in, as ticking none does
    selected_surface = ticked if 0 < len(ticked) < len(surface_options) else []
    if selected_surface:
        # read from the probabilities so a protein called for several answers to each
        over = pd.concat([surface_calls[web_utils.DEEPLOC_SCORES[c]]
                          > web_utils.DEEPLOC_CUTOFFS[c]
                          for c in selected_surface], axis=1).any(axis=1)
        df_select = df_select[df_select['target'].map(over).fillna(False)]
        df_cell_bars = df_cell_bars[df_cell_bars['target'].map(over).fillna(False)]

annotations = web_utils.load_protein_annotations(data_dir)
for host_taxid in selected_taxids:
    host_df = df_select[df_select['taxid2'].astype(str) == host_taxid]
    host_df = host_df.assign(
        target_color=config['hosts'][int(host_taxid)]['color'])
    G = generate_graph(host_df, score, annotations, surface_calls)
    net = GraphNetwork(height=f'{NETWORK_HEIGHT}px', width="100%",
                       bgcolor=NETWORK_BACKGROUND, font_color=LABEL_FONT_COLOR)
    net.from_nx(G)
    set_layout(net)
    style_network(net)
    networks.append((host_taxid, config['hosts'][int(host_taxid)]['label'],
                     host_df, G, net))

# resolved after the column that draws the filters, read by every section below
page_filters = active_filters(score, selected_tissues, expression, selected_cell_types,
                              selected_surface)


def network_legend(parasite_label, parasite_color, host_label, host_color):
    '''
    The key to the network: a node is read by its shape, which says whether the protein
    is the parasite's or the host's, and by its colour, which says which species it
    belongs to.
    '''
    def entry(shape, color, label):
        fill = tint(color, NODE_FILL_TINT)
        mark = (f'<polygon points="11,2 20,11 11,20 2,11"'
                if shape == 'diamond' else f'<circle cx="11" cy="11" r="8.5"')

        return (f'<span style="display:inline-flex;align-items:center;gap:0.45em;">'
                f'<svg width="22" height="22" viewBox="0 0 22 22">'
                f'{mark} fill="{fill}" stroke="{color}" stroke-width="2"/></svg>'
                f'<span>{label}</span></span>')

    return (f'<div style="display:flex;flex-wrap:wrap;align-items:center;gap:1.6em;'
            f'margin:0.2rem 0 0.6rem;font-size:0.8rem;color:{LABEL_FONT_COLOR};">'
            f'{entry("diamond", parasite_color, parasite_label)}'
            f'{entry("dot", host_color, host_label)}</div>')


def render_network_panel(host_taxid, host_label, host_df, G, net):
    if net is not None:
        st.text(f"Nodes: {len(G.nodes())}  Edges: {len(G.edges())}")
        if host_df.empty:
            st.info(f'No predicted interactions for this parasite in {host_label}.')
            return
        st.markdown(network_legend(host_df['taxid1_label'].iloc[0],
                                   host_df['source_color'].iloc[0],
                                   host_label, host_df['target_color'].iloc[0]),
                    unsafe_allow_html=True)
        # the downloads are written when their button is clicked rather than on every rerun;
        # the page draws the network through the component so clicks reach Python
        html_data = functools.partial(net.generate_html)
        nodes, edges = net.get_network_data()[:2]
        selected_edge = ppi_network(
            nodes=nodes,
            edges=title_edges(edges, host_df),
            options=network_options(net),
            height=NETWORK_HEIGHT,
            key=f'network_{selected_parasite}_{host_taxid}')
        net = None

        # closing the dialog reruns the page with the component still holding the edge, so
        # the click is remembered; the nonce lets the same edge open again
        shown_edge_key = f'shown_edge_{host_taxid}'
        if selected_edge is not None and selected_edge['nonce'] != st.session_state.get(shown_edge_key):
            st.session_state[shown_edge_key] = selected_edge['nonce']
            interaction = edge_interaction(selected_edge['edge'], host_df,
                                           web_utils.load_protein_annotations(data_dir))
            if interaction is not None:
                show_structures_dialog(interaction)
        with st.container():
            c1, c2, c3 = st.columns(3)

            with c1:
                st.download_button(
                    label="Download Network as Html",
                    data=html_data,
                    file_name=download_name(selected_parasite, page_filters,
                                            f'{host_taxid}_network.html'),
                    mime='text/html',
                )
            with c2:
                st.download_button(
                    label="Download Network as GraphML",
                    data=functools.partial(graphml_bytes, G),
                    file_name=download_name(selected_parasite, page_filters,
                                            f'{host_taxid}_network.graphml'),
                    mime='text/plain',
                )
            with c3:
                st.download_button(
                    label="Download Network as Cytoscape",
                    data=functools.partial(cytoscape_json, G),
                    file_name=download_name(selected_parasite, page_filters,
                                            f'{host_taxid}_network.json'),
                    mime='text/plain',
                )


with nav.body:
    nav.subheader('Network of host-parasite PPIs', 'network')
    # right above the network and the organs it describes
    show_active_filters(page_filters)
    network_column, organs_column = st.columns([2, 1], gap='medium')
    with network_column:
        if networks:
            st.caption('Nodes are proteins, coloured by organism and sized by centrality in the '
                       'network. Edge width is the confidence score. Click an edge for the '
                       'AlphaFold model and sequence of the proteins.')
            for network in networks:
                render_network_panel(*network)
    # beside the network, the organs it reaches: a click on one sets the tissue filter on
    # the left
    with organs_column:
        st.markdown('##### Interactions per tissue',
                    help='Predicted interactions whose host protein is expressed in each '
                         'organ, after the filters on the left. An interaction is counted in '
                         'all of the organs in which the host protein is expressed.')
        body_figure.show_body_figure(config, data_dir, df_select[df_select['weight'] >= score],
                                     selected_taxids, selected_tissues, clickable=True,
                                     front_only=True)


    with st.container():
        if df_select is not None:
            marks, blocks = cell_type_marks(df_cell_bars, score, expression)
            if marks is not None:
                nav.subheader(
                    'Cell types expressing the host proteins', 'cell-types',
                    help='A host protein counts towards a cell type when it is expressed there, '
                         f'{web_utils.expression_phrase(expression)}, and an interaction '
                         'is counted in every cell type where its host protein is expressed, '
                         'so the bars overlap and are not a partition of the network. The '
                         'cell types are grouped into the tissues the parasite infects, and a '
                         'cell type is written under its block alone, since the same kind of '
                         'cell is annotated separately in each tissue. Cell-type annotation is '
                         'available for human (HPA), mouse (Tabula Muris Senis) and pig (Pig '
                         'Cell Atlas).')
                show_active_filters([f for f in page_filters if f[0] != 'cell type'])
                st.caption('How many interactions involve host proteins expressed in each cell '
                           'type of the infected tissues.'
                           + (' The selected cell types are highlighted.'
                              if selected_cell_types else ''))
                st.plotly_chart(generate_cell_type_bars(marks, blocks, selected_cell_types),
                                width='stretch')

    with st.container():
        if df_select is not None:
            nav.subheader("Table of host-parasite PPIs", 'table')
            show_active_filters(page_filters)
            table = generate_interactions_table(df_select, score,
                                                web_utils.load_protein_annotations(data_dir),
                                                expression)
            search = st.text_input(
                "Search the table",
                key='table_search',
                placeholder="Protein name, identifier, tissue ...",
                icon=':material/search:', label_visibility='collapsed', width=340)
            table = search_table(table, search)
            if search.strip() and table.empty:
                st.info(f"No interaction holds '{search}'.")
            st.dataframe(table, width='stretch', height=TABLE_HEIGHT, hide_index=True,
                         column_config={TABLE_COLUMN_NAMES['weight']: st.column_config.NumberColumn(
                             help=web_utils.SCORE_HELP)})
            st.download_button(
                label="Download Network Table",
                data=utils.convert_df(name_the_selection(table, selected_parasite,
                                                         selected_host)),
                file_name=download_name(selected_parasite, page_filters, 'network_table.tsv'),
                mime='text/csv',
            )

    with st.container():
        if df_select is not None:
            nav.subheader(
                "Functional enrichment of the network (GO biological processes)", 'enrichment',
                label='Functional enrichment (GO)',
                help='Biological processes over-represented among the host proteins and '
                     'among the parasite proteins, each side tested on its own. '
                     'A side is tested against the proteins of its own species the '
                     'pipeline had to work with -- the ones its filters passed, the host '
                     'proteins on expression and localisation and the parasite proteins on '
                     'being secreted -- and not against the whole proteome, which would '
                     'return those filters themselves as a result. The two sides are tested '
                     'apart: they are annotated to a different depth and were selected on '
                     "different grounds. One-sided Fisher's exact test, corrected across "
                     'terms with Benjamini-Hochberg; a process is tested when the background '
                     'gives it at least 11 proteins, no more than a quarter of them, and at '
                     'least two are in the network.')
            st.caption('Biological processes over-represented among the host proteins and '
                       'among the parasite proteins of the network.')
            # run once asked for, and asked for again whenever the network changes, with the
            # host, the parasite or any filter: the test is the slow part of the page
            run_for = (selected_parasite, tuple(selected_taxids), tuple(page_filters))
            if (st.session_state.get('net_enrichment_for') != run_for
                    and st.button('Run enrichment analysis')):
                st.session_state['net_enrichment_for'] = run_for
                st.rerun()
            if st.session_state.get('net_enrichment_for') == run_for:
                show_active_filters(page_filters)
                # the sides are tested one at a time and carried together with the side on each row
                with st.spinner('Running enrichment analysis...'):
                    enrichment = pd.concat([get_enrichment(df_select[df_select['weight'] >= score],
                                                           data_dir, s,
                                                           web_utils.get_config_file()).assign(side=s)
                                            for s in SIDES], ignore_index=True)
                if not enrichment.empty:
                    fdr = st.radio('False discovery rate', (0.01, 0.05, 0.1), index=1,
                                   horizontal=True)
                    # only the grid and the file it hands out are renamed for reading
                    enrichment_view = enrichment[enrichment['fdr_bh'] <= fdr]
                    column_names = {'side': SIDE_COLUMN} | ENRICHMENT_COLUMN_NAMES
                    enrichment_table = enrichment_view[list(column_names)].rename(columns=column_names)
                    by_side = enrichment_view['side'].value_counts()
                    per_side = ', '.join(f'{by_side.get(s, 0)} among the {s.lower()}' for s in SIDES)
                    # the figures come first on the page but are drawn once the table below
                    # them has said which rows are selected
                    figures_slot = st.container()
                    if not enrichment_view.empty:
                        st.subheader("Highlight a biological process in the network")
                        st.caption(f'{len(enrichment_table)} processes pass an FDR of {fdr} '
                                   f'({per_side}). Select rows to colour their proteins in the '
                                   'network below.')
                        side_filter = st.segmented_control(
                            'Show', (ALL_SIDES,) + SIDES, default=ALL_SIDES,
                            key='enrichment_side', width='content') or ALL_SIDES
                        if side_filter != ALL_SIDES:
                            enrichment_table = enrichment_table[
                                enrichment_table[SIDE_COLUMN] == side_filter]
                        # rows are selected by position, so a selection does not carry over between sides
                        grid = st.dataframe(enrichment_table, width='stretch', height=TABLE_HEIGHT,
                                            hide_index=True, on_select='rerun',
                                            selection_mode='multi-row',
                                            key=f'enrichment_table_{side_filter}',
                                            column_config={
                                                ENRICHMENT_COLUMN_NAMES[c]:
                                                    st.column_config.NumberColumn(format='%.2e')
                                                for c in ('p_value', 'fdr_bh')})
                        # a selection made before the FDR shortened the table can point past
                        # its end
                        selected_rows = enrichment_table.iloc[[r for r in grid.selection.rows
                                                               if r < len(enrichment_table)]]
                else:
                    st.subheader("No GO terms were found enriched")

    if enrichment_view is not None:
        with figures_slot:
            if enrichment_view.empty:
                st.info(f"No biological process passes an FDR of {fdr}. Loosen the correction "
                        "above to see the processes that are enriched less strongly.")
            else:
                if selected_rows is not None and len(selected_rows) > 0:
                    selected_terms = selected_rows[GO_TERM_COLUMN].values.tolist()

                st.subheader(
                    "Enriched biological processes",
                    help='The ranked view shows the '
                         f'{GO_TOP_N} most significantly over-represented processes, positioned by '
                         'odds ratio, sized by the number of proteins annotated to each and shaded '
                         'by significance; a process sharing at least half its proteins in the '
                         'network with a more significant one is left out of it, but stays in the '
                         'table. The volcano shows every process tested, with those '
                         'passing the selected FDR highlighted. The hierarchy nests each process '
                         'within the closest enriched process above it in the Gene Ontology; click '
                         'a block to zoom in. Processes selected in the table below are ringed '
                         'in pink in the ranked view and the volcano.')
                st.caption('The enriched processes ranked, among every process tested, and nested '
                           'in the Gene Ontology.')
                # one tab per side, the figures of that side inside it
                for s, side_tab in zip(SIDES, st.tabs([f'{s} ({by_side.get(s, 0)})' for s in SIDES])):
                    with side_tab:
                        tested = enrichment[enrichment['side'] == s]
                        passing = enrichment_view[enrichment_view['side'] == s]
                        # the processes of this side picked in the table, which are marked
                        # rather than filtered on
                        picked_terms = (passing[picked(passing, selected_rows)]['go_term'].tolist()
                                        if len(selected_terms) > 0 else [])
                        if tested.empty:
                            st.caption(f'No process could be tested among the {s.lower()}.')
                            continue
                        ranked_tab, volcano_tab, tree_tab = st.tabs(
                            ["Ranked processes", "All tested processes", "Hierarchy"])
                        with ranked_tab:
                            if passing.empty:
                                st.caption(f'No process passes an FDR of {fdr} among the {s.lower()}.')
                            else:
                                st.plotly_chart(get_enrichment_dotplot(
                                                    passing, selected_terms=picked_terms),
                                                width='stretch', key=f'dotplot_{s}')
                        with volcano_tab:
                            st.plotly_chart(get_enrichment_volcano(tested, fdr, picked_terms),
                                            width='stretch', key=f'volcano_{s}')
                        with tree_tab:
                            part = enrichment_view[enrichment_view['side'] == s]
                            if part.empty:
                                st.caption(f'No process passes an FDR of {fdr} among the {s.lower()}.')
                            else:
                                st.plotly_chart(get_enrichment_summary(part,
                                                                       load_ontology_parents(data_dir)),
                                                width='stretch', key=f'treemap_{s}')

        # under the table it is chosen from
        if len(selected_terms) > 0:
            if enrichment is not None:
                highlighted_nodes = enrichment[picked(enrichment, selected_rows)]['nodes'].values
                highlighted_nodes = utils.merge_list_of_lists([i.split(',') for i in highlighted_nodes])
                highlight_color = {i: HIGHLIGHT_COLOR for i in highlighted_nodes}
                G = generate_graph(df_select, score,
                                   web_utils.load_protein_annotations(data_dir),
                                   surface_calls)
                nx.set_node_attributes(G, MUTED_COLOR, 'color')
                nx.set_node_attributes(G, highlight_color, 'color')
                net = GraphNetwork(height=f'{NETWORK_HEIGHT}px', width="100%",
                              bgcolor=NETWORK_BACKGROUND, font_color=LABEL_FONT_COLOR)
                net.from_nx(G)
                G = None
                set_layout(net)
                style_network(net)
                html_data = net.generate_html()
                nodes, edges = net.get_network_data()[:2]
                st.subheader("Nodes annotated to the selected biological processes")
                st.caption('The network with the proteins annotated to the biological '
                           'processes selected in the table in pink and the remainder in grey.')
                # the width of the network above, so the two line up
                enrichment_network_column, _ = st.columns([2, 1], gap='medium')
                with enrichment_network_column:
                    ppi_network(nodes=nodes, edges=edges, options=network_options(net),
                                height=NETWORK_HEIGHT, clickable=False,
                                key=f'enrichment_network_{selected_parasite}')
                    st.download_button(
                        label="Download Network as Html",
                        data=html_data,
                        file_name=f'{selected_parasite}_enrichment_network.html',
                        mime='text/html',
                    )
                net = None

nav.finish()

st.markdown("---")

# Footer
with st.container():
    web_utils.footer()
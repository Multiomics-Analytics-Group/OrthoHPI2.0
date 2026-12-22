import web_utils
import section_nav
import streamlit as st

config = web_utils.load_config(web_utils.get_config_file())

nav = section_nav.SectionNav('help', [
    ('Getting started', 'getting-started'),
    ('Overview of all predictions', 'overview'),
    ('View network', 'network'),
    ('Compare parasites of one host', 'compare-parasites'),
    ('Compare hosts of one parasite', 'compare-hosts'),
    ('Filters and controls', 'controls'),
    ('Reading the results', 'reading'),
    ('Glossary', 'glossary')])

with nav.body:
    web_utils.page_header('Help', back=nav.back)
    st.caption('How to use the app and how to read what it shows. The method behind the '
               'predictions is on the About page.')

    nav.subheader('Getting started', 'getting-started')
    st.markdown(f'''
The start page lists the {len(config['hosts'])} hosts and {len(config['parasites'])}
parasites. Click a host, a parasite or both to select them, then open one of the four
analyses above the list. Hovering a host lights up its parasites, and hovering a parasite
lights up its hosts.

| Analysis | Needs |
|---|---|
| Overview of all predictions | nothing |
| Compare parasites of one host | a host |
| Compare hosts of one parasite | a parasite predicted in more than one host |
| View network | a host and a parasite |

An analysis that the selection does not allow yet is greyed out, and says what it still
needs. **Change selection** at the top left of each analysis returns to the start page with
the selection kept.

On every analysis page, the column on the left lists the sections of the page, marks the one
being read, and holds the controls that apply to the whole page. The **?** beside a section
heading explains its figure in detail.
''')

    nav.subheader('Overview of all predictions', 'overview')
    st.markdown('''
Every prediction across all hosts and parasites.

- **Number of predicted interactions per parasite**: one bar per parasite, grouped by host.
  *Colour by* switches between the taxonomic group of the parasite and the DeepLoc 2
  localization of the host or the parasite protein of each interaction.
- **Most common host orthologous groups**: the host orthologous groups reached by the most
  parasites. A dot is sized by how many proteins of that parasite reach the group; hover it
  for the host proteins.
- **Overlap of the host orthologous groups across hosts**: a heatmap of how alike the host
  interactors of each pair of parasites are, also across hosts. Click a cell to list the
  groups the two share.
- **Shared and host-specific interactions per multi-host parasite**: for each parasite
  predicted in several hosts, how many interactions are found in every host and how many
  in one only.
- **Confidence scores and localization probabilities**: the distributions behind the
  predictions, per parasite.
''')

    nav.subheader('View network', 'network')
    st.markdown('''
The predicted interactions of one parasite in one host.

- **Network**: diamonds are parasite proteins, circles host proteins. Nodes are sized by
  centrality, edges are as wide as the confidence score. **Click an edge** to open the
  AlphaFold models and sequences of the two proteins, the orthologous groups the interaction
  was transferred from, and a FASTA of both sequences ready for AlphaFold Server.
  The network downloads as HTML, GraphML or Cytoscape JSON.
- **Interactions per tissue**: the body figure beside the network counts the interactions
  in each organ. Click an organ to filter the network to it.
- **Cell types expressing the host proteins**: how many interactions involve host proteins
  expressed in each cell type of the infected tissues. A protein counts in every cell type
  it is expressed in, so the bars overlap.
- **Table**: every interaction, searchable by protein name, identifier or tissue, and
  downloadable as TSV.
- **Functional enrichment (GO)**: press *Run enrichment analysis* to test the host and the
  parasite proteins for over-represented biological processes. Select rows of the table to
  colour their proteins in the network.

The filters on the left (confidence, tissue, cell type, cell-type expression and host
protein localization) apply to every section of the page. The filters in use are listed
above each section.
''')

    nav.subheader('Compare parasites of one host', 'compare-parasites')
    st.markdown('''
All the parasites predicted in the selected host, side by side.

- **Overlap of the host interactors**: how alike the host proteins reached by each pair of
  parasites are (Jaccard similarity). Strips along the axes give the taxonomic group and
  the lifestyle of each parasite. Click a cell to see the shared host proteins.
- **Most common host orthologous groups**: the host groups reached by the most parasites,
  for all tissues or a single tissue. The band beside each row gives the localization of the
  group.
- **Interactions per tissue**: how many interactions each parasite has in each tissue it
  infects.
- **Enriched GO biological processes**: press *Run enrichment analysis* to test the host
  interactors of each parasite. Show either the strongest processes per parasite or the
  processes enriched for the most parasites.

*Order the parasites by* on the left arranges every figure by lifestyle or by taxonomic
group.
''')

    nav.subheader('Compare hosts of one parasite', 'compare-hosts')
    st.markdown('''
The selected parasite across each host it is predicted in.

- **Predicted interactions relative to the available host proteins**: the interactions in
  each host beside how many candidate host proteins that host had. Read this first: a host
  with more predictions may simply have more candidates.
- **Predicted interactions per infected organ**: the body figure for each host, on a shared
  colour scale.
- **Shared and host-specific interactions**: how many interactions are found in each set of
  hosts. The table below gives, per host, why an interaction found elsewhere is missing:
  the host has no protein in the orthologous group, its protein is not annotated as
  expressed in a tissue the parasite infects, or it is not predicted in a compartment the
  parasite can reach. Open the expander for the interactions themselves.
- **Interactions per parasite and host orthologous group**: one tile per interaction,
  coloured by the hosts it is found in. Interactions found in every host are hidden unless
  switched on.

Interactions are counted here as pairs of orthologous groups, since the proteins of two
hosts are never the same protein.
''')

    nav.subheader('Filters and controls', 'controls')
    st.markdown('''
- **Confidence score**: the mean of the STRING experimental and database scores of the
  interaction between the two orthologous groups. An interaction is predicted only if one
  of the two is at least 0.7, so the slider starts at 0.35. Raising it keeps the
  better-supported interactions. The score set on one page carries over to the others.
- **Tissues** (network): the infected tissues the host protein is expressed in. Each tissue
  is listed with its protein count.
- **Cell types** and **Cell-type expression (nCPM)** (network): keep host proteins expressed
  in the chosen cell types, above the chosen expression. The default, 1 nCPM, is the
  detection threshold of the Human Protein Atlas.
- **Host protein localization** (network): keep host proteins predicted by DeepLoc 2 in the
  ticked compartments. A protein predicted in several stays if any of them is ticked.
- **False discovery rate** (enrichment): the Benjamini–Hochberg cut-off a process must pass.
- **Hover and click**: most figures show the numbers behind a mark on hover. Heatmap cells,
  network edges and body-figure organs can also be clicked.
''')

    nav.subheader('Reading the results', 'reading')
    st.markdown('''
- **A prediction is a candidate, not an observed interaction.** It says that the
  orthologous groups of the two proteins interact in STRING, and that the two proteins
  could meet in the infected host. It is a lead for experiments.
- **One group link can become many protein pairs.** Every parasite protein of a group is
  paired with every host protein of the other, so a family of paralogues can inflate
  interaction counts. Before comparing counts, check how many distinct orthologous-group
  pairs lie behind them.
- **Differences can come from the filters.** A parasite or host can lack an interaction
  because a protein is missing from the tissue annotation or is predicted elsewhere in the
  cell, not because the biology differs. The candidate counts and the missing-interaction
  reasons on *Compare hosts* show how much of a difference this explains.
- **Some orthologous groups are broad.** An EggNOG group can hold proteins with different
  functions. Hover a group, or check the proteins in the table, before reading a function
  into it.
- **Enrichment is tested against the filtered proteins.** The background is the proteins
  the pipeline kept, not the whole proteome. Intracellular and extracellular parasites have
  different backgrounds, so their enrichments are not directly comparable.
- **Rat has no cell-type data.** The cell-type figure and filter are available for human,
  mouse and pig only.
''')

    nav.subheader('Glossary', 'glossary')
    st.markdown('''
**Orthologous group**: a set of proteins from different species that descend from one
ancestral gene, as defined by EggNOG 6. A group can hold several paralogues of one species.

**STRING**: a database of protein–protein interactions. OrthoHPI uses the interactions
STRING v12.0 records between orthologous groups, from experiments and curated databases.

**DeepLoc 2**: predicts where in the cell a protein is located, or whether it is secreted.

**Lifestyle**: whether a parasite lives inside host cells (intracellular) or outside them
(extracellular). Intracellular parasites can reach host proteins in the cytoplasm and
nucleus as well as on the cell surface.

**nCPM**: normalized counts per million, the single-cell expression value of the Human
Protein Atlas.

**Jaccard similarity**: the size of the overlap of two sets divided by the size of their
union, from 0 (nothing shared) to 1 (identical).

**GO enrichment**: a test of whether a Gene Ontology biological process is annotated to
more of the proteins than expected by chance. Reported as an odds ratio and a false
discovery rate (FDR).
''')

nav.finish()

st.markdown('---')
with st.container():
    web_utils.footer()

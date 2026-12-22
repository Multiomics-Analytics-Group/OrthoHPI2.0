# OrthoHPI 2.0 manuscript.
#
#   make          build paper.pdf
#   make clean    remove build products
#
# Needs tectonic (brew install tectonic). It fetches the LaTeX packages the
# document uses on first build -- that run is slow, later ones are not -- and
# runs the multi-pass and biber loop itself, so there is nothing else to call.
#
#   make tables   regenerate paper/tables/ from config.yml and the data
#   make references  export the rendered reference list as .txt and .html
#
# refs.bib is edited by hand; see its header for the key and brace conventions.
#
# The workflow figure is an SVG edited in Inkscape and exported to PNG. Every
# other figure is one rule per build script, which writes the 300-dpi .png the
# paper includes and, in the same run, an .svg of it.

# the recipes below run from the repo root (`cd ..`), so this is relative to it
PYTHON := .venv/bin/python
INKSCAPE := /Applications/Inkscape.app/Contents/MacOS/inkscape

# The figures the manuscript includes, all as PNGs.
FIGURES := figures/workflow.png figures/networks.png \
	figures/alphafold_direct.png figures/parasite_similarity.png figures/shared_ogs.png figures/shared_ogs_themes.png figures/parasite_go_common_themes.png \
	figures/multi_host.png figures/case_study.png figures/tissues_coverage.png \
	figures/confidence.png figures/deeploc_pools_host.png figures/deeploc_pools_parasite.png \
	figures/pf_case_study.png figures/web_interface.png

paper.pdf: paper.tex refs.bib tables/parasites.tex $(FIGURES)
	tectonic --synctex --keep-logs paper.tex

# The workflow figure links the BioRender icons in ../biorender/, the logos in
# ../images/logos/ and the app's body figure, so it is exported from here, where
# those relative links resolve.
figures/workflow.png: figures/workflow.svg figures/workflow_body.svg $(wildcard ../biorender/*.png)
	$(INKSCAPE) $< --export-type=png --export-dpi=300 --export-background=white --export-filename=$@

# The app's frontal human body figure with the liver shaded, for step 2 of the workflow.
figures/workflow_body.svg: ../images/tissues/tissues_human.svg ../app/body_figure.py ../scripts/build_workflow_body.py
	cd .. && $(PYTHON) scripts/build_workflow_body.py

# The proteins left after each stage of the pipeline on the host and parasite side of
# each host-parasite pair: the counts in Supplementary Table S1, and a
# log-axis funnel the paper does not use. Rereads the TISSUES downloads and the EggNOG
# members file, so it takes a minute.
figures/funnel.svg figures/funnel.png tables/funnel.csv tables/funnel_supplementary.csv: ../config.yml ../data/eligible_proteins.parquet ../data/predictions.parquet ../scripts/build_filter_funnel.py
	cd .. && $(PYTHON) scripts/build_filter_funnel.py

# The share of proteins each stage keeps from the one before, from the funnel's counts,
# so it reruns without rereading the downloads. The paper does not use it.
figures/funnel_shares.svg figures/funnel_shares.png tables/funnel_shares.csv: ../config.yml tables/funnel.csv ../scripts/build_funnel_shares.py ../scripts/build_filter_funnel.py
	cd .. && $(PYTHON) scripts/build_funnel_shares.py

# The multi-host comparison: links shared between and specific to the hosts of each
# parasite with several, and why a host lacks a link another host carries.
figures/multi_host.svg figures/multi_host.png tables/multi_host.csv: ../config.yml ../data/predictions.parquet ../data/host_orthologs.parquet ../scripts/build_multi_host_figure.py
	cd .. && $(PYTHON) scripts/build_multi_host_figure.py

# The host orthologous groups at least half of each lifestyle reaches, over the parasites of
# human, and the groups each genus of several species reaches on its own.
figures/shared_ogs.svg figures/shared_ogs.png tables/shared_ogs.csv tables/shared_ogs_genus.csv: ../config.yml ../data/predictions.parquet ../scripts/build_shared_ogs.py
	cd .. && $(PYTHON) scripts/build_shared_ogs.py

# The same groups ranked within each lifestyle, so that the extracellular parasites do not
# outnumber the intracellular ones in the selection, by the genera that reach a group
# without its largest parasite group.
figures/shared_ogs_lifestyle.svg figures/shared_ogs_lifestyle.png tables/shared_ogs_lifestyle.csv: ../config.yml ../data/predictions.parquet ../scripts/build_shared_ogs.py ../scripts/build_shared_ogs_lifestyle.py
	cd .. && $(PYTHON) scripts/build_shared_ogs_lifestyle.py

# The groups the lifestyles share and those each reaches mostly on its own, in one heatmap.
figures/shared_ogs_blocks.svg figures/shared_ogs_blocks.png tables/shared_ogs_blocks.csv: ../config.yml ../data/predictions.parquet ../data/host_orthologs.parquet ../data/eligible_proteins.parquet ../scripts/build_shared_ogs.py ../scripts/build_shared_ogs_lifestyle.py ../scripts/build_shared_ogs_blocks.py
	cd .. && $(PYTHON) scripts/build_shared_ogs_blocks.py

# The host processes the parasites of human reach: GO enrichment of each parasite's host
# interactors against its lifestyle's pool, as the app tests it.
figures/parasite_go.svg figures/parasite_go.png tables/parasite_go.csv: ../config.yml ../data/predictions.parquet ../data/gos.parquet ../data/eligible_proteins.parquet ../app/web_utils.py ../scripts/build_parasite_go.py
	cd .. && $(PYTHON) scripts/build_parasite_go.py

# The same processes on equal terms: every parasite tested on the host proteins both
# lifestyles can reach, compared per genus.
figures/parasite_go_shared.svg figures/parasite_go_shared.png tables/parasite_go_shared.csv: ../config.yml ../data/predictions.parquet ../data/gos.parquet ../data/eligible_proteins.parquet ../app/web_utils.py ../scripts/build_parasite_go.py ../scripts/build_parasite_go_shared.py
	cd .. && $(PYTHON) scripts/build_parasite_go_shared.py

# The same processes selected as the shared groups are: those most parasites of each lifestyle
# are enriched for, then the commonest of each lifestyle.
figures/parasite_go_common.svg figures/parasite_go_common.png tables/parasite_go_common.csv tables/parasite_go_enriched.csv: ../config.yml ../data/predictions.parquet ../data/gos.parquet ../data/eligible_proteins.parquet ../app/web_utils.py ../scripts/build_parasite_go.py ../scripts/build_parasite_go_common.py
	cd .. && $(PYTHON) scripts/build_parasite_go_common.py

# The themes: the processes clustered on the host proteins the parasites reach in them.
figures/parasite_go_themes.svg figures/parasite_go_themes.png tables/parasite_go_themes.csv: ../config.yml ../data/eligible_proteins.parquet ../app/web_utils.py tables/parasite_go_enriched.csv ../scripts/build_parasite_go_themes.py
	cd .. && $(PYTHON) scripts/build_parasite_go_themes.py

# The shared groups and the common processes, each grouped by theme instead of by lifestyle.
figures/shared_ogs_themes.svg figures/shared_ogs_themes.png tables/shared_ogs_themes.csv figures/parasite_go_common_themes.svg figures/parasite_go_common_themes.png tables/parasite_go_common_themes.csv: ../config.yml ../data/predictions.parquet ../data/gos.parquet ../data/host_orthologs.parquet ../data/eligible_proteins.parquet ../app/web_utils.py tables/shared_ogs_blocks.csv tables/parasite_go_common.csv tables/parasite_go_themes.csv ../scripts/build_shared_ogs.py ../scripts/build_parasite_go.py ../scripts/build_shared_themes.py ../scripts/build_theme_blocks.py
	cd .. && $(PYTHON) scripts/build_theme_blocks.py

# How alike the interactomes of the parasites of human are, pair by pair.
figures/parasite_similarity.svg figures/parasite_similarity.png tables/parasite_similarity.csv tables/parasite_similarity_medians.csv: ../config.yml ../data/predictions.parquet ../scripts/build_parasite_similarity.py
	cd .. && $(PYTHON) scripts/build_parasite_similarity.py

# The case study: one host-parasite pair from parasite orthologous group to host cell type.
figures/case_study.svg figures/case_study.png tables/case_study_links.csv tables/case_study_cell_types.csv: ../config.yml ../data/predictions.parquet ../data/tissues_cell_types.parquet ../scripts/build_case_study.py
	cd .. && $(PYTHON) scripts/build_case_study.py

# The P. falciparum case study: the network narrowed to blood, erythrocytes and blood-only links.
figures/pf_case_study.svg figures/pf_case_study.png tables/pf_case_study_funnel.csv tables/pf_case_study_go.csv tables/pf_case_study_links.csv: ../config.yml ../data/predictions.parquet ../data/tissues_cell_types.parquet ../data/gos.parquet ../data/eligible_proteins.parquet ../scripts/build_pf_case_study.py ../scripts/explore_pf_case_study.py
	cd .. && $(PYTHON) scripts/build_pf_case_study.py

# The L. braziliensis case study: the app's body figures, its links in human and mouse,
# and the host orthologous groups of two parasite groups in each. Rereads the TISSUES downloads.
figures/lb_case_study.svg figures/lb_case_study.png tables/lb_case_study_ogs.csv tables/lb_case_study_specific.csv: ../config.yml ../data/predictions.parquet ../data/host_orthologs.parquet ../data/figure_tissues.parquet ../app/body_figure.py ../scripts/build_lb_case_study.py ../scripts/build_multi_host_figure.py
	cd .. && $(PYTHON) scripts/build_lb_case_study.py

# AlphaFold 3 Server models of case-study links against host-host references and random
# controls. Reads the results unpacked in data/alphafold/, which git ignores.
figures/alphafold.svg figures/alphafold.png tables/alphafold.csv: alphafold/jobs.csv ../scripts/build_alphafold_figure.py ../scripts/alphafold_results.py
	cd .. && $(PYTHON) scripts/build_alphafold_figure.py

# Links transferred from direct binding against their human reference complexes.
figures/alphafold_direct.svg figures/alphafold_direct.png tables/alphafold_direct.csv: alphafold/direct.csv ../scripts/build_alphafold_direct_figure.py ../scripts/alphafold_results.py
	cd .. && $(PYTHON) scripts/build_alphafold_direct_figure.py

# The predicted networks at a glance: interactions per parasite by host and by
# host-protein location.
figures/networks.svg figures/networks.png tables/networks.csv: ../config.yml ../data/predictions.parquet ../data/deeploc_localisations.parquet ../scripts/build_networks_figure.py
	cd .. && $(PYTHON) scripts/build_networks_figure.py

# The web interface figure: screenshots of the app (figures/web/*.png, taken from the
# running app by scripts/capture_web_screenshots.py) laid out as one figure.
figures/web_interface.svg figures/web_interface.png: $(wildcard figures/web/*.png) ../scripts/build_web_interface_figure.py
	cd .. && $(PYTHON) scripts/build_web_interface_figure.py

# Supplementary: how many STRING proteins of each host TISSUES annotates to each tissue
# at score 1. Rereads the TISSUES downloads.
figures/tissues_coverage.svg figures/tissues_coverage.png tables/tissues_coverage.csv: ../config.yml ../scripts/build_tissues_coverage.py
	cd .. && $(PYTHON) scripts/build_tissues_coverage.py

# Supplementary: the confidence scores of the predictions of every host-parasite pair.
figures/confidence.svg figures/confidence.png tables/confidence.csv: ../config.yml ../data/predictions.parquet ../scripts/build_confidence_figure.py
	cd .. && $(PYTHON) scripts/build_confidence_figure.py

# Supplementary: the DeepLoc 2 probabilities of every protein the localization filters
# decided on, kept or not. Rereads the TISSUES downloads.
figures/deeploc_pools_host.svg figures/deeploc_pools_host.png figures/deeploc_pools_parasite.svg figures/deeploc_pools_parasite.png tables/deeploc_pools.csv: ../config.yml ../scripts/build_deeploc_pools_figure.py ../scripts/build_deeploc_figure.py
	cd .. && $(PYTHON) scripts/build_deeploc_pools_figure.py

figures: figures/workflow.png figures/alphafold_direct.png figures/multi_host.png figures/shared_ogs.png figures/shared_ogs_themes.png figures/parasite_go_common_themes.png figures/parasite_similarity.png figures/case_study.png figures/networks.png figures/tissues_coverage.png figures/confidence.png figures/deeploc_pools_host.png figures/deeploc_pools_parasite.png figures/pf_case_study.png figures/web_interface.png

# The parasite table, in three renderings: .tex for the paper, .csv and .html
# for pasting into Google Sheets / Docs.
tables/parasites.tex: ../config.yml ../data/predictions.parquet ../scripts/build_parasite_table.py
	cd .. && $(PYTHON) scripts/build_parasite_table.py

# Supplementary Table S3: the parasite processes behind the predicted interactions.
tables/parasite_protein_go_enriched.csv: ../config.yml ../data/predictions.parquet ../data/gos.parquet ../data/eligible_proteins.parquet ../app/web_utils.py ../scripts/build_parasite_protein_go.py
	cd .. && $(PYTHON) scripts/build_parasite_protein_go.py

# Supplementary Table S2: the shared host groups, with the themes of those in the figure.
tables/shared_ogs_supplementary.csv: tables/shared_ogs.csv tables/shared_ogs_themes.csv ../scripts/build_shared_ogs_supplementary.py
	cd .. && $(PYTHON) scripts/build_shared_ogs_supplementary.py

tables: tables/parasites.tex tables/funnel_supplementary.csv tables/shared_ogs_supplementary.csv tables/parasite_protein_go_enriched.csv

# The rendered reference list as text and HTML, for pasting into a document.
# Reads paper.bbl, so it needs a build that kept it.
references:
	tectonic --keep-intermediates paper.tex
	cd .. && $(PYTHON) scripts/bbl_to_references.py

clean:
	rm -f paper.pdf paper.aux paper.bbl paper.bcf paper.blg paper.log \
	      paper.out paper.run.xml paper.synctex.gz

.PHONY: clean tables figures references

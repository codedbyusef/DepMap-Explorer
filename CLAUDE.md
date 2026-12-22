# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Commands

- Install dependencies: `Rscript requirements.R` (CRAN packages, and Bioconductor packages used only by `preprocess.R`: GO.db, org.Hs.eg.db, fgsea, BiocParallel). The app needs no Bioconductor package at runtime.
- Download the prebuilt data files: `Rscript get_data.R` (fetches from the GitHub Release `data-24Q4-v2` and checks `data/checksums.txt`).
- Deploy to shinyapps.io: run `get_data.R` first so `data/*.parquet` are in the bundle (about 750 MB, under the 1 GB Free/Starter limit). The data are DepMap Public 24Q4.
- Build the data files: `Rscript preprocess.R <raw_dir>`, where `<raw_dir>` holds `CRISPRGeneEffect.csv`, `OmicsCNGene.csv`, `OmicsSomaticMutations.csv` and `Model.csv` from the 24Q4 release. Run it once before the app (and again after a DepMap update). `Rscript preprocess.R effects` rebuilds the effect tables and all GO files from the existing `crispr.parquet` and `meta.parquet` (no raw CSVs needed). `Rscript preprocess.R go` redoes only the GO files from the existing `lineage_effects.parquet` and `pan_effects.parquet` (about 11 minutes, mostly GSEA). It writes Parquet files to `data/` (gitignored). The app stops at startup with a message if they are missing.
- Run the app: `Rscript -e 'shiny::runApp(".", port = 4321, launch.browser = FALSE)'`.
- Syntax check after edits: `Rscript -e 'invisible(parse("app.R"))'`.
- There is no test suite and no linter configured.

`preprocess.R` reads the wide CSVs in chunks of 2000 genes, so its peak memory stays low. Even so, run it with a memory cap, for example `systemd-run --user --scope -p MemoryMax=5G -p MemorySwapMax=0 Rscript preprocess.R <raw_dir>`. Reading the 1.4 GB copy number CSV whole was killed at that cap. The GOALL lookup is done in gene chunks for the same reason: done in one call it was OOM-killed when the machine had only about 3 GB free. The app never reads the raw files; it reads the Parquet files.

## Architecture

The app is `app.R` plus the one-off build script `preprocess.R`. `app.R` has four parts, in this order: constants, helper functions, the `ui` object (`page_sidebar` with a sidebar and a `navset_card_tab` of seven tabs), and `server`.

**Data files.** `preprocess.R` writes `crispr`, `copy_number` and `mutations` Parquet files sorted by gene with small row groups, plus `meta`, `lineage_effects`, `pan_effects`, `gene_go` and the GO files `go_terms`, `go_edges`, `go_ora`, `go_gsea`. `open_data()` in `app.R` runs once at startup into the global `DATA`, shared by all sessions. The three big tables and `gene_go` stay on disk as arrow datasets; the small ones are read into memory (GO terms and edges split by ontology). See `data/README.md`.

**Data flow.** `gene_frame()` takes the selected gene, filters the arrow datasets to that gene, `collect()`s only those rows, and returns one row per cell line. It joins CRISPR scores with metadata, copy number and mutation calls, then derives `altered`, `group` (WT/Altered) and `status`. `cohort()` filters `gene_frame()` by lineage. The first four tabs read from `cohort()` or `gene_frame()`; Gene Rankings and GO Hierarchy read the precomputed tables; the Dependency Plot reads raw scores for its genes. Keep this split: the gene filter is cached separately from the cancer filter, so changing the cancer type does not reload the gene.

**Altered definition.** A cell line is altered if it has a mutation call for the gene, or if `log_copy_number <= CN_LOSS_CUT`. The cutoff is 0.7311832. This is DepMap's own threshold for copy loss (heterozygous loss or deep deletion) on the log2(CN+1) scale, where diploid is about 1.0. Don't use a cutoff like 1.5 on this scale: it flags nearly every line as altered.

**Statistics.** `compare_groups()` runs `wilcox.test(alt, wt)` and `effsize::cohen.d(alt, wt)`. A positive d means WT lines are more dependent than altered lines. The sign was checked against group medians, so keep this direction.

**Rank genes by.** A sidebar radio (`rank_by`, default `dependency`) drives Gene Rankings, Dependency Plot and GO Hierarchy. `dependency` = the cohort's mean CRISPR score (`mean_effect`; `pan_effects` for All Cancer Types). `specificity` = Cohen's d of the lineage vs all others (as before). Lower is more dependent in both. Specificity with All Cancer Types shows `MSG_SPECIFICITY_ALL`. The PI asked for the dependency ranking in addition to specificity.

**Gene Rankings tab.** All genes in the cohort from `lineage_effects` / `pan_effects`, sorted by the ranking, as a rank plot (top N labelled, current gene in gold) and a DT table. Clicking a row updates the sidebar gene.

**Dependency Plot tab.** With `rank_by = specificity`: Cohen's d for the genes picked in the tab, selected lineage vs all other lineages. d is lineage minus others, so negative means the lineage is more dependent. Significance is Wilcoxon with BH across the genes shown, computed from raw scores read from `crispr.parquet` for just those genes. `GENE_PANEL` (23 cell death genes in three roles taken from the project figure: death suppressor, executioner, growth suppressor / other) only defines the preset groups, all ticked by default. The figure's ferroptosis suppressor (AIFM2) and sensitizer (ACSL4) groups were dropped because each held one gene; add them back only with complete gene lists. Any other gene can be added and shows as "added gene". With `rank_by = dependency` the x axis is the lineage's mean CRISPR score (hollow diamond: mean in other lineages; with All Cancer Types the mean over all lines and no test); outlines still mark the lineage-vs-others Wilcoxon q < 0.05. Ticking a group rewrites the selection as the ticked groups' genes plus added genes. The y-axis label colours use a vector `element_text()`, which ggplot2 warns is not officially supported. On 22Q2 the default groups reproduced the outlined genes in the project figure for kidney (VHL, TP53, MCL1, GPX4, BCL2L1, CASP9, PARP1) and the d values (VHL 1.69, TP53 1.28, GPX4 -0.67). On 24Q4 TP53 still matches (1.29) but VHL is 1.39 and GPX4 is -0.34, so the figure was probably made from an older release. The figure's test was inferred, not documented. `lineage_effects.parquet` is different: it uses a Welch test with BH across all genes and is used for Gene Rankings and to pick genes for GO enrichment.

**GO enrichment (preprocess.R).** For each lineage x metric (specificity, dependency; plus `__all__` for dependency) x ontology (BP, CC): ORA (hypergeometric = one-sided Fisher's exact, universe = all screened genes, GOALL annotation, term size 5–2000, BH across tested terms) and GSEA (`fgseaMultilevel`, seed 42, set size 10–500). ORA hit lists: specificity d <= -0.5 and q < 0.05; dependency `mean_effect <= DEP_CUT` (-0.5), about 1600 genes per lineage. GSEA ranks all genes by `cohen_d` or `mean_effect`; negative NES = term enriched among the more dependent / more lineage-selective genes. Rows with adj. p < 0.25 are stored; the app filters further. Regression check printed at the end: specificity / BP / cell-death / adj. p < 0.05 reproduces the old `go_enrichment.parquet` (61 terms in 9 lineages on 24Q4).

**GO Hierarchy tab.** Replaces the GOfan sunburst (GOfan is no longer a dependency). The whole BP (25,699 terms) or CC (4,052) ontology is drawn from `go_terms.parquet`: a radial layout computed in preprocess.R from the is_a + part_of DAG (radius = longest-path depth with three staggered sub-rings, angle from a spanning tree with leaf-proportional wedges). `regulates` edges are left out, so "regulation of …" terms that belong to the cell death subtree (which GOALL/OFFSPRING include via regulates) sit outside its wedge; they are tinted orange instead. Rendering is plotly `scattergl`: two background traces (other terms, cell-death subtree) drawn once per ontology, then five overlay traces (paths to root, enriched terms, the gene's terms, search matches plus the selected term, labels) that `go_layer_traces()` builds and an observer swaps with `plotlyProxy` (`deleteTraces` 2:6, then `addTraces`). `renderPlotly` seeds the overlays with `isolate()`, so keep exactly five overlay traces and two base traces if you change it. The payload is about 2.4 MB for BP (coordinates rounded to 3 decimals in `open_data()`). Clicking a point, a table row, or a single search hit sets `go_selected()`, shown in a detail card with a QuickGO link.

**Defaults.** Cancer type is All Cancer Types, gene is BCL2L1, and the WT/altered overlay is on. These are set in `DEFAULT_CANCER` and `DEFAULT_GENE`, and the reset button restores them.

**UI behaviour that is deliberate.**
- The gene selectize uses client-side matching over the full gene list. `server = FALSE` and `maxOptions = 50` are set so partial matches work. Don't switch back to server-side mode, because it misses partial matches.
- The download buttons are inside `conditionalPanel(condition = "input.gene && input.gene !== ''")`, so they only appear when a gene is selected.
- The app does not use `org.Hs.eg.db`; gene-to-GO lookups read `gene_go.parquet`. In `preprocess.R` it is attached and masks `dplyr::select`, so use `dplyr::select` after it is attached.
- With All Cancer Types, the specificity ranking is unavailable: Gene Rankings, Dependency Plot and GO Hierarchy show a prompt. The dependency ranking works with All Cancer Types.
- The Summary Statistics tab shows n, median, mean, min, max, the p-value, d and line counts. It has no interpretation sentence.

## Verification

Only the server logic and plot rendering (via `ggsave`) have been checked headlessly. The tabs and plots up to the 24Q4 move were checked in a browser by the user. Gene Rankings, the dependency mode of the Dependency Plot, and GO Hierarchy (including the `plotlyProxy` overlay swaps, clicks and table row selection) were added on 2026-12-04 and checked only with `testServer` so far. Source the app with `source("app.R", local = TRUE)`, then call `shiny::testServer(server, { session$setInputs(...) ... })`. `testServer` does not apply `update*` calls back to the inputs, so reset and default-setting behaviour needs a browser check.

## Repo

Default branch is `main`, remote `origin` is `github.com/codedbyusef/DepMap-Explorer` (public). `data/` holds only a README in git. The Parquet files are gitignored and built with `preprocess.R`.

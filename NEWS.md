# GeneExprLupusMx (development version)

## Breaking changes

- The package now requires R >= 4.0 (version 0.1.0 required R >= 3.5), because `download_data()` saves the data with `tools::R_user_dir()` (@mariameraz).
- `filtered_txi`, `dds` and `zscore_mat` are no longer available just by loading the package. Get them with `download_data()`, for example `filtered_txi <- download_data("filtered_txi")`.
- The lessons are no longer installed as vignettes, so `vignette()` only opens the "Get started" guides (`intro_es`, `intro_en`). The lessons are on the [website](https://eveliacoss.github.io/GeneExprLupusMx/).

## Smaller package

- The three largest objects (`filtered_txi`, `dds` and `zscore_mat`) are no longer installed with the package. They are files of the v0.1.0 GitHub release, and the new function `download_data()` downloads them the first time they are used and then reads the saved copy.
- Only the "Get started" guides (`intro_es`, `intro_en`) are installed as vignettes. The lessons, the functions guide and the data download page are now only on the [website](https://eveliacoss.github.io/GeneExprLupusMx/).
- Smaller figures, and the unused logo, `overview.png` and cell illustrations were removed.
- `MASS` is no longer in `Suggests`, since no lesson uses it.
- `tidyverse` is no longer in `Suggests`: the lessons load only the packages they use (`dplyr`, `tidyr`, `tibble`, `purrr`, `stringr` and `ggplot2`), which installs 31 fewer packages. `gprofiler2`, used in lessons 4, 5 and 7, is now in `Suggests` (@mariameraz).

## Installation

- The installation instructions (README, website, vignettes and lessons) now use `pak::pak()`, which also installs the Bioconductor packages. The `biocViews` field was removed from `DESCRIPTION`.
- Each lesson starts with the line to install the packages it uses.
- The README and the "Get started" guides explain how to install all the suggested packages at once with `pak::pak("EveliaCoss/GeneExprLupusMx", dependencies = TRUE)`, including those used only inside the functions, such as `org.Hs.eg.db` and `rrvgo` (@mariameraz).

## Functions

- New `download_data()` to get `filtered_txi`, `dds` and `zscore_mat`. It must be called in every session: it only downloads the first time, from the v0.1.0 release (the data of the article and the lessons), and then reads the saved copy (@mariameraz). If the cache folder is not writable, it warns that the data will be downloaded again next time.
- `processGO()` and `Reduce_GOTerm()` were renamed `process_go()` and `reduce_go_terms()`, so that all the functions follow the same style (`snake_case`). The old names still work, but are deprecated and show a warning.
- New functions, which were written inside the lessons and are now in the package so they can be reused with other data (@mariameraz):
  - `classify_degs()` classifies the genes of a differential expression table as `Up-regulated`, `Down-regulated` or `Unchanged`, with thresholds for `padj` and the log2 fold change.
  - `plot_volcano()`, `plot_gene_dots()`, `plot_lfc_heatmap()` and `plot_interaction()` draw the volcano plots (lesson 3), the dot plots (lesson 4), the LFC heatmaps (lesson 5) and the interaction plots (lesson 7).
  - `expand_go_genes()` splits the genes of a g:Profiler enrichment table into one row per term and gene, and `gene_processes()` assigns each gene its specific process (the term with the fewest genes) and its parent process (the term with the most genes).
- `create_heatmap()` was renamed `create_expression_heatmap()`, to make clear that it draws gene expression heatmaps. The old name still works, but is deprecated and shows a warning. `split` is now `NULL` by default, and the `common_names` argument was removed: it only set the size of the side bar, which now always has one cell per row of `mat`, so they can no longer differ (@mariameraz).
- `process_go()` and `reduce_go_terms()` have new arguments for the minimum number of GO terms (`min_terms`, 40 by default), the similarity threshold of `rrvgo::reduceSimMatrix()` (`threshold`, 0.7 by default) and the size and resolution of the bar plot (`width`, `height` and `dpi`). Their error message about files with more than one object is now in English, like the other messages (@mariameraz).
- `get_heatmap_mat()` now works with fewer than 1000 genes: it uses `DESeq2::varianceStabilizingTransformation()` instead of `DESeq2::vst()`, which needs at least 1000 (@peremoles).
- `plot_volcano()` now accepts the output of `DESeq2::results()`: if there is no `gene` column, it takes the gene names from the row names (@peremoles).
- `classify_degs()` (and so `plot_volcano()`) checks that `lfc_threshold` is a single number >= 0, that `padj_threshold` is a single number in (0, 1], and that the `log2FoldChange` and `padj` columns are numeric. `plot_gene_dots()` and `plot_interaction()` check that `group_levels` and `x_levels` contain exactly the categories in the data, instead of silently returning `NA` (@peremoles).
- `plot_gene_dots()` uses a fixed color scale: white at 0, blue below and red above, from -2 to 2. Before, the scale depended on the minimum and maximum of each plot, so when all the means had the same sign the colors were wrong (for example, a mean above the average drawn in blue), and the same Z-score could have different colors in different plots. Its help page now says that `mat` must contain Z-scores (@peremoles).
- `process_go()` (and so `reduce_go_terms()`) joins the input table with the output of rrvgo by GO ID instead of by term name. The names of g:Profiler and GO.db do not always match (for example, "protein localization" and "intracellular protein localization"), so some terms per dataset were lost without warning (for example, 4 of 1,200 in `Ctrl_UP_moDC`) in `geneListAndGOterms_*.RData`. The saved table keeps the term names of the input and no longer has the `go` column, which repeated `go_id` (@peremoles).
- `reduce_go_terms()` computes the information content of GO:BP (`GOSemSim::godata()`) once and reuses it for every file, through the new `semdata` argument of `process_go()`. This saves about 3 seconds per file after the first one. `GOSemSim` is now in `Suggests` (@peremoles).
- The messages of `process_go()` and `reduce_go_terms()`, including those of rrvgo and GOSemSim, can be silenced with `options(GeneExprLupusMx.quiet = TRUE)`; warnings and errors are still shown (@peremoles).
- All the functions check their arguments and stop with a message that names the argument and the values it accepts, instead of returning wrong results without a warning or failing with errors from other packages:
  - `plot_interaction()` accepts a single `gene` and requires one color per group in `colors`; `plot_gene_dots()` requires a panel for every gene in `gene_groups`; `plot_lfc_heatmap()` checks `process_levels`, `row_split`, `row_annotation`, `col`, `title` and `title_rot`; and `plot_volcano()` requires `n_labels >= 0`.
  - `plot_gene_dots()`, `plot_interaction()`, `plot_lfc_heatmap()` and `create_expression_heatmap()` require a numeric matrix or data frame (data frames are converted to a matrix, so `plot_interaction()` no longer returns `NA` means with them); `create_expression_heatmap()` also checks `color`, `split` and `use_raster_flag`.
  - `get_heatmap_mat()` requires a `DESeqDataSet` and checks the sample IDs in `sample_order`.
  - `expand_go_genes()` and `gene_processes()` warn about `sources` that are not in the table, and list the available ones.
  - `process_go()` checks that `f`, `outdir` and `figdir` exist and the numeric arguments, and skips (with a message) files whose object is not a data frame or lacks `go_id`, `term` or `p.adjust`. `reduce_go_terms()` checks that `indir` exists and tells when it has no `UP_GO_*.RData` or `DOWN_GO_*.RData` files (@peremoles).
- New examples in the help pages: `plot_volcano()` with the genes in the row names (as in `DESeq2::results()`), `get_heatmap_mat()` with a subset of samples, `create_expression_heatmap()` with `split`, `plot_gene_dots()` with `group_levels`, `plot_lfc_heatmap()` with `process_levels`, one title per block and other colors, `expand_go_genes()` with the available `sources`, and `reduce_go_terms()` with the files it saves.
- The help pages describe the restrictions of each argument, the files saved by `process_go()` and `reduce_go_terms()`, and that `get_heatmap_mat()` computes the Z-scores with all the samples of `dds_object` even when `sample_order` is a subset.
- `create_expression_heatmap()`, `get_heatmap_mat()` and `process_go()` check their suggested packages with `rlang::check_installed()`, which offers to install the missing ones in interactive sessions.

## Lessons

- The home page and the "Get started" guides explain why the data are called `filtered_txi` (repeated genes were removed; it is not filtered by expression) and `metadata_cleaned`, and that each lesson can be run on its own but builds on the previous ones (@mariameraz).
- Lesson 1 describes each column of `volunteer_info`, shows how to tell apart the two meanings of `NA` in `GCC_dose_mg` (no glucocorticoids or dose not recorded), computes the percentage of each treatment over the patients with the value recorded and why the ages of the groups are compared (@mariameraz).
- Lesson 2 explains that Salmon quantifies transcripts and `tximport` sums them into gene counts, points to the article for the preprocessing details, compares the PCA with all genes and with the 500 most variable genes, and gets `dds` and `zscore_mat` with `download_data()` (@mariameraz).
- Lesson 3 warns that lowly expressed genes pass the filter of `get_heatmap_mat()` and shows how to remove them before computing the matrix (@mariameraz).
- Lesson 7 explains why it fits a new `dds` instead of reusing the one from lesson 2 (@mariameraz).
- The "Common beginner mistakes" sections are now called "Common mistakes" (@mariameraz).
- The example to load the data from GitHub in "Data download" now downloads the `.rda` file before loading it, since `load()` cannot read the xz-compressed files directly from the URL (@peremoles).

## Documentation

- `?volunteer_info` says that the table comes from Table S1 of the supplementary material of the article (file `Table 1.xlsx`), that it keeps the column names of that table (`GCC_drug` and `GCC_dose_mg` split `Treatment_GCC`), and lists the abbreviations.
- `?isg_genes` now cites the correct DOI of the list of interferon-stimulated genes of Yu et al. (2025) (@peremoles).
- The example of `get_heatmap_mat()` is now inside `\donttest{}`, because loading DESeq2 can take more than 5 seconds, the time limit of `R CMD check --as-cran` (@peremoles).

## Website

- On wide screens (1400 px or more) with a large browser font, the sidebar no longer moves to the end of the page (@mariameraz).
- `?GeneExprLupusMx` now opens the help page of the package, with its description and links.
- The first paragraph of the README and the home page links the original article and gives its title.
- New section in the README and the home page on what is in Spanish and English.
- New badge with the status of the rOpenSci software review.
- The package now has a logo, shown in the README and on the website (also as the browser tab icon).
- New English title, "Lupus RNA-Seq Data from Mexican Women with Bilingual Lessons", which follows CRAN's style (Title Case, under 65 characters). The package citation uses it too.
- New "Shinyapp" section in the README and the home page sidebar, with a link to the [GeneExprLupusMx Shinyapp](https://github.com/EveliaCoss/GeneExprLupusMx_shinyapp) (for now, only in Spanish).

## Contributing

- New contributing guide (`CONTRIBUTING.md`) and issue templates to report a bug or suggest an idea, in Spanish and English.
- The code of conduct is now adapted from the [VieRnes de Bioinformática Code of Conduct](https://viernesbioinformatica.github.io/codigo/).
- The contributing guide asks to check that the website builds with `pkgdown::build_site()` when a pull request changes the lessons, the README or the documentation (@mariameraz).

## Tests

- The tests use snapshots (`expect_snapshot()`) for messages, custom expectations for the results tables, and `withr::local_seed()`. Each test that needs the internet skips when offline. The package now suggests testthat >= 3.3.0.
- The helper functions and objects of the tests are in `tests/testthat/helper-fixtures.R`, so each `test-*.R` file only has `test_that()` blocks (@peremoles).

# GeneExprLupusMx 0.1.0

First public release of GeneExprLupusMx, archived in Zenodo.

## Lessons

- Learning path with seven lessons that reproduce the article's figures, plus a getting-started guide, in Spanish (`*_es`) and English (`*_en`):
  - `intro`: getting started with the package.
  - `clinical` (Lesson 1): descriptive statistics, Table 1 and Figure S3.
  - `intro_RNAseq` (Lesson 2): import, normalization, *heatmaps* and PCA; Figure S2.
  - `l3_DEGs` (Lesson 3): differential expression SLE vs Ctrl; Figure 2.
  - `l4_GOterms` (Lesson 4): functional enrichment with g:Profiler; Figures 3 and S4, hypergeometric and Fisher's exact tests of ISG enrichment, and Spearman correlation between ISGs and SLEDAI (supplementary tables).
  - `l5_DEGs_monocytes_diff` (Lesson 5): differentiation of monocytes into dendritic cells; Figures 4 and 5.
  - `l6_DEGs_tolDcs` (Lesson 6): transcriptional signature of tolDCs; Figure 6, and genes concordant and divergent with the Robertson et al. signature.
  - `l7_DEGs_between_groups` (Lesson 7): interaction model `Group:Cell_type`; Figures 7A and 7B, and supplementary figure of expression trajectories of the interaction DEGs.
- Guide on how to use the package functions (`functions_es`, `functions_en`), with real examples of `get_heatmap_mat()`, `create_heatmap()`, `processGO()` and `Reduce_GOTerm()`.
- Lesson 7 ends with an illustrative figure summarizing the findings of the learning path.
- Data download pages in Spanish and English (`download_es`, `download_en`).
- Each lesson opens with an illustrative summary image (after the glossary), in Spanish and English: input data, the lesson steps with its real figures, key findings and checkpoints.
- Each lesson includes a glossary, lesson map, challenges with solutions, figure and table captions with values computed in the code, and per-language navigation buttons.
- Lessons harmonized: same step format, unified glossary, prerequisites with full titles, and captions for every figure and table (including Table 1).

## Data

- New reference data: `volunteer_info`, `biotype_summary`, `sle_genes`, `isg_genes`, `moDC_genes`, `dc_genes`, `tolDC_genes`.
- New checkpoints between lessons: `dds`, `zscore_mat`, `de_results`, `go_results`, `de_celltype_results`, `go_celltype_results`, `de_interaction_results`, `go_interaction_results`.
- Scripts in `data-raw/` to regenerate each object (archived g:Profiler, version e113).
- Corrected documentation of `filtered_txi` and `metadata_cleaned`.

## Functions

- `get_heatmap_mat()`, `create_heatmap()` (rasterization off by default), `processGO()` and `Reduce_GOTerm()`.

## Website and documentation

- New home page (`index.Rmd`) with the Overview image and lesson table.
- Bilingual README (Spanish and English).
- Changelog in Spanish (`articles/news_es.html`) and English (this file).
- `inst/CITATION` file: `citation("GeneExprLupusMx")` returns the package citation; the data citations (article and Zenodo dataset) are listed in the citation sections of the website and README. The package Zenodo DOI is pending.
- pkgdown menus: Getting started, Tutorials (Spanish and English lessons), Functions, data download and changelog; navigation buttons with white text.

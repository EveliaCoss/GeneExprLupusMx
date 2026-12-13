# plot_gene_dots and plot_interaction check the order of the groups

    Code
      plot_gene_dots(mat, "A", group_levels = levels)
    Condition
      Error:
      ! `group_levels` must contain exactly the categories in the data, in the order to plot them: Ctrl_moDC, Ctrl_monocyte, Ctrl_tolDC, SLE_moDC, SLE_monocyte, SLE_tolDC.
    Code
      plot_gene_dots(mat, "A", group_levels = levels[-4])
    Condition
      Error:
      ! `group_levels` must contain exactly the categories in the data, in the order to plot them: Ctrl_moDC, Ctrl_monocyte, Ctrl_tolDC, SLE_moDC, SLE_monocyte, SLE_tolDC.
    Code
      plot_interaction(mat, "A", x_levels = c("monocyte", "moDc", "tolDC"))
    Condition
      Error:
      ! `x_levels` must contain exactly the categories in the data, in the order to plot them: moDC, monocyte, tolDC.
    Code
      plot_interaction(mat, "A", x_levels = c("monocyte", "moDC"))
    Condition
      Error:
      ! `x_levels` must contain exactly the categories in the data, in the order to plot them: moDC, monocyte, tolDC.

# plot_gene_dots and plot_interaction check mat, gene and the colors

    Code
      plot_gene_dots(matrix(as.character(mat), 3, dimnames = dimnames(mat)), "A")
    Condition
      Error:
      ! `mat` must be a numeric matrix or data frame (genes in rows, samples in columns).
    Code
      plot_gene_dots(mat, c("A", "B"), gene_groups = c(A = "UP"))
    Condition
      Error:
      ! `gene_groups` must assign every gene in `genes` to a panel. Missing: B.
    Code
      plot_interaction(matrix(as.character(mat), 3, dimnames = dimnames(mat)), "A")
    Condition
      Error:
      ! `mat` must be a numeric matrix or data frame (genes in rows, samples in columns).
    Code
      plot_interaction(mat, c("A", "B"))
    Condition
      Error:
      ! `gene` must be a single gene name. To compare several genes, call plot_interaction() once per gene.
    Code
      plot_interaction(mat, "A", colors = c(SLE = "red"))
    Condition
      Error:
      ! `colors` must be a named vector with one color per group. Missing: Ctrl.

# plot_lfc_heatmap checks its arguments

    Code
      plot_lfc_heatmap(list(1, 2))
    Condition
      Error:
      ! `lfc_mat` must be a numeric matrix or data frame (genes in rows, comparisons in columns).
    Code
      plot_lfc_heatmap(lfc_mat, process = c("p1", "p2", "p2"), process_levels = "p1")
    Condition
      Error:
      ! `process_levels` must contain exactly the categories in the data, in the order to plot them: p1, p2.
    Code
      plot_lfc_heatmap(lfc_mat, row_annotation = "x")
    Condition
      Error:
      ! `row_annotation` must be made with ComplexHeatmap::rowAnnotation().
    Code
      plot_lfc_heatmap(lfc_mat, row_split = c("a", "b", "c"))
    Condition
      Error:
      ! `row_split` must have one value per comparison (column of `lfc_mat`, 2), not 3.
    Code
      plot_lfc_heatmap(lfc_mat, col = 1:3)
    Condition
      Error:
      ! `col` must be a color function made with circlize::colorRamp2() or a character vector of colors.
    Code
      plot_lfc_heatmap(lfc_mat, process = c("p1", "p2", "p2"), title = c("a", "b",
        "c"))
    Condition
      Error:
      ! `title` must have length 1 or one title per block (2), not 3.
    Code
      plot_lfc_heatmap(lfc_mat, title_rot = "90")
    Condition
      Error:
      ! `title_rot` must be a single number (degrees).


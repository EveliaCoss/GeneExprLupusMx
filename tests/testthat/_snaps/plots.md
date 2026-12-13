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


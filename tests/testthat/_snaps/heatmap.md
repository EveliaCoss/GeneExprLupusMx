# get_heatmap_mat checks dds_object and sample_order

    Code
      get_heatmap_mat(matrix(1:4, 2))
    Condition
      Error:
      ! `dds_object` must be a DESeqDataSet, not a matrix. Create it with DESeq2::DESeqDataSetFromMatrix().
    Code
      get_heatmap_mat(small_dds, sample_order = c("S1", "S9"))
    Condition
      Error:
      ! Sample(s) in `sample_order` not found in the column names of `dds_object`: S9.

# create_expression_heatmap checks its arguments

    Code
      create_expression_heatmap(list(1, 2), color = "black")
    Condition
      Error:
      ! `mat` must be a numeric matrix or data frame (genes in rows, samples in columns).
    Code
      create_expression_heatmap(mat, color = c("red", "blue"))
    Condition
      Error:
      ! `color` must be a single color, for example "black" or "gold1".
    Code
      create_expression_heatmap(mat, color = "black", split = 1:3)
    Condition
      Error:
      ! `split` must have one value per column of `mat` (20), not 3.
    Code
      create_expression_heatmap(mat, color = "black", use_raster_flag = "yes")
    Condition
      Error:
      ! `use_raster_flag` must be TRUE or FALSE.


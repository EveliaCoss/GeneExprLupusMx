# classify_degs checks the thresholds and the column types

    Code
      classify_degs(small_res(), lfc_threshold = -1)
    Condition
      Error:
      ! `lfc_threshold` must be a single number >= 0.
    Code
      classify_degs(small_res(), lfc_threshold = c(1, 2))
    Condition
      Error:
      ! `lfc_threshold` must be a single number >= 0.
    Code
      classify_degs(small_res(), padj_threshold = 0)
    Condition
      Error:
      ! `padj_threshold` must be a single number in (0, 1].
    Code
      classify_degs(small_res(), padj_threshold = 2)
    Condition
      Error:
      ! `padj_threshold` must be a single number in (0, 1].

---

    Code
      classify_degs(res)
    Condition
      Error:
      ! Column(s) of `res` must be numeric: log2FoldChange.

# plot_volcano checks n_labels

    Code
      plot_volcano(small_res(), n_labels = -1)
    Condition
      Error:
      ! `n_labels` must be a single number >= 0.
    Code
      plot_volcano(small_res(), n_labels = "a")
    Condition
      Error:
      ! `n_labels` must be a single number >= 0.


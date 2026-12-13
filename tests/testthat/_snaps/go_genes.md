# expand_go_genes warns about sources that are not in go_res

    Code
      long <- expand_go_genes(small_go(), sources = c("REAC", "GO:BPP"))
    Condition
      Warning:
      Source(s) not found in `go_res$source`: GO:BPP. Available: GO:BP, REAC.


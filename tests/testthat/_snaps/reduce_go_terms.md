# process_go checks the file, the folders and the numbers

    Code
      process_go("missing.RData", "UP", dirs$outdir, dirs$figdir)
    Condition
      Error:
      ! `f` must be the path of an existing .RData file. Not found: missing.RData.
    Code
      process_go(f, "UP", "missing_dir", dirs$figdir)
    Condition
      Error:
      ! `outdir` must be an existing directory. Not found: missing_dir. Create it with dir.create().
    Code
      process_go(f, "UP", dirs$outdir, "missing_dir")
    Condition
      Error:
      ! `figdir` must be an existing directory. Not found: missing_dir. Create it with dir.create().
    Code
      process_go(f, "UP", dirs$outdir, dirs$figdir, min_terms = 0)
    Condition
      Error:
      ! `min_terms` must be a single number > 0.
    Code
      process_go(f, "UP", dirs$outdir, dirs$figdir, dpi = "high")
    Condition
      Error:
      ! `dpi` must be a single number > 0.
    Code
      process_go(f, "UP", dirs$outdir, dirs$figdir, threshold = 2)
    Condition
      Error:
      ! `threshold` must be a single number between 0 and 1.

# reduce_go_terms checks indir and tells when there are no files

    Code
      reduce_go_terms("missing_dir", dirs$outdir, dirs$figdir)
    Condition
      Error:
      ! `indir` must be an existing directory. Not found: missing_dir.

---

    Code
      res <- reduce_go_terms(dirs$indir, dirs$outdir, dirs$figdir)
    Message
      No UP_GO_*.RData or DOWN_GO_*.RData files found in <indir>.

# process_go skips files without the required columns or with few GO terms

    Code
      process_go(f_not_df, "UP", dirs$outdir, dirs$figdir)
    Message
      
      ------------------------------------
      Dataset: notdf
      ------------------------------------
      The object in the file is not a data frame. Skipping file: <indir>/UP_GO_notdf.RData

---

    Code
      res <- process_go(f_no_id, "UP", dirs$outdir, dirs$figdir)
    Message
      
      ------------------------------------
      Dataset: noid
      ------------------------------------
      Missing column(s) go_id. Skipping file: <indir>/UP_GO_noid.RData

---

    Code
      process_go(f_few, "DOWN", dirs$outdir, dirs$figdir)
    Message
      
      ------------------------------------
      Dataset: few
      ------------------------------------
      Dataset has fewer than 40 unique GO terms. Skipping.

# process_go skips GO IDs that are not in org.Hs.eg.db

    Code
      suppressWarnings(process_go(f, "UP", dirs$outdir, dirs$figdir))
    Message
      
      ------------------------------------
      Dataset: bad
      ------------------------------------
      Create simMatrix
      preparing gene to GO mapping data...
      preparing IC data...
      Invalid simMatrix structure. Skipping dataset: bad

# reduce_go_terms processes every UP_GO_ and DOWN_GO_ file in a folder

    Code
      res <- reduce_go_terms(dirs$indir, dirs$outdir, dirs$figdir)
    Message
      preparing gene to GO mapping data...
      preparing IC data...
      
      ------------------------------------
      Dataset: first
      ------------------------------------
      Dataset has fewer than 40 unique GO terms. Skipping.
      
      ------------------------------------
      Dataset: second
      ------------------------------------
      Dataset has fewer than 40 unique GO terms. Skipping.

# reduce_go_similarity returns NULL with a message if rrvgo fails

    Code
      res <- reduce_go_similarity(bar_data, "test", semdata = "mocked")
    Message
      Create simMatrix
      Failed to calculate simMatrix: boom
      Invalid simMatrix structure. Skipping dataset: test

# reduce_go_similarity returns NULL with a message if the reduction fails

    Code
      res <- reduce_go_similarity(bar_data, "test", semdata = "mocked")
    Message
      Create simMatrix
      Reduce semantic similarity
      reduceSimMatrix() failed: boom
      No reduced terms could be computed.

# process_go reuses semdata and gives the same result

    Code
      process_go(f, "UP", dirs$outdir, dirs$figdir, semdata = "x")
    Condition
      Error:
      ! `semdata` must be made with GOSemSim::godata(annoDb = "org.Hs.eg.db", ont = "BP").


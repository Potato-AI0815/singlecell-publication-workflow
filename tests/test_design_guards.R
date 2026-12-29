# tests/test_design_guards.R
# Offline synthetic regression tests for the shared design guards in
# R/00_utils.R and for stages 08/09 (R/08_composition.R, R/09_pseudobulk_de.R).
#
# Run from the repository root:
#   Rscript tests/test_design_guards.R
#
# All inputs are synthetic and generated in memory; no user data and no
# network access. Temporary artifacts go to a unique tempfile() directory
# (never a fixed path) and are removed when the script finishes; no fixed
# directory is ever deleted.
#
options(stringsAsFactors = FALSE, width = 160)

.script_arg <- grep("^--file=", commandArgs(), value = TRUE)
.script_path <- if (length(.script_arg)) sub("^--file=", "", .script_arg[[1]]) else file.path("tests", "test_design_guards.R")
root <- normalizePath(file.path(dirname(.script_path), ".."), winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "00_utils.R"))

scratch <- tempfile(pattern = "design_guards_")
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)

pass <- 0L; fail <- 0L; failed <- character()
ok <- function(name, cond) {
  if (isTRUE(cond)) { pass <<- pass + 1L; cat(sprintf("PASS  %s\n", name)) }
  else { fail <<- fail + 1L; failed <<- c(failed, name); cat(sprintf("FAIL  %s\n", name)) }
}
ok_eq <- function(name, a, b) ok(name, isTRUE(all.equal(a, b)))
ok_err <- function(name, expr, pattern = NULL) {
  e <- tryCatch({ force(expr); NULL }, error = function(e) e)
  ok(name, !is.null(e) && (is.null(pattern) || grepl(pattern, conditionMessage(e), ignore.case = TRUE)))
}

main <- function() {
  ## -----------------------------------------------------------------------
  ## Part 1: validate_design unit tests (synthetic sample-level tables)
  ## -----------------------------------------------------------------------
  mk_df <- function(samp, pat, cond) {
    d <- data.frame(sample_id = samp, condition = cond, stringsAsFactors = FALSE)
    if (!is.null(pat)) d$patient_id <- pat
    d
  }

  ## --- zero-row inputs must not error ---
  d_zero_scope <- mk_df(c("S1", "S2"), c("P1", "P2"), c("Other", "Other"))
  r <- tryCatch(validate_design(d_zero_scope, "Ctrl", "Treat"), error = function(e) e)
  ok("zero in-scope rows: no error, NOT_EVALUABLE",
     !inherits(r, "error") && identical(r$status, "NOT_EVALUABLE") && nrow(r$audit) == 0L)
  r <- tryCatch(validate_design(d_zero_scope[0, ], "Ctrl", "Treat"), error = function(e) e)
  ok("zero-row data frame: no error, NOT_EVALUABLE",
     !inherits(r, "error") && identical(r$status, "NOT_EVALUABLE") && nrow(r$audit) == 0L)

  ## --- paired designs ---
  d <- mk_df(paste0("S", 1:8), rep(paste0("P", 1:4), each = 2), rep(c("Ctrl", "Treat"), times = 4))
  vd <- validate_design(d, "Ctrl", "Treat", paired = TRUE, min_rep = 3)
  ok_eq("paired complete pairs: status EVALUABLE", vd$status, "EVALUABLE")
  ok_eq("paired complete pairs: n_pairs = 4", vd$n_pairs, 4L)
  ok_eq("paired complete pairs: n_reference = 4", vd$n_reference, 4L)
  ok_eq("paired complete pairs: n_target = 4", vd$n_target, 4L)
  ok("paired complete pairs: all rows included", all(vd$audit$included))
  ok("paired complete pairs: paired_effective TRUE", isTRUE(vd$paired_effective))
  ok_eq("paired complete pairs: unit patient_id", vd$unit, "patient_id")

  # unmatched patient (singleton after filtering) is explicitly excluded
  d2 <- rbind(d, mk_df("S9", "P5", "Ctrl"))
  vd2 <- validate_design(d2, "Ctrl", "Treat", paired = TRUE, min_rep = 3)
  ok_eq("paired unmatched singleton: pairs unchanged", vd2$n_pairs, 4L)
  ok("paired unmatched singleton: S9 excluded", !vd2$audit$included[vd2$audit$sample_id == "S9"])
  ok("paired unmatched singleton: reason recorded",
     grepl("unmatched", vd2$audit$reason[vd2$audit$sample_id == "S9"]))

  # duplicated patient x condition: no arbitrary pickup, no pseudo-replication
  d3 <- rbind(d, mk_df(c("S10a", "S10b", "S10c"), c("P6", "P6", "P6"), c("Ctrl", "Ctrl", "Treat")))
  vd3 <- validate_design(d3, "Ctrl", "Treat", paired = TRUE, min_rep = 3)
  p6 <- vd3$audit$patient_id == "P6"
  ok("paired duplicate patient x condition: no P6 row included", !any(vd3$audit$included[p6]))
  ok("paired duplicate patient x condition: reason recorded",
     all(grepl("duplicated patient x condition", vd3$audit$reason[p6])))
  ok_eq("paired duplicate patient x condition: pairs unchanged", vd3$n_pairs, 4L)

  # missing patient_id under paired design
  d4 <- d; d4$patient_id[1] <- NA_character_
  vd4 <- validate_design(d4, "Ctrl", "Treat", paired = TRUE, min_rep = 3)
  ok("paired missing patient_id: row excluded", !vd4$audit$included[1])
  ok("paired missing patient_id: reason recorded", grepl("patient_id missing", vd4$audit$reason[1]))
  ok_eq("paired missing patient_id: partner cascades to unmatched", vd4$n_pairs, 3L)

  # paired=TRUE with no valid patient_id at all: NOT_EVALUABLE, no downgrade
  d5 <- mk_df(paste0("S", 1:8), NA_character_, rep(c("Ctrl", "Treat"), times = 4))
  vd5 <- validate_design(d5, "Ctrl", "Treat", paired = TRUE, min_rep = 3)
  ok_eq("paired without patient_id: NOT_EVALUABLE", vd5$status, "NOT_EVALUABLE")
  ok("paired without patient_id: no downgrade to unpaired",
     !isTRUE(vd5$paired_effective) && vd5$n_pairs == 0L)
  ok("paired without patient_id: every row explicitly excluded",
     !any(vd5$audit$included) && all(!is.na(vd5$audit$reason)))

  # paired=TRUE but patients never span groups: zero pairs, no downgrade despite 4v4
  d6 <- mk_df(paste0("S", 1:8), paste0("P", 1:8), rep(c("Ctrl", "Treat"), times = 4))
  vd6 <- validate_design(d6, "Ctrl", "Treat", paired = TRUE, min_rep = 3)
  ok_eq("paired disjoint patients: NOT_EVALUABLE", vd6$status, "NOT_EVALUABLE")
  ok_eq("paired disjoint patients: zero pairs", vd6$n_pairs, 0L)

  # reference and target must be distinct
  ok_err("identical reference/target rejected", validate_design(d, "Ctrl", "Ctrl"), "distinct")

  ## --- min_rep validation ---
  d_mr <- mk_df(paste0("S", 1:4), paste0("P", 1:4), rep(c("A", "B"), each = 2))
  for (mr in list(0, -1, 2.5, Inf, NA, "abc")) {
    ok_err(paste("min_rep rejected:", deparse(mr)),
           validate_design(d_mr, "A", "B", min_rep = mr), "positive whole number")
  }
  ok_eq("min_rep positive whole number accepted",
        validate_design(d_mr, "A", "B", min_rep = 2)$status, "EVALUABLE")

  ## --- missing / blank sample_id is never admitted ---
  d_sid <- mk_df(c("S1", NA, "", "S4"), c("P1", "P2", "P3", "P4"), c("A", "A", "B", "B"))
  vd_sid <- validate_design(d_sid, "A", "B", paired = FALSE, min_rep = 1)
  bad_sid <- is.na(vd_sid$audit$sample_id) | !nzchar(vd_sid$audit$sample_id)
  ok("missing/blank sample_id: rows excluded", any(bad_sid) && !any(vd_sid$audit$included[bad_sid]))
  ok("missing/blank sample_id: reason recorded",
     all(grepl("missing or blank sample_id", vd_sid$audit$reason[bad_sid])))
  ok_eq("missing/blank sample_id: only valid rows counted",
        c(vd_sid$n_reference, vd_sid$n_target), c(1L, 1L))

  ## --- unpaired designs ---
  d7 <- mk_df(paste0("S", 1:6), paste0("P", 1:6), rep(c("Ctrl", "Treat"), each = 3))
  vd7 <- validate_design(d7, "Ctrl", "Treat", paired = FALSE, min_rep = 3)
  ok_eq("unpaired unique patients: EVALUABLE", vd7$status, "EVALUABLE")
  ok_eq("unpaired unique patients: unit patient_id", vd7$unit, "patient_id")
  ok_eq("unpaired unique patients: n 3v3", c(vd7$n_reference, vd7$n_target), c(3L, 3L))

  # same patient repeated within one condition (pseudo-replication intercept)
  d8 <- mk_df(c(paste0("S", 1:6), "S7"), c(paste0("P", 1:6), "P1"), c(rep(c("Ctrl", "Treat"), each = 3), "Ctrl"))
  vd8 <- validate_design(d8, "Ctrl", "Treat", paired = FALSE, min_rep = 3)
  p1 <- vd8$audit$patient_id == "P1"
  ok("unpaired same-person repeat: all P1 rows excluded", !any(vd8$audit$included[p1]))
  ok("unpaired same-person repeat: reason recorded",
     all(grepl("repeated within condition", vd8$audit$reason[p1])))
  ok_eq("unpaired same-person repeat: Ctrl n drops to 2", vd8$n_reference, 2L)
  ok_eq("unpaired same-person repeat: DESCRIPTIVE below min_rep", vd8$status, "DESCRIPTIVE")

  # same ID twice in A and once in B: ALL rows of that patient must be excluded
  d_abb <- mk_df(c("S1", "S2", "S3", "S4", "S5"), c("PX", "PX", "PX", "P2", "P3"), c("A", "A", "B", "A", "B"))
  vd_abb <- validate_design(d_abb, "A", "B", paired = FALSE, min_rep = 1)
  px <- vd_abb$audit$patient_id == "PX"
  ok("unpaired A-twice-B-once: every PX row excluded", !any(vd_abb$audit$included[px]))
  ok("unpaired A-twice-B-once: repeat reason recorded",
     all(grepl("repeated within condition", vd_abb$audit$reason[px])))
  ok("unpaired A-twice-B-once: cross-group reason recorded",
     all(grepl("spans both conditions", vd_abb$audit$reason[px])))
  ok_eq("unpaired A-twice-B-once: only clean patients counted",
        c(vd_abb$n_reference, vd_abb$n_target), c(1L, 1L))

  # patient spanning both conditions under an unpaired design
  d9 <- mk_df(paste0("S", 1:6), c("P1", "P2", "P3", "P1", "P5", "P6"), rep(c("Ctrl", "Treat"), each = 3))
  vd9 <- validate_design(d9, "Ctrl", "Treat", paired = FALSE, min_rep = 3)
  p1b <- vd9$audit$patient_id == "P1"
  ok("unpaired cross-group patient: excluded", !any(vd9$audit$included[p1b]))
  ok("unpaired cross-group patient: reason recorded",
     all(grepl("spans both conditions", vd9$audit$reason[p1b])))

  # partial patient_id missingness under an unpaired design
  d10 <- d7; d10$patient_id[2] <- NA_character_
  vd10 <- validate_design(d10, "Ctrl", "Treat", paired = FALSE, min_rep = 3)
  ok("unpaired partial patient missingness: NA row excluded", !vd10$audit$included[2])
  ok("unpaired partial patient missingness: reason recorded",
     grepl("partially missing", vd10$audit$reason[2]))

  # no patient column at all: sample_id is the independent unit, recorded
  d11 <- mk_df(paste0("S", 1:6), NULL, rep(c("Ctrl", "Treat"), each = 3))
  vd11 <- validate_design(d11, "Ctrl", "Treat", paired = FALSE, min_rep = 3)
  ok_eq("unpaired no patient column: EVALUABLE", vd11$status, "EVALUABLE")
  ok_eq("unpaired no patient column: unit sample_id", vd11$unit, "sample_id")
  ok("unpaired no patient column: unit recorded in audit reasons",
     all(grepl("sample_id", vd11$audit$reason[vd11$audit$included])))

  # patient column present but entirely empty
  d12 <- d7; d12$patient_id <- ""
  vd12 <- validate_design(d12, "Ctrl", "Treat", paired = FALSE, min_rep = 3)
  ok_eq("unpaired empty patient column: unit sample_id", vd12$unit, "sample_id")
  ok_eq("unpaired empty patient column: EVALUABLE", vd12$status, "EVALUABLE")

  # below the replicate threshold: DESCRIPTIVE, actual n reported
  d13 <- mk_df(paste0("S", 1:4), paste0("P", 1:4), rep(c("Ctrl", "Treat"), each = 2))
  vd13 <- validate_design(d13, "Ctrl", "Treat", paired = FALSE, min_rep = 3)
  ok_eq("unpaired below min_rep: DESCRIPTIVE", vd13$status, "DESCRIPTIVE")
  ok_eq("unpaired below min_rep: actual n reported", c(vd13$n_reference, vd13$n_target), c(2L, 2L))

  # missing values in required columns (na_columns) can empty a group
  d14 <- d7; d14$batch <- ifelse(d14$condition == "Ctrl", NA_character_, "b1")
  vd14 <- validate_design(d14, "Ctrl", "Treat", paired = FALSE, min_rep = 3, na_columns = "batch")
  ok_eq("na_columns empties one group: NOT_EVALUABLE", vd14$status, "NOT_EVALUABLE")
  ok("na_columns: exclusion reason names the column",
     all(grepl("batch", vd14$audit$reason[vd14$audit$condition == "Ctrl"])))
  ok_eq("na_columns: other group intact", vd14$n_target, 3L)

  # duplicated sample_id within one cell type (contradictory metadata)
  d15 <- mk_df(c(paste0("S", 1:6), "S1"), c(paste0("P", 1:6), "P7"), c(rep(c("Ctrl", "Treat"), each = 3), "Treat"))
  vd15 <- validate_design(d15, "Ctrl", "Treat", paired = FALSE, min_rep = 3)
  s1 <- vd15$audit$sample_id == "S1"
  ok("duplicated sample_id: all copies excluded", !any(vd15$audit$included[s1]))
  ok("duplicated sample_id: reason recorded", all(grepl("duplicated sample_id", vd15$audit$reason[s1])))

  # min_cells: rows below the per-pseudobulk cell minimum are excluded with reason
  d_mc <- mk_df(paste0("S", 1:4), paste0("P", 1:4), rep(c("A", "B"), each = 2))
  d_mc$cell_count <- c(5, 50, 50, 50)
  vd_mc <- validate_design(d_mc, "A", "B", paired = FALSE, min_rep = 1, min_cells = 10, cells_col = "cell_count")
  ok("min_cells: below-minimum row excluded", !vd_mc$audit$included[1])
  ok("min_cells: reason recorded", grepl("below minimum", vd_mc$audit$reason[1]))
  ok_eq("min_cells: remaining n counted", c(vd_mc$n_reference, vd_mc$n_target), c(1L, 2L))
  ok_err("min_cells invalid rejected",
         validate_design(d_mc, "A", "B", min_cells = -1, cells_col = "cell_count"), "min_cells")

  ## -----------------------------------------------------------------------
  ## Part 2: count / alignment / design-matrix helpers
  ## -----------------------------------------------------------------------
  m_int <- Matrix::Matrix(matrix(rpois(100, 5), 10, 10), sparse = TRUE)
  ok("validate_count_matrix: integer sparse accepted", isTRUE(validate_count_matrix(m_int)$ok))
  ok("validate_count_matrix: sparsity reported", isTRUE(validate_count_matrix(m_int)$sparse))
  m_float <- m_int; m_float@x <- m_float@x + 0.5
  vf <- validate_count_matrix(m_float)
  ok("validate_count_matrix: non-integer rejected", !isTRUE(vf$ok) && grepl("non-integer", vf$reason))
  m_neg <- m_int; m_neg@x <- -abs(m_neg@x)
  ok("validate_count_matrix: negative rejected", !isTRUE(validate_count_matrix(m_neg)$ok))
  m_nan <- m_int; m_nan@x[1] <- NaN
  ok("validate_count_matrix: non-finite rejected", !isTRUE(validate_count_matrix(m_nan)$ok))

  pb <- Matrix::Matrix(matrix(1:12, 3, 4), sparse = TRUE)
  colnames(pb) <- c("a", "b", "c", "d")
  aligned <- align_counts_to_meta(pb, c("d", "b"))
  ok_eq("align_counts_to_meta: columns realigned by id", colnames(aligned), c("d", "b"))
  ok_eq("align_counts_to_meta: values follow ids", as.vector(aligned[1, ]), c(10, 4))
  ok_err("align_counts_to_meta: missing id rejected", align_counts_to_meta(pb, c("a", "zzz")), "missing")
  pb_dup <- pb; colnames(pb_dup) <- c("a", "b", "a", "d")
  ok_err("align_counts_to_meta: duplicated column names rejected",
         align_counts_to_meta(pb_dup, c("a", "b")), "duplicated column names")
  ok_err("align_counts_to_meta: duplicated requested ids rejected",
         align_counts_to_meta(pb, c("a", "a")), "duplicates")
  ok_err("align_counts_to_meta: blank requested id rejected",
         align_counts_to_meta(pb, c("a", "")), "blank")
  ok_err("align_counts_to_meta: missing requested id rejected",
         align_counts_to_meta(pb, c("a", NA_character_)), "missing")

  # read_csv_safe must not merge identifiers with leading zeros
  tf <- tempfile(fileext = ".csv")
  write_csv_safe(data.frame(id = c("01", "1", "02"), val = c(1.5, 2.5, 3.5)), tf)
  back <- read_csv_safe(tf)
  ok("read_csv_safe: leading-zero ids stay distinct characters",
     is.character(back$id) && length(unique(back$id)) == 3L && all(c("01", "1", "02") %in% back$id))
  ok("read_csv_safe: numeric columns still numeric", is.numeric(back$val))

  df_ok <- data.frame(y = 1:6, x1 = c(0, 1, 0, 1, 0, 1), x2 = c(0, 0, 1, 1, 0, 1))
  dsg <- build_design_checked(df_ok, ~ x1 + x2)
  ok_eq("build_design_checked: full-rank design accepted", nrow(dsg$design), 6L)
  df_rank <- data.frame(y = 1:4, x1 = c(0, 1, 0, 1), x2 = c(0, 1, 0, 1))
  ok_err("build_design_checked: rank deficiency rejected",
         build_design_checked(df_rank, ~ x1 + x2), "rank deficient")
  df_df <- data.frame(y = 1:4, x1 = c(0, 1, 0, 1), x2 = c(0, 0, 1, 1), x3 = c(0, 0, 0, 1))
  ok_err("build_design_checked: zero residual df rejected",
         build_design_checked(df_df, ~ x1 + x2 + x3), "residual")
  df_na <- data.frame(y = 1:4, x1 = c(0, 1, NA, 1))
  ok_err("build_design_checked: silent NA row dropping rejected",
         build_design_checked(df_na, ~ x1), "missing")

  ## -----------------------------------------------------------------------
  ## Part 3: real stage 08/09 runs on synthetic Seurat objects (+ edgeR)
  ## -----------------------------------------------------------------------
  has_seurat <- requireNamespace("Seurat", quietly = TRUE) && requireNamespace("SeuratObject", quietly = TRUE)
  has_edger <- requireNamespace("edgeR", quietly = TRUE)
  if (!has_seurat || !has_edger) {
    cat("SKIP  stage tests (Seurat/edgeR unavailable)\n")
    return(invisible())
  }
  suppressMessages(suppressWarnings(library(Seurat)))

  # samples: one row per biological sample; all columns propagate to cells.
  # overrides: optional named list sample_id -> named cell counts per cell type.
  make_synthetic_object <- function(samples, cells_per, n_genes = 200, seed = 42,
                                    de_genes = 0L, float_counts = FALSE, overrides = NULL) {
    set.seed(seed)
    meta_list <- list(); count_cols <- list(); cid <- 0L
    for (i in seq_len(nrow(samples))) {
      for (cty in names(cells_per)) {
        ov <- overrides[[as.character(samples$sample_id[i])]]
        if (!is.null(ov) && cty %in% names(ov)) {
          n <- as.integer(ov[[cty]])
        } else {
          n <- max(10L, cells_per[[cty]] + sample(-8:8, 1))
        }
        ids <- paste0("c", cid + seq_len(n)); cid <- cid + n
        row <- list(cell_id = ids, sample_id = as.character(samples$sample_id[i]),
                    patient_id = as.character(samples$patient_id[i]),
                    condition = as.character(samples$condition[i]),
                    batch = as.character(samples$batch[i]),
                    tissue = as.character(samples$tissue[i]),
                    cell_type_l1 = cty, annotation_confidence = "High")
        meta_list[[length(meta_list) + 1L]] <- as.data.frame(row, stringsAsFactors = FALSE)
        lambda <- matrix(5, n_genes, n)
        if (de_genes > 0L && identical(as.character(samples$condition[i]), "Treat"))
          lambda[seq_len(de_genes), ] <- 50
        cnt <- matrix(rpois(n_genes * n, lambda), n_genes, n)
        if (float_counts) cnt <- cnt + 0.5
        count_cols[[length(count_cols) + 1L]] <- cnt
      }
    }
    meta <- do.call(rbind, meta_list)
    counts <- do.call(cbind, count_cols)
    rownames(counts) <- paste0("g", seq_len(n_genes))
    colnames(counts) <- meta$cell_id
    rownames(meta) <- meta$cell_id
    list(meta = meta, counts = counts)
  }

  save_object <- function(syn, path) {
    obj <- suppressWarnings(Seurat::CreateSeuratObject(counts = syn$counts, meta.data = syn$meta,
                                                       min.cells = 0, min.features = 0))
    saveRDS(obj, path)
    invisible(obj)
  }

  make_ctx <- function(dir, cfg) {
    keys <- c("input", "objects", "qc", "cluster", "annotation", "markers", "composition", "de",
              "pathways", "main", "extended", "source", "text", "logs", "qa", "audit",
              "manifests", "plot_rds", "advanced")
    dirs <- setNames(lapply(file.path(dir, keys), function(p) {
      dir.create(p, recursive = TRUE, showWarnings = FALSE); p
    }), keys)
    list(cfg = cfg, dirs = dirs, result_root = dir)
  }

  make_cfg <- function(paired = FALSE, ref = "Ctrl", tar = "Treat", min_rep = 3L,
                       min_cells_pb = 10L, covariates = list(), run_comp = TRUE, run_de = TRUE) {
    list(
      analysis = list(run_composition = run_comp, run_pseudobulk_de = run_de),
      metadata = list(paired = paired),
      comparisons = list(
        reference = ref, target = tar,
        minimum_cells_per_pseudobulk = min_cells_pb,
        minimum_replicates_per_condition = min_rep,
        allowed_annotation_confidence = c("High", "Medium"),
        exclude_celltypes = "Unresolved",
        covariates = covariates,
        fdr_threshold = 0.05, logfc_display_threshold = 0.5
      )
    )
  }

  run_stage_script <- function(script, ctx) {
    env <- new.env(parent = globalenv())
    sys.source(file.path(root, "R", script), envir = env)
    env$stage_main(ctx)
    invisible(TRUE)
  }

  paired_samples <- function(n_pairs = 4L) {
    data.frame(sample_id = paste0("S", seq_len(2L * n_pairs)),
               patient_id = rep(paste0("P", seq_len(n_pairs)), each = 2L),
               condition = rep(c("Ctrl", "Treat"), times = n_pairs),
               batch = rep(c("b1", "b2"), times = n_pairs),
               tissue = "t1", stringsAsFactors = FALSE)
  }
  unpaired_samples <- function(n_per_group = 3L) {
    data.frame(sample_id = paste0("S", seq_len(2L * n_per_group)),
               patient_id = paste0("P", seq_len(2L * n_per_group)),
               condition = rep(c("Ctrl", "Treat"), each = n_per_group),
               batch = rep(c("b1", "b2"), times = n_per_group),
               tissue = "t1", stringsAsFactors = FALSE)
  }

  ## ---- Stage 08: paired positive ----
  ctx <- make_ctx(file.path(scratch, "s08_paired_pos"), make_cfg(paired = TRUE))
  save_object(make_synthetic_object(paired_samples(4), c(Tcell = 40, Bcell = 35), n_genes = 100, seed = 11),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("08_composition.R", ctx)
  st <- read_csv_safe(file.path(ctx$dirs$composition, "composition_statistics.csv"))
  ok_eq("stage08 paired positive: two cell types", nrow(st), 2L)
  ok("stage08 paired positive: all EVALUABLE", all(st$status == "EVALUABLE"))
  ok("stage08 paired positive: paired Wilcoxon used", all(st$method == "paired Wilcoxon"))
  ok_eq("stage08 paired positive: n_pairs = 4", unique(st$n_pairs), 4L)
  ok_eq("stage08 paired positive: actual included n_reference = 4", unique(st$n_reference), 4L)
  ok("stage08 paired positive: old fields retained",
     all(c("cell_type", "reference", "target", "n_reference", "n_target",
           "effect_percentage_points", "p_value", "method", "fdr") %in% names(st)))
  au <- read_csv_safe(file.path(ctx$dirs$composition, "composition_sample_audit.csv"))
  ok_eq("stage08 paired positive: audit rows = samples x cell types", nrow(au), 16L)
  ok("stage08 paired positive: audit all included", all(au$included))
  cs <- read_csv_safe(file.path(ctx$dirs$composition, "composition_status.csv"))
  ok_eq("stage08 paired positive: overall status EVALUABLE", cs$status[1], "EVALUABLE")

  ## ---- Stage 08: unpaired positive ----
  ctx <- make_ctx(file.path(scratch, "s08_unpaired_pos"), make_cfg(paired = FALSE))
  save_object(make_synthetic_object(unpaired_samples(3), c(Tcell = 40, Bcell = 35), n_genes = 100, seed = 12),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("08_composition.R", ctx)
  st <- read_csv_safe(file.path(ctx$dirs$composition, "composition_statistics.csv"))
  ok("stage08 unpaired positive: all EVALUABLE", all(st$status == "EVALUABLE"))
  ok("stage08 unpaired positive: sample-level Wilcoxon", all(st$method == "sample-level Wilcoxon"))
  ok_eq("stage08 unpaired positive: unit patient_id", unique(st$unit), "patient_id")
  ok_eq("stage08 unpaired positive: n 3v3", unique(st$n_reference), 3L)

  ## ---- Stage 08: small samples stay descriptive (no inference, effect kept) ----
  ctx <- make_ctx(file.path(scratch, "s08_small"), make_cfg(paired = FALSE, min_rep = 3L))
  save_object(make_synthetic_object(unpaired_samples(2), c(Tcell = 40, Bcell = 35), n_genes = 100, seed = 16),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("08_composition.R", ctx)
  st <- read_csv_safe(file.path(ctx$dirs$composition, "composition_statistics.csv"))
  ok("stage08 small sample: DESCRIPTIVE not EVALUABLE", all(st$status == "DESCRIPTIVE"))
  ok("stage08 small sample: descriptive method, no p-values",
     all(st$method == "descriptive") && all(is.na(st$p_value)))
  ok("stage08 small sample: effect still described", all(!is.na(st$effect_percentage_points)))
  ok_eq("stage08 small sample: actual n reported", unique(st$n_reference), 2L)

  ## ---- Stage 08: unpaired without patient information -> sample_id unit recorded ----
  ctx <- make_ctx(file.path(scratch, "s08_unpaired_nopat"), make_cfg(paired = FALSE))
  s_np <- unpaired_samples(3); s_np$patient_id <- NA_character_
  save_object(make_synthetic_object(s_np, c(Tcell = 40, Bcell = 35), n_genes = 100, seed = 13),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("08_composition.R", ctx)
  st <- read_csv_safe(file.path(ctx$dirs$composition, "composition_statistics.csv"))
  ok("stage08 no-patient unpaired: EVALUABLE", all(st$status == "EVALUABLE"))
  ok_eq("stage08 no-patient unpaired: unit sample_id recorded", unique(st$unit), "sample_id")
  ok("stage08 no-patient unpaired: reason mentions sample_id", all(grepl("sample_id", st$reason)))

  ## ---- Stage 08: blank/NA sample_id cells are excluded with a recorded reason ----
  ctx <- make_ctx(file.path(scratch, "s08_blank_sid"), make_cfg(paired = FALSE))
  syn_blank <- make_synthetic_object(unpaired_samples(3), c(Tcell = 40, Bcell = 35), n_genes = 100, seed = 17)
  syn_blank$meta$sample_id[1:5] <- ""      # phantom blank sample from S1 cells
  syn_blank$meta$sample_id[6:10] <- NA_character_  # phantom NA sample from S1 cells
  save_object(syn_blank, file.path(ctx$dirs$objects, "06_annotated.rds"))
  r_blank <- tryCatch({ run_stage_script("08_composition.R", ctx); NULL }, error = function(e) e)
  ok("stage08 blank sample_id: stage runs without error", is.null(r_blank))
  st <- read_csv_safe(file.path(ctx$dirs$composition, "composition_statistics.csv"))
  ok("stage08 blank sample_id: real samples still EVALUABLE", all(st$status == "EVALUABLE"))
  ok_eq("stage08 blank sample_id: n_reference = 3", unique(st$n_reference), 3L)
  ok_eq("stage08 blank sample_id: n_target = 3", unique(st$n_target), 3L)
  au <- read_csv_safe(file.path(ctx$dirs$composition, "composition_sample_audit.csv"))
  bad <- is.na(au$sample_id) | !nzchar(au$sample_id)
  ok("stage08 blank sample_id: phantom rows audited and excluded",
     any(bad) && !any(au$included[bad]) && all(grepl("missing or blank sample_id", au$reason[bad])))
  ok_eq("stage08 blank sample_id: exactly the 6 real samples included", sum(au$included), 12L)

  ## ---- Stage 08: paired=TRUE without valid patient_id must NOT downgrade ----
  ctx <- make_ctx(file.path(scratch, "s08_paired_nopat"), make_cfg(paired = TRUE))
  s_pp <- paired_samples(4); s_pp$patient_id <- NA_character_
  save_object(make_synthetic_object(s_pp, c(Tcell = 40, Bcell = 35), n_genes = 100, seed = 14),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("08_composition.R", ctx)
  st <- read_csv_safe(file.path(ctx$dirs$composition, "composition_statistics.csv"))
  ok("stage08 paired no-patient: NOT_EVALUABLE", all(st$status == "NOT_EVALUABLE"))
  ok("stage08 paired no-patient: no unpaired downgrade", !any(st$method == "sample-level Wilcoxon"))
  ok("stage08 paired no-patient: no p-values", all(is.na(st$p_value)))
  au <- read_csv_safe(file.path(ctx$dirs$composition, "composition_sample_audit.csv"))
  ok("stage08 paired no-patient: explicit exclusions recorded",
     all(!au$included) && all(!is.na(au$reason)))

  ## ---- Stage 08: duplicated patient x condition excluded, never picked ----
  ctx <- make_ctx(file.path(scratch, "s08_paired_dup"), make_cfg(paired = TRUE))
  s_dup <- rbind(paired_samples(4),
                 data.frame(sample_id = c("S9a", "S9b", "S9c"), patient_id = c("P5", "P5", "P5"),
                            condition = c("Ctrl", "Ctrl", "Treat"), batch = "b1", tissue = "t1",
                            stringsAsFactors = FALSE))
  save_object(make_synthetic_object(s_dup, c(Tcell = 40, Bcell = 35), n_genes = 100, seed = 15),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("08_composition.R", ctx)
  st <- read_csv_safe(file.path(ctx$dirs$composition, "composition_statistics.csv"))
  ok_eq("stage08 duplicate patient: pairs remain 4", unique(st$n_pairs), 4L)
  au <- read_csv_safe(file.path(ctx$dirs$composition, "composition_sample_audit.csv"))
  p5 <- au$patient_id == "P5"
  ok("stage08 duplicate patient: no P5 row included (no arbitrary pickup)", !any(au$included[p5]))
  ok("stage08 duplicate patient: pseudo-replication reason recorded",
     all(grepl("duplicated patient x condition", au$reason[p5])))

  ## ---- Stage 08: stale outputs removed on re-run (own files only) ----
  ctx <- make_ctx(file.path(scratch, "s08_stale"), make_cfg(run_comp = FALSE))
  write_csv_safe(data.frame(cell_type = "ghost", p_value = 0.001),
                 file.path(ctx$dirs$composition, "composition_statistics.csv"))
  write_csv_safe(data.frame(cell_type = "ghost", included = TRUE),
                 file.path(ctx$dirs$composition, "composition_sample_audit.csv"))
  write_csv_safe(data.frame(x = 1), file.path(ctx$dirs$source, "sample_celltype_composition.csv"))
  write_csv_safe(data.frame(x = 1), file.path(ctx$dirs$composition, "unrelated_file.csv"))
  run_stage_script("08_composition.R", ctx)
  ok("stage08 stale: old statistics removed",
     !file.exists(file.path(ctx$dirs$composition, "composition_statistics.csv")))
  ok("stage08 stale: old audit removed",
     !file.exists(file.path(ctx$dirs$composition, "composition_sample_audit.csv")))
  ok("stage08 stale: old source table removed",
     !file.exists(file.path(ctx$dirs$source, "sample_celltype_composition.csv")))
  ok("stage08 stale: unrelated files untouched",
     file.exists(file.path(ctx$dirs$composition, "unrelated_file.csv")))
  cs <- read_csv_safe(file.path(ctx$dirs$composition, "composition_status.csv"))
  ok_eq("stage08 stale: NOT_RUN status written", cs$status[1], "NOT_RUN")

  ## ---- Stage 09: unpaired positive (real edgeR run) ----
  ctx <- make_ctx(file.path(scratch, "s09_unpaired_pos"), make_cfg(paired = FALSE))
  save_object(make_synthetic_object(unpaired_samples(3), c(Tcell = 40, Bcell = 40),
                                    n_genes = 200, seed = 21, de_genes = 20),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 unpaired positive: both cell types EVALUABLE", sort(ds$status), c("EVALUABLE", "EVALUABLE"))
  ok_eq("stage09 unpaired positive: actual n_reference = 3", unique(ds$n_reference), 3L)
  ok_eq("stage09 unpaired positive: actual n_target = 3", unique(ds$n_target), 3L)
  res <- read_csv_safe(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv"))
  ok("stage09 unpaired positive: old result fields retained",
     all(c("gene", "cell_type", "contrast", "n_reference", "n_target",
           "logFC", "logCPM", "F", "PValue", "FDR") %in% names(res)))
  ok_eq("stage09 unpaired positive: n_reference in results = 3", unique(res$n_reference), 3L)
  ok("stage09 unpaired positive: synthetic DE signal detected by edgeR",
     any(res$FDR < 0.05 & res$logFC > 1))
  au <- read_csv_safe(file.path(ctx$dirs$de, "de_sample_audit.csv"))
  ok_eq("stage09 unpaired positive: audit rows = samples x cell types", nrow(au), 12L)
  ok("stage09 unpaired positive: audit all included", all(au$included))
  ok("stage09 unpaired positive: source data written",
     file.exists(file.path(ctx$dirs$source, "pseudobulk_DE_source_data.csv")) &&
     file.exists(file.path(ctx$dirs$source, "pseudobulk_DE_plot_source_data.csv")))

  ## ---- Stage 09: paired positive (patient blocking in the design) ----
  ctx <- make_ctx(file.path(scratch, "s09_paired_pos"), make_cfg(paired = TRUE))
  save_object(make_synthetic_object(paired_samples(4), c(Tcell = 40),
                                    n_genes = 200, seed = 22, de_genes = 20),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 paired positive: EVALUABLE", ds$status[1], "EVALUABLE")
  ok("stage09 paired positive: patient_id blocking in design", grepl("patient_id", ds$reason[1]))
  ok_eq("stage09 paired positive: n_pairs = 4", ds$n_pairs[1], 4L)
  ok_eq("stage09 paired positive: actual n_reference = 4", ds$n_reference[1], 4L)

  ## ---- Stage 09: paired=TRUE without valid patient_id must NOT downgrade ----
  ctx <- make_ctx(file.path(scratch, "s09_paired_nopat"), make_cfg(paired = TRUE))
  s_pp <- paired_samples(4); s_pp$patient_id <- NA_character_
  save_object(make_synthetic_object(s_pp, c(Tcell = 40), n_genes = 200, seed = 23),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 paired no-patient: NOT_EVALUABLE", ds$status[1], "NOT_EVALUABLE")
  ok("stage09 paired no-patient: reason mentions patient_id", grepl("patient_id", ds$reason[1]))
  ok("stage09 paired no-patient: no results file (no downgrade)",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))

  ## ---- Stage 09: below replicate threshold -> descriptive only, no edgeR ----
  ctx <- make_ctx(file.path(scratch, "s09_below_min"), make_cfg(paired = FALSE, min_rep = 3L))
  save_object(make_synthetic_object(unpaired_samples(2), c(Tcell = 40), n_genes = 200, seed = 24),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 below min_rep: NOT_EVALUABLE", ds$status[1], "NOT_EVALUABLE")
  ok_eq("stage09 below min_rep: actual n reported", ds$n_reference[1], 2L)
  ok("stage09 below min_rep: no results file",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))

  ## ---- Stage 09: rows below mincells are audited with a reason ----
  ctx <- make_ctx(file.path(scratch, "s09_mincells_mixed"), make_cfg(paired = FALSE, min_cells_pb = 10L))
  save_object(make_synthetic_object(unpaired_samples(3), c(Tcell = 40), n_genes = 200, seed = 25,
                                    overrides = list(S1 = c(Tcell = 5L))),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  r_mc <- tryCatch({ run_stage_script("09_pseudobulk_de.R", ctx); NULL }, error = function(e) e)
  ok("stage09 mincells mixed: stage runs without error", is.null(r_mc))
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 mincells mixed: NOT_EVALUABLE after exclusion", ds$status[1], "NOT_EVALUABLE")
  ok_eq("stage09 mincells mixed: n_reference drops to 2", ds$n_reference[1], 2L)
  au <- read_csv_safe(file.path(ctx$dirs$de, "de_sample_audit.csv"))
  ok_eq("stage09 mincells mixed: all 6 samples audited", nrow(au), 6L)
  s1_row <- au$sample_id == "S1"
  ok("stage09 mincells mixed: below-mincells row excluded with reason",
     !au$included[s1_row] && grepl("below minimum", au$reason[s1_row]))
  ok("stage09 mincells mixed: other rows included", all(au$included[!s1_row]))
  ok("stage09 mincells mixed: no results file",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))

  ## ---- Stage 09: empty filtered set must not error ----
  ctx <- make_ctx(file.path(scratch, "s09_mincells_empty"), make_cfg(paired = FALSE, min_cells_pb = 10000L))
  save_object(make_synthetic_object(unpaired_samples(3), c(Tcell = 40), n_genes = 200, seed = 26),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  r_empty <- tryCatch({ run_stage_script("09_pseudobulk_de.R", ctx); NULL }, error = function(e) e)
  ok("stage09 empty set: stage runs without error", is.null(r_empty))
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 empty set: NOT_EVALUABLE", ds$status[1], "NOT_EVALUABLE")
  au <- read_csv_safe(file.path(ctx$dirs$de, "de_sample_audit.csv"))
  ok("stage09 empty set: every row excluded with below-minimum reason",
     nrow(au) == 6L && !any(au$included) && all(grepl("below minimum", au$reason)))
  ok("stage09 empty set: no results file",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))

  ## ---- Stage 09: non-integer raw counts rejected before aggregation ----
  ctx <- make_ctx(file.path(scratch, "s09_noninteger"), make_cfg(paired = FALSE))
  save_object(make_synthetic_object(unpaired_samples(3), c(Tcell = 40), n_genes = 200,
                                    seed = 27, float_counts = TRUE),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 non-integer counts: NOT_EVALUABLE", ds$status[1], "NOT_EVALUABLE")
  ok("stage09 non-integer counts: raw layer reason recorded",
     grepl("raw count", ds$reason[1]) && grepl("non-integer", ds$reason[1]))
  ok("stage09 non-integer counts: no count RDS written",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_raw_counts.rds")))
  ok("stage09 non-integer counts: no results file",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))

  ## ---- Stage 09: known covariate still works (positive control) ----
  ctx <- make_ctx(file.path(scratch, "s09_known_cov"), make_cfg(paired = FALSE, covariates = list("batch")))
  save_object(make_synthetic_object(unpaired_samples(3), c(Tcell = 40), n_genes = 200, seed = 28),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 known covariate: EVALUABLE", ds$status[1], "EVALUABLE")
  ok("stage09 known covariate: batch in design", grepl("batch", ds$reason[1]))
  ok("stage09 known covariate: results written",
     file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))

  ## ---- Stage 09: unknown covariate -> NOT_EVALUABLE, no unadjusted P values ----
  ctx <- make_ctx(file.path(scratch, "s09_unknown_cov"),
                  make_cfg(paired = FALSE, covariates = list("batch", "not_a_column")))
  save_object(make_synthetic_object(unpaired_samples(3), c(Tcell = 40), n_genes = 200, seed = 29),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 unknown covariate: NOT_EVALUABLE", ds$status[1], "NOT_EVALUABLE")
  ok("stage09 unknown covariate: named in status reason", grepl("not_a_column", ds$reason[1]))
  ok("stage09 unknown covariate: no unadjusted results file",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))
  ledger_path <- file.path(ctx$dirs$audit, "issue_ledger.csv")
  ledger <- if (file.exists(ledger_path)) read_csv_safe(ledger_path) else data.frame(message = character())
  ok("stage09 unknown covariate: issue ledger warning written",
     nrow(ledger) > 0L && any(grepl("not_a_column", ledger$message)))

  ## ---- Stage 09: reserved condition field -> NOT_EVALUABLE, no unadjusted P values ----
  ctx <- make_ctx(file.path(scratch, "s09_reserved_cov"),
                  make_cfg(paired = FALSE, covariates = list("batch", "condition")))
  save_object(make_synthetic_object(unpaired_samples(3), c(Tcell = 40), n_genes = 200, seed = 29),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 reserved condition field: NOT_EVALUABLE", ds$status[1], "NOT_EVALUABLE")
  ok("stage09 reserved condition field: named in status reason", grepl("condition", ds$reason[1]))
  ok("stage09 reserved condition field: no unadjusted results file",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))
  ledger_path <- file.path(ctx$dirs$audit, "issue_ledger.csv")
  ledger <- if (file.exists(ledger_path)) read_csv_safe(ledger_path) else data.frame(message = character())
  ok("stage09 reserved condition field: issue ledger warning written",
     nrow(ledger) > 0L && any(grepl("condition", ledger$message)))

  ## ---- Stage 09: entirely missing covariate -> NOT_EVALUABLE ----
  ctx <- make_ctx(file.path(scratch, "s09_allmiss_cov"), make_cfg(paired = FALSE, covariates = list("batch")))
  s_am <- unpaired_samples(3); s_am$batch <- NA_character_
  save_object(make_synthetic_object(s_am, c(Tcell = 40), n_genes = 200, seed = 30),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 all-missing covariate: NOT_EVALUABLE", ds$status[1], "NOT_EVALUABLE")
  ok("stage09 all-missing covariate: reason recorded", grepl("entirely missing", ds$reason[1]))
  ok("stage09 all-missing covariate: no unadjusted results file",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))

  ## ---- Stage 09: confounded covariate -> rank guard ----
  ctx <- make_ctx(file.path(scratch, "s09_confounded"),
                  make_cfg(paired = FALSE, covariates = list("batch")))
  s_conf <- unpaired_samples(3)
  s_conf$batch <- ifelse(s_conf$condition == "Ctrl", "b1", "b2")  # perfectly confounded
  save_object(make_synthetic_object(s_conf, c(Tcell = 40), n_genes = 200, seed = 31),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 confounded covariate: NOT_EVALUABLE", ds$status[1], "NOT_EVALUABLE")
  ok("stage09 confounded covariate: rank deficiency reported",
     grepl("rank deficient|confounded", ds$reason[1]))

  ## ---- Stage 09: insufficient residual degrees of freedom ----
  ctx <- make_ctx(file.path(scratch, "s09_resid_df"),
                  make_cfg(paired = TRUE, covariates = list("batch", "tissue")))
  s_rdf <- data.frame(sample_id = paste0("S", 1:6),
                      patient_id = rep(paste0("P", 1:3), each = 2),
                      condition = rep(c("Ctrl", "Treat"), times = 3),
                      batch = c("A", "A", "B", "B", "A", "B"),
                      tissue = c("A", "B", "B", "A", "B", "A"),
                      stringsAsFactors = FALSE)
  save_object(make_synthetic_object(s_rdf, c(Tcell = 40), n_genes = 200, seed = 32),
              file.path(ctx$dirs$objects, "06_annotated.rds"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 residual df: NOT_EVALUABLE", ds$status[1], "NOT_EVALUABLE")
  ok("stage09 residual df: insufficiency reported", grepl("residual degrees of freedom", ds$reason[1]))

  ## ---- Stage 09: stale outputs removed on re-run (own files only) ----
  ctx <- make_ctx(file.path(scratch, "s09_stale"), make_cfg(run_de = FALSE))
  write_csv_safe(data.frame(gene = "ghost", FDR = 0.001),
                 file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv"))
  write_csv_safe(data.frame(cell_type = "ghost", status = "EVALUABLE"),
                 file.path(ctx$dirs$de, "de_status.csv"))
  write_csv_safe(data.frame(cell_type = "ghost", included = TRUE),
                 file.path(ctx$dirs$de, "de_sample_audit.csv"))
  write_csv_safe(data.frame(pb_id = "ghost"), file.path(ctx$dirs$de, "pseudobulk_sample_metadata.csv"))
  saveRDS("ghost", file.path(ctx$dirs$de, "pseudobulk_raw_counts.rds"))
  write_csv_safe(data.frame(gene = "ghost"), file.path(ctx$dirs$source, "pseudobulk_DE_source_data.csv"))
  write_csv_safe(data.frame(gene = "ghost"), file.path(ctx$dirs$source, "pseudobulk_DE_plot_source_data.csv"))
  write_csv_safe(data.frame(x = 1), file.path(ctx$dirs$de, "unrelated_file.csv"))
  run_stage_script("09_pseudobulk_de.R", ctx)
  ok("stage09 stale: old results removed",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv")))
  ok("stage09 stale: old audit removed",
     !file.exists(file.path(ctx$dirs$de, "de_sample_audit.csv")))
  ok("stage09 stale: old metadata removed",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_sample_metadata.csv")))
  ok("stage09 stale: old counts RDS removed",
     !file.exists(file.path(ctx$dirs$de, "pseudobulk_raw_counts.rds")))
  ok("stage09 stale: old source tables removed",
     !file.exists(file.path(ctx$dirs$source, "pseudobulk_DE_source_data.csv")) &&
     !file.exists(file.path(ctx$dirs$source, "pseudobulk_DE_plot_source_data.csv")))
  ok("stage09 stale: unrelated files untouched",
     file.exists(file.path(ctx$dirs$de, "unrelated_file.csv")))
  ds <- read_csv_safe(file.path(ctx$dirs$de, "de_status.csv"))
  ok_eq("stage09 stale: NOT_RUN status written", ds$status[1], "NOT_RUN")

  invisible()
}

res <- tryCatch(main(), error = function(e) {
  cat("FATAL ERROR:", conditionMessage(e), "\n")
  fail <<- fail + 1L
  failed <<- c(failed, paste("fatal:", conditionMessage(e)))
  invisible()
})
if (dir.exists(scratch)) unlink(scratch, recursive = TRUE)
cat(sprintf("\n==== SUMMARY: %d passed, %d failed ====\n", pass, fail))
if (fail > 0L) {
  cat("Failed checks:\n")
  for (f in failed) cat(" -", f, "\n")
  cat(sprintf("TEST_VERDICT: FAIL (%d failed)\n", fail))
  quit(status = 1L)
}
cat("TEST_VERDICT: PASS\n")
quit(status = 0L)

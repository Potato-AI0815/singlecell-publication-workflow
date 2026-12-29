#!/usr/bin/env Rscript
# tests/test_cohort_lock.R
# Cohort-lock tests for input.include_sample_ids in R/02_import_standardize.R.
# Builds small synthetic Seurat objects, runs stage_main() against hand-built
# contexts, and checks: filtering after all external metadata merges, adoption
# of table-provided sample_id over placeholders, refusal to replace a
# non-placeholder sample_id, the cohort_selection_audit.csv contract (written
# even when unconfigured), leading-zero ID preservation in CSV/TSV metadata,
# and rejection of NA / whitespace / mixed-type / duplicated preset IDs.
# Cases 35-46 add the import-hardening counterexamples: all-barcodes sample_id
# adoption over placeholder/missing IDs, post-selection condition/patient
# completeness across included samples, warnings on any non-100% barcode match,
# and rejection of blank metadata keys.
#
# Run from the skill root:  Rscript tests/test_cohort_lock.R
#
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1]]), winslash = "/", mustWork = TRUE)) else getwd()
skill_root <- normalizePath(file.path(script_dir, ".."), winslash = "/", mustWork = TRUE)

tmp_root <- tempfile("cohort_lock_")
dir.create(tmp_root, recursive = TRUE, showWarnings = FALSE)
log_con <- file(file.path(tmp_root, "test_log.txt"), open = "wt")
logf <- function(...) { writeLines(paste(...), log_con); flush(log_con) }

env <- new.env(parent = globalenv())
sys.source(file.path(skill_root, "R", "00_utils.R"), envir = env)
sys.source(file.path(skill_root, "R", "02_import_standardize.R"), envir = env)

n_pass <- 0L
n_fail <- 0L
fail_labels <- character()
record <- function(cond, label) {
  if (isTRUE(cond)) { n_pass <<- n_pass + 1L; logf("PASS | ", label) }
  else { n_fail <<- n_fail + 1L; fail_labels <<- c(fail_labels, label); logf("FAIL | ", label) }
}
expect_error <- function(expr, pattern, label) {
  e <- tryCatch({ expr; NULL }, error = function(e) e)
  msg <- if (is.null(e)) "<no error raised>" else conditionMessage(e)
  record(!is.null(e) && grepl(pattern, msg, fixed = TRUE), paste0(label, " :: ", msg))
}

make_counts_obj <- function(cells, n_genes = 120L) {
  set.seed(20260804)
  genes <- paste0("G", seq_len(n_genes))
  m <- matrix(rpois(n_genes * length(cells), lambda = 0.5), nrow = n_genes, dimnames = list(genes, cells))
  Seurat::CreateSeuratObject(counts = Matrix::Matrix(m, sparse = TRUE), min.cells = 0, min.features = 0)
}

make_input_rds <- function(sample_ids, path, cells_per_sample = 25L, n_genes = 120L) {
  cells <- unlist(lapply(sample_ids, function(s) paste0(s, "_c", seq_len(cells_per_sample))), use.names = FALSE)
  obj <- make_counts_obj(cells, n_genes)
  obj$sample_id <- rep(sample_ids, each = cells_per_sample)
  obj$patient_id <- rep(paste0("P_", sample_ids), each = cells_per_sample)
  obj$condition <- rep(ifelse(seq_along(sample_ids) %% 2L == 1L, "Control", "Treatment"), each = cells_per_sample)
  obj$batch <- rep(ifelse(seq_along(sample_ids) %% 2L == 1L, "B1", "B2"), each = cells_per_sample)
  obj$tissue <- "PBMC"
  saveRDS(obj, path, compress = FALSE)
  invisible(path)
}

# Object with no real sample column: only the uniform orig.ident project name.
make_placeholder_rds <- function(path, n_cells = 75L, n_genes = 120L) {
  obj <- make_counts_obj(sprintf("cell%03d", seq_len(n_cells)), n_genes)
  saveRDS(obj, path, compress = FALSE)
  invisible(path)
}

# Object whose cell barcodes themselves carry leading zeros.
make_lz_barcode_rds <- function(path, n_genes = 120L) {
  cells <- sprintf("%03d", 1:100)
  obj <- make_counts_obj(cells, n_genes)
  obj$sample_id <- rep(c("S1", "S2", "S3", "S4"), each = 25)
  saveRDS(obj, path, compress = FALSE)
  invisible(path)
}

# Object carrying only sample_id (no patient/condition/batch/tissue columns):
# standardize_metadata() creates all-NA standard fields that must not shadow
# external alias columns during later merges.
make_sample_only_rds <- function(sample_ids, path, cells_per_sample = 25L, n_genes = 120L) {
  cells <- unlist(lapply(sample_ids, function(s) paste0(s, "_c", seq_len(cells_per_sample))), use.names = FALSE)
  obj <- make_counts_obj(cells, n_genes)
  obj$sample_id <- rep(sample_ids, each = cells_per_sample)
  saveRDS(obj, path, compress = FALSE)
  invisible(path)
}

# Object with a known patient value for the first sample and NA for the second;
# column selects the metadata column name the known values live in.
make_partial_patient_rds <- function(path, column = "patient_id") {
  cells <- unlist(lapply(c("S1", "S2"), function(s) paste0(s, "_c", seq_len(25L))), use.names = FALSE)
  obj <- make_counts_obj(cells)
  obj$sample_id <- rep(c("S1", "S2"), each = 25L)
  obj[[column]] <- c(rep("P1", 25L), rep(NA_character_, 25L))
  saveRDS(obj, path, compress = FALSE)
  invisible(path)
}

# Object whose sample_id column exists but is entirely missing: it carries no real
# sample information and must be treated like a placeholder for external adoption.
make_na_sample_rds <- function(path, n_cells = 50L, n_genes = 120L) {
  cells <- sprintf("nacell%03d", seq_len(n_cells))
  obj <- make_counts_obj(cells, n_genes)
  obj$sample_id <- NA_character_
  saveRDS(obj, path, compress = FALSE)
  invisible(path)
}

make_ctx <- function(case_root, cfg) {
  dirs <- list(input = file.path(case_root, "00_input_audit"), objects = file.path(case_root, "01_objects"),
               source = file.path(case_root, "11_source_data"), audit = file.path(case_root, "13_logs"), logs = file.path(case_root, "13_logs"))
  for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)
  list(cfg = cfg, dirs = dirs)
}

make_cfg <- function(input_path, include = NULL, input_extra = list(), type = "rds") {
  inp <- c(list(path = input_path, type = type, assay = "RNA", species = "human"), input_extra)
  if (!is.null(include)) inp$include_sample_ids <- include
  list(project_name = "cohort_lock_test", input = inp,
       metadata = list(sample_column = "auto", patient_column = "auto", condition_column = "auto", batch_column = "auto", tissue_column = "auto"),
       runtime = list(seed = 20260804))
}

run_case <- function(name, cfg) {
  case_root <- file.path(tmp_root, name)
  ctx <- make_ctx(case_root, cfg)
  res <- tryCatch({ env$stage_main(ctx); list(ok = TRUE, msg = "") }, error = function(e) list(ok = FALSE, msg = conditionMessage(e)))
  logf("case ", name, ": ok=", res$ok, if (nzchar(res$msg)) paste0(" msg=", res$msg) else "")
  list(root = case_root, ctx = ctx, ok = res$ok, msg = res$msg)
}

audit_path <- function(case) file.path(case$ctx$dirs$input, "cohort_selection_audit.csv")
saved_obj <- function(case) readRDS(file.path(case$ctx$dirs$objects, "02_raw_standardized_seurat.rds"))
ledger_has_warning <- function(case) {
  p <- file.path(case$ctx$dirs$audit, "issue_ledger.csv")
  file.exists(p) && any(utils::read.csv(p)$severity == "WARNING", na.rm = TRUE)
}
write_table <- function(path, header, rows) writeLines(c(header, rows), path)

run_all_tests <- function() {
  ## ---- synthetic inputs -----------------------------------------------------
  plain_ids <- c("S1", "S2", "S3", "S4")
  lz_ids <- c("001", "002", "003")
  plain_rds <- make_input_rds(plain_ids, file.path(tmp_root, "input_plain.rds"))
  lz_rds <- make_input_rds(lz_ids, file.path(tmp_root, "input_lz.rds"))
  placeholder_rds <- make_placeholder_rds(file.path(tmp_root, "input_placeholder.rds"))
  lz_barcode_rds <- make_lz_barcode_rds(file.path(tmp_root, "input_lz_barcode.rds"))

  ## ---- case 01: default, no include_sample_ids (audit still written) --------
  c1 <- run_case("case01_default", make_cfg(plain_rds))
  record(c1$ok, "default: stage_main succeeds without include_sample_ids")
  if (c1$ok) {
    o <- saved_obj(c1)
    record(ncol(o) == 100L && identical(sort(unique(o$sample_id)), plain_ids), "default: all 4 samples / 100 cells retained")
    record(file.exists(audit_path(c1)), "default: cohort_selection_audit.csv written even when unconfigured")
    a <- env$read_metadata_table(audit_path(c1), "sample_id")
    record(nrow(a) == 4L && all(a$selected) && all(grepl("no input.include_sample_ids", a$reason, fixed = TRUE)), "default: audit lists all samples selected with unconfigured reason")
    d <- env$read_metadata_table(file.path(c1$ctx$dirs$input, "sample_design_table.csv"), "sample_id")
    record(nrow(d) == 4L && all(d$n_cells == 25L), "default: sample_design_table.csv lists all 4 samples")
    expected <- c("count_layer_audit.csv", "detected_input_type.txt", "feature_metadata.csv", "metadata_mapping.csv", "sample_design_table.csv")
    record(all(file.exists(file.path(c1$ctx$dirs$input, expected))), "default: pre-existing input audit outputs still produced")
    record(file.exists(file.path(c1$ctx$dirs$source, "all_cells_import_metadata.csv")), "default: all_cells_import_metadata.csv still produced")
    mm <- env$read_metadata_table(file.path(c1$ctx$dirs$input, "metadata_mapping.csv"), "role")
    record(nrow(mm) == 5L && "sample_id" %in% mm$role, "default: metadata_mapping.csv intact")
  }

  ## ---- case 02: explicit empty include_sample_ids behaves like default ------
  c2 <- run_case("case02_empty", make_cfg(plain_rds, include = character(0)))
  record(c2$ok, "empty list: stage_main succeeds")
  if (c2$ok) {
    record(ncol(saved_obj(c2)) == 100L, "empty list: all cells retained")
    a <- env$read_metadata_table(audit_path(c2), "sample_id")
    record(nrow(a) == 4L && all(a$selected), "empty list: audit written with all samples selected")
  }

  ## ---- case 03: subset success, extra samples audited, order-independent ----
  c3 <- run_case("case03_subset", make_cfg(plain_rds, include = c("S3", "S1")))
  record(c3$ok, "subset: stage_main succeeds with include_sample_ids")
  if (c3$ok) {
    o <- saved_obj(c3)
    record(ncol(o) == 50L && identical(unique(o$sample_id), c("S1", "S3")), "subset: only S1/S3 cells (50) in saved object, config order irrelevant")
    a <- env$read_metadata_table(audit_path(c3), "sample_id")
    record(identical(names(a), c("sample_id", "n_cells", "selected", "reason")), "subset: audit columns are sample_id/n_cells/selected/reason")
    record(nrow(a) == 4L && sum(a$n_cells) == 100L && all(a$n_cells == 25L), "subset: audit covers all 4 samples with correct cell counts")
    record(identical(a$selected[match(c("S1", "S3"), a$sample_id)], c(TRUE, TRUE)) && identical(a$selected[match(c("S2", "S4"), a$sample_id)], c(FALSE, FALSE)), "subset: audit selected flags correct")
    record(all(grepl("included", a$reason[a$selected], fixed = TRUE)) && all(grepl("excluded", a$reason[!a$selected], fixed = TRUE)), "subset: audit reasons distinguish included/excluded")
    d <- env$read_metadata_table(file.path(c3$ctx$dirs$input, "sample_design_table.csv"), "sample_id")
    record(nrow(d) == 2L && identical(sort(d$sample_id), c("S1", "S3")), "subset: design table excludes S2/S4")
    ac <- utils::read.csv(file.path(c3$ctx$dirs$source, "all_cells_import_metadata.csv"), check.names = FALSE, stringsAsFactors = FALSE)
    record(nrow(ac) == 50L && !any(c("S2", "S4") %in% ac$sample_id), "subset: all_cells metadata excludes S2/S4 cells")
    mm <- env$read_metadata_table(file.path(c3$ctx$dirs$input, "metadata_mapping.csv"), "role")
    record(nrow(mm) == 5L && "sample_id" %in% mm$role, "subset: metadata_mapping.csv survives cell subsetting (attribute restored)")
    cla <- env$read_metadata_table(file.path(c3$ctx$dirs$input, "count_layer_audit.csv"), "nonnegative")
    record(cla$n_cells == 50L, "subset: count_layer_audit reflects filtered cell count")
  }

  ## ---- case 04: include every sample -----------------------------------------
  c4 <- run_case("case04_all", make_cfg(plain_rds, include = plain_ids))
  record(c4$ok, "include-all: stage_main succeeds")
  if (c4$ok) {
    record(ncol(saved_obj(c4)) == 100L, "include-all: all cells retained")
    a <- env$read_metadata_table(audit_path(c4), "sample_id")
    record(nrow(a) == 4L && all(a$selected), "include-all: audit written with every sample selected")
  }

  ## ---- case 05-08: invalid preset IDs stop, never auto-fill ------------------
  c5 <- run_case("case05_missing", make_cfg(plain_rds, include = c("S1", "SX")))
  record(!c5$ok && grepl("not present", c5$msg, fixed = TRUE) && grepl("SX", c5$msg, fixed = TRUE), paste0("missing ID: stops listing the absent ID :: ", c5$msg))
  record(!file.exists(audit_path(c5)), "missing ID: no audit file written on stop")

  c6 <- run_case("case06_duplicated", make_cfg(plain_rds, include = c("S1", "S1")))
  record(!c6$ok && grepl("duplicated", c6$msg, fixed = TRUE), paste0("duplicated ID: stops :: ", c6$msg))

  c7 <- run_case("case07_empty_id", make_cfg(plain_rds, include = c("S1", "")))
  record(!c7$ok && grepl("empty", c7$msg, fixed = TRUE), paste0("empty ID: stops :: ", c7$msg))

  c8 <- run_case("case08_na_id", make_cfg(plain_rds, include = c("S1", NA_character_)))
  record(!c8$ok && grepl("missing (NA)", c8$msg, fixed = TRUE), paste0("NA ID: stops :: ", c8$msg))

  ## ---- case 09: single-element NA must not fall back to full import --------
  c9a <- run_case("case09_na_logical", make_cfg(plain_rds, include = NA))
  record(!c9a$ok, paste0("single logical NA: stops instead of falling back to full import :: ", c9a$msg))
  c9b <- run_case("case09_na_character", make_cfg(plain_rds, include = NA_character_))
  record(!c9b$ok && grepl("missing (NA)", c9b$msg, fixed = TRUE), paste0("single character NA: stops :: ", c9b$msg))
  record(!file.exists(audit_path(c9a)) && !file.exists(audit_path(c9b)), "single NA: no audit / no full-import outputs produced")

  ## ---- case 10: whitespace and mixed-type IDs are rejected ------------------
  c10a <- run_case("case10_ws_lead", make_cfg(plain_rds, include = c(" S1")))
  record(!c10a$ok && grepl("whitespace", c10a$msg, fixed = TRUE), paste0("leading whitespace ID: rejected :: ", c10a$msg))
  c10b <- run_case("case10_ws_trail", make_cfg(plain_rds, include = c("S1 ")))
  record(!c10b$ok && grepl("whitespace", c10b$msg, fixed = TRUE), paste0("trailing whitespace ID: rejected :: ", c10b$msg))
  expect_error(env$resolve_include_sample_ids(make_cfg(plain_rds, include = list("S1", 2L))), "quoted strings", "mixed-type list ID: rejected")
  expect_error(env$resolve_include_sample_ids(make_cfg(plain_rds, include = c(1L, 2L))), "quoted strings", "integer IDs (unquoted YAML): rejected")

  ## ---- case 11: YAML boundary (quoted vs unquoted vs empty) -----------------
  yaml_case <- function(text) yaml::read_yaml(text = text)
  expect_error(env$resolve_include_sample_ids(yaml_case("input:\n  include_sample_ids: [001, 002]")), "quoted strings", "YAML unquoted [001, 002]: rejected (leading zeros would be lost)")
  r <- env$resolve_include_sample_ids(yaml_case("input:\n  include_sample_ids: [\"001\", \"002\"]"))
  record(identical(r, c("001", "002")), "YAML quoted [\"001\", \"002\"]: parsed as character IDs with leading zeros")
  record(is.null(env$resolve_include_sample_ids(yaml_case("input:\n  include_sample_ids: []"))), "YAML []: resolves to NULL (no filtering)")
  record(is.null(env$resolve_include_sample_ids(yaml_case("input:\n  include_sample_ids:"))), "YAML empty value: resolves to NULL (no filtering)")
  expect_error(env$resolve_include_sample_ids(yaml_case("input:\n  include_sample_ids: [\"001\", 2]")), "quoted strings", "YAML mixed types: rejected as ambiguous")
  expect_error(env$resolve_include_sample_ids(yaml_case("input:\n  include_sample_ids: [\" S1\"]")), "whitespace", "YAML whitespace ID: rejected")

  ## ---- case 12: leading-zero samples end to end ------------------------------
  c12 <- run_case("case12_lz_subset", make_cfg(lz_rds, include = c("001", "003")))
  record(c12$ok, "leading-zero: stage_main succeeds with quoted IDs")
  if (c12$ok) {
    o <- saved_obj(c12)
    record(ncol(o) == 50L && identical(unique(o$sample_id), c("001", "003")), "leading-zero: only 001/003 cells retained, IDs keep leading zeros")
    a <- env$read_metadata_table(audit_path(c12), "sample_id")
    record(identical(a$sample_id, lz_ids), "leading-zero: audit round-trip preserves 001/002/003 as character")
    record(identical(a$selected, c(TRUE, FALSE, TRUE)), "leading-zero: audit selected flags correct")
  }

  ## ---- case 13: leading-zero keys in CSV/TSV metadata ------------------------
  lz_csv <- file.path(tmp_root, "sample_meta_lz.csv")
  write_table(lz_csv, "sample_id,group_label", c("001,grpA", "002,grpB", "003,grpC"))
  lz_tsv <- file.path(tmp_root, "sample_meta_lz.tsv")
  write_table(lz_tsv, "sample_id\tgroup_label", c("001\tgrpA", "002\tgrpB", "003\tgrpC"))
  cellkey_csv <- file.path(tmp_root, "cellkey_lz.csv")
  write_table(cellkey_csv, "cell_id,score", c("001,0.1", "002,0.2"))
  mixed_csv <- file.path(tmp_root, "mixed_key.csv")
  write_table(mixed_csv, "sample_id,grp", c("001,a", "x,b"))
  role_csv <- file.path(tmp_root, "role_lz.csv")
  write_table(role_csv, "cell_id,patient_id,condition", c("c1,001,01", "c2,002,02"))

  d_csv <- env$read_metadata_table(lz_csv, "sample_id")
  record(identical(d_csv$sample_id, lz_ids) && is.character(d_csv$sample_id), "read_metadata_table CSV: leading-zero key column preserved as character")
  d_tsv <- env$read_metadata_table(lz_tsv, "sample_id")
  record(identical(d_tsv$sample_id, lz_ids) && is.character(d_tsv$sample_id), "read_metadata_table TSV: leading-zero key column preserved as character")
  d_cell <- env$read_metadata_table(cellkey_csv, "cell_id")
  record(identical(d_cell$cell_id, c("001", "002")), "read_metadata_table: cell-level key column leading zeros preserved")
  d_mixed <- env$read_metadata_table(mixed_csv, "sample_id")
  record(identical(d_mixed$sample_id, c("001", "x")), "read_metadata_table: mixed key column keeps original strings (no lossy conversion)")
  d_role <- env$read_metadata_table(role_csv, "cell_id", env$metadata_id_columns(make_cfg(plain_rds)))
  record(identical(d_role$patient_id, c("001", "002")) && identical(d_role$condition, c("01", "02")), "read_metadata_table: patient/condition ID columns keep leading zeros")
  d_raw <- utils::read.csv(lz_csv, check.names = FALSE, stringsAsFactors = FALSE)
  record(identical(class(d_raw$sample_id), "integer"), "hazard documented: default read.csv converts 001/002/003 to integer 1/2/3")

  c13 <- run_case("case13_lz_samplemeta", make_cfg(lz_rds, include = c("001", "003"),
    input_extra = list(sample_metadata_path = lz_csv, sample_metadata_key = "sample_id")))
  record(c13$ok, "leading-zero sample metadata join: stage_main succeeds (key matched as character)")
  if (c13$ok) {
    o <- saved_obj(c13)
    record(identical(sort(unique(o$group_label)), c("grpA", "grpC")), "leading-zero sample metadata join: group_label attached to retained cells only")
    record(identical(unique(o$sample_id), c("001", "003")), "leading-zero sample metadata join: sample IDs unchanged after join")
  }

  ## ---- case 14: sample_id provided only by the cell table (counterexample) --
  ph_cells <- sprintf("cell%03d", 1:75)
  ph_sample <- rep(lz_ids, each = 25)
  cellmeta_a <- file.path(tmp_root, "cellmeta_provide_sampleid.csv")
  write_table(cellmeta_a, "cell_id,sample_id", paste0(ph_cells, ",", ph_sample))
  # A barcode map can supply sample IDs needed to join a second, sample-level table.
  sample_csv <- file.path(tmp_root, "two_tables.csv")
  write_table(sample_csv, "sample_id,patient_id", c("001,01", "002,02", "003,1"))
  combined <- run_case("both_tables", make_cfg(placeholder_rds, include = c("001", "003"),
      input_extra = list(metadata_path = cellmeta_a, metadata_barcode_column = "cell_id",
                         sample_metadata_path = sample_csv, sample_metadata_key = "sample_id")))
  record(combined$ok && setequal(saved_obj(combined)$patient_id, c("01", "1")),
         "External barcode and sample tables preserve distinct patient IDs")
  # Partially matched values must not reach composition or DE with two
  # conflicting rows for a single biological sample.
  incomplete_map <- file.path(tmp_root, "missing_donor.csv")
  partial <- read.csv(cellmeta_a, colClasses = "character")
  partial$donor_id <- paste0("d", partial$sample_id)
  partial$donor_id[1] <- NA_character_
  write.csv(partial, incomplete_map, row.names = FALSE)
  absent <- run_case("partial_donor", make_cfg(placeholder_rds, input_extra = list(
    metadata_path = incomplete_map, metadata_barcode_column = "cell_id")))
  record(!absent$ok && grepl("partial missingness", absent$msg, fixed = TRUE),
         "partially unknown donor within a single sample rejected at import")
  c14 <- run_case("case14_celltable_provides_sampleid", make_cfg(placeholder_rds, include = c("001", "003"),
    input_extra = list(metadata_path = cellmeta_a, metadata_barcode_column = "cell_id")))
  record(c14$ok, "cell table provides sample_id: stage_main succeeds (filter sees post-merge sample_id)")
  if (c14$ok) {
    o <- saved_obj(c14)
    record(ncol(o) == 50L && identical(unique(o$sample_id), c("001", "003")), "cell table provides sample_id: only 001/003 cells retained")
    a <- env$read_metadata_table(audit_path(c14), "sample_id")
    record(identical(a$sample_id, lz_ids) && identical(a$selected, c(TRUE, FALSE, TRUE)), "cell table provides sample_id: audit reflects adopted IDs")
  }

  cellmeta_b <- file.path(tmp_root, "cellmeta_provide_sample_alias.csv")
  write_table(cellmeta_b, "cell_id,sample", paste0(ph_cells, ",", ph_sample))
  c15 <- run_case("case15_celltable_sample_alias", make_cfg(placeholder_rds, include = c("001", "003"),
    input_extra = list(metadata_path = cellmeta_b, metadata_barcode_column = "cell_id")))
  record(c15$ok, "cell table provides 'sample' alias column: adopted over placeholder")
  if (c15$ok) {
    o <- saved_obj(c15)
    record(ncol(o) == 50L && identical(unique(o$sample_id), c("001", "003")), "cell table 'sample' alias: only 001/003 cells retained")
  }

  ## ---- case 16: replacing a non-placeholder sample_id is refused ------------
  plain_cells <- unlist(lapply(plain_ids, function(s) paste0(s, "_c", 1:25)), use.names = FALSE)
  cellmeta_x <- file.path(tmp_root, "cellmeta_replace_sampleid.csv")
  write_table(cellmeta_x, "cell_id,sample_id", paste0(plain_cells, ",X9"))
  c16 <- run_case("case16_replace_nonplaceholder", make_cfg(plain_rds,
    input_extra = list(metadata_path = cellmeta_x, metadata_barcode_column = "cell_id")))
  record(!c16$ok && grepl("non-placeholder sample_id", c16$msg, fixed = TRUE), paste0("cell table replacing non-placeholder sample_id: refused :: ", c16$msg))

  cellmeta_y <- file.path(tmp_root, "cellmeta_replace_sample_alias.csv")
  write_table(cellmeta_y, "cell_id,sample", paste0(plain_cells, ",X9"))
  c17 <- run_case("case17_replace_via_alias", make_cfg(plain_rds,
    input_extra = list(metadata_path = cellmeta_y, metadata_barcode_column = "cell_id")))
  record(!c17$ok && grepl("non-placeholder sample_id", c17$msg, fixed = TRUE), paste0("cell table 'sample' alias replacing non-placeholder sample_id: refused :: ", c17$msg))

  cellmeta_same <- file.path(tmp_root, "cellmeta_same_sampleid.csv")
  write_table(cellmeta_same, "cell_id,sample_id,score", paste0(plain_cells, ",", rep(plain_ids, each = 25), ",", seq_along(plain_cells) / 100))
  c18 <- run_case("case18_identical_sampleid", make_cfg(plain_rds, include = c("S1", "S3"),
    input_extra = list(metadata_path = cellmeta_same, metadata_barcode_column = "cell_id")))
  record(c18$ok, "cell table with identical sample_id values: allowed")
  if (c18$ok) {
    o <- saved_obj(c18)
    record(ncol(o) == 50L && identical(unique(o$sample_id), c("S1", "S3")) && "score" %in% names(o[[]]), "identical sample_id: filter applied on unchanged IDs, score attached")
  }

  ## ---- case 19: leading-zero barcode / patient / condition end to end -------
  lz_cells <- sprintf("%03d", 1:100)
  cellmeta_lz <- file.path(tmp_root, "cellmeta_lz_roles.csv")
  write_table(cellmeta_lz, "cell_id,patient_id,condition,score",
              paste0(lz_cells, ",", rep(c("001", "002", "003", "004"), each = 25), ",",
                     rep(c("01", "02", "01", "02"), each = 25), ",", seq_along(lz_cells) / 100))
  c19 <- run_case("case19_lz_barcode_roles", make_cfg(lz_barcode_rds, include = c("S1", "S3"),
    input_extra = list(metadata_path = cellmeta_lz, metadata_barcode_column = "cell_id")))
  record(c19$ok, "leading-zero barcodes/patient/condition: stage_main succeeds (barcode key matched as character)")
  if (c19$ok) {
    o <- saved_obj(c19)
    record(ncol(o) == 50L && identical(unique(o$sample_id), c("S1", "S3")), "leading-zero roles: filter applied correctly")
    record(identical(unique(o$patient_id), c("001", "003")), "leading-zero roles: patient_id keeps leading zeros")
    record(identical(unique(o$condition), "01"), "leading-zero roles: condition keeps leading zeros")
  }

  ## ---- case 20: duplicate keys in metadata stop ------------------------------
  dup_cell_csv <- file.path(tmp_root, "cell_meta_dup.csv")
  write_table(dup_cell_csv, "cell_id,score", c("S1_c1,0.1", "S1_c1,0.2"))
  c20 <- run_case("case20_dup_cellkey", make_cfg(plain_rds, input_extra = list(metadata_path = dup_cell_csv, metadata_barcode_column = "cell_id")))
  record(!c20$ok && grepl("barcode key is duplicated", c20$msg, fixed = TRUE), paste0("duplicated cell metadata barcode key: stops :: ", c20$msg))

  dup_sm_csv <- file.path(tmp_root, "sample_meta_dup.csv")
  write_table(dup_sm_csv, "sample_id,group_label", c("S1,grpA", "S1,grpB", "S2,grpC", "S3,grpD", "S4,grpE"))
  c21 <- run_case("case21_dup_samplekey", make_cfg(plain_rds, input_extra = list(sample_metadata_path = dup_sm_csv, sample_metadata_key = "sample_id")))
  record(!c21$ok && grepl("Sample metadata key is duplicated", c21$msg, fixed = TRUE), paste0("duplicated sample metadata key: stops (existing behaviour retained) :: ", c21$msg))

  ## ---- case 22: sample metadata missing an included sample stops ------------
  partial_sm_csv <- file.path(tmp_root, "sample_meta_partial.csv")
  write_table(partial_sm_csv, "sample_id,group_label", c("001,grpA", "002,grpB"))
  c22 <- run_case("case22_missing_included", make_cfg(lz_rds, include = c("001", "003"),
    input_extra = list(sample_metadata_path = partial_sm_csv, sample_metadata_key = "sample_id")))
  record(!c22$ok && grepl("missing sample_id values", c22$msg, fixed = TRUE) && grepl("003", c22$msg, fixed = TRUE), paste0("sample metadata missing included sample 003: stops :: ", c22$msg))

  ## ---- case 23: cell metadata integration with filter -----------------------
  full_cell_csv <- file.path(tmp_root, "cell_meta_full.csv")
  write_table(full_cell_csv, "cell_id,score", paste0(plain_cells, ",", seq_along(plain_cells) / 100))
  c23 <- run_case("case23_cellmeta_filter", make_cfg(plain_rds, include = c("S1", "S3"),
    input_extra = list(metadata_path = full_cell_csv, metadata_barcode_column = "cell_id")))
  record(c23$ok, "cell metadata + filter: stage_main succeeds")
  if (c23$ok) {
    o <- saved_obj(c23)
    record(ncol(o) == 50L && "score" %in% names(o[[]]) && all(!is.na(o$score)), "cell metadata + filter: score attached to all 50 retained cells")
  }

  nomatch_csv <- file.path(tmp_root, "cell_meta_nomatch.csv")
  write_table(nomatch_csv, "cell_id,score", c("ZZZ_c1,0.1", "ZZZ_c2,0.2"))
  c24 <- run_case("case24_nomatch", make_cfg(plain_rds, input_extra = list(metadata_path = nomatch_csv, metadata_barcode_column = "cell_id")))
  record(!c24$ok && grepl("No cell barcodes matched", c24$msg, fixed = TRUE), paste0("cell metadata with no matching barcodes: stops (existing behaviour retained) :: ", c24$msg))

  ## ---- case 25: external role aliases adopted into all-NA standard fields ---
  so_rds <- make_sample_only_rds(c("S1", "S2"), file.path(tmp_root, "input_sample_only.rds"))
  alias_sm <- file.path(tmp_root, "sample_meta_aliases.csv")
  write_table(alias_sm, "sample_id,donor_id,group,lane,site", c("S1,001,A,L1,T1", "S2,002,B,L2,T2"))
  c25 <- run_case("case25_alias_adoption", make_cfg(so_rds, input_extra = list(sample_metadata_path = alias_sm, sample_metadata_key = "sample_id")))
  record(c25$ok, "alias adoption: stage_main succeeds with donor_id/group/lane/site aliases")
  if (c25$ok) {
    o <- saved_obj(c25)
    record(identical(unique(o$patient_id), c("001", "002")), "alias adoption: donor_id adopted into patient_id, leading zeros preserved")
    record(identical(unique(o$condition), c("A", "B")), "alias adoption: group adopted into condition")
    record(identical(unique(o$batch), c("L1", "L2")) && identical(unique(o$tissue), c("T1", "T2")), "alias adoption: lane/site adopted into batch/tissue")
  }

  ## ---- case 26-27: contradictory external donor/group values are refused ----
  conflict_donor_sm <- file.path(tmp_root, "sample_meta_conflict_donor.csv")
  write_table(conflict_donor_sm, "sample_id,donor_id", c("S1,P_X", "S2,P_S2", "S3,P_S3", "S4,P_S4"))
  c26 <- run_case("case26_conflict_donor", make_cfg(plain_rds, input_extra = list(sample_metadata_path = conflict_donor_sm, sample_metadata_key = "sample_id")))
  record(!c26$ok && grepl("contradicts", c26$msg, fixed = TRUE) && grepl("patient_id", c26$msg, fixed = TRUE), paste0("conflicting donor_id vs known patient_id: refused :: ", c26$msg))

  conflict_group_sm <- file.path(tmp_root, "sample_meta_conflict_group.csv")
  write_table(conflict_group_sm, "sample_id,group", c("S1,Treatment", "S2,Treatment", "S3,Control", "S4,Treatment"))
  c27 <- run_case("case27_conflict_group", make_cfg(plain_rds, input_extra = list(sample_metadata_path = conflict_group_sm, sample_metadata_key = "sample_id")))
  record(!c27$ok && grepl("contradicts", c27$msg, fixed = TRUE) && grepl("condition", c27$msg, fixed = TRUE), paste0("conflicting group vs known condition: refused :: ", c27$msg))

  ## ---- case 28: external NA never overwrites known values; gaps are filled --
  partial_rds <- make_partial_patient_rds(file.path(tmp_root, "input_partial_patient.rds"))
  partial_donor_sm <- file.path(tmp_root, "sample_meta_partial_donor.csv")
  write_table(partial_donor_sm, "sample_id,donor_id", c("S1,NA", "S2,002"))
  c28 <- run_case("case28_na_no_overwrite", make_cfg(partial_rds, input_extra = list(sample_metadata_path = partial_donor_sm, sample_metadata_key = "sample_id")))
  record(c28$ok, "external NA on known rows: stage_main succeeds (no false conflict)")
  if (c28$ok) {
    o <- saved_obj(c28)
    pv <- tapply(o$patient_id, o$sample_id, function(x) unique(x[!is.na(x)]))
    record(identical(pv[["S1"]], "P1") && identical(pv[["S2"]], "002"), "external NA keeps known patient_id; missing rows filled from donor_id (leading zeros kept)")
  }

  ## ---- case 29: identical external values are allowed ------------------------
  same_donor_sm <- file.path(tmp_root, "sample_meta_same_donor.csv")
  write_table(same_donor_sm, "sample_id,donor_id", paste0(plain_ids, ",", paste0("P_", plain_ids)))
  c29 <- run_case("case29_identical_donor", make_cfg(plain_rds, input_extra = list(sample_metadata_path = same_donor_sm, sample_metadata_key = "sample_id")))
  record(c29$ok, "identical donor_id values: allowed (no false conflict)")
  if (c29$ok) record(identical(unique(saved_obj(c29)$patient_id), paste0("P_", plain_ids)), "identical donor_id: known patient_id unchanged")

  ## ---- case 30: multi-table aliases (cell table sample alias + sample table) -
  cellmeta_alias2 <- file.path(tmp_root, "cellmeta_sample_alias2.csv")
  write_table(cellmeta_alias2, "cell_id,sample", paste0(ph_cells, ",", ph_sample))
  multi_alias_sm <- file.path(tmp_root, "sample_meta_multi_alias.csv")
  write_table(multi_alias_sm, "sample_id,donor_id,group", c("001,01,A", "002,02,B", "003,03,A"))
  c30 <- run_case("case30_multi_table_aliases", make_cfg(placeholder_rds, include = c("001", "003"),
    input_extra = list(metadata_path = cellmeta_alias2, metadata_barcode_column = "cell_id",
                       sample_metadata_path = multi_alias_sm, sample_metadata_key = "sample_id")))
  record(c30$ok, "multi-table aliases: stage_main succeeds (cell table sample alias + sample table donor_id/group)")
  if (c30$ok) {
    o <- saved_obj(c30)
    record(ncol(o) == 50L && identical(unique(o$sample_id), c("001", "003")), "multi-table aliases: sample_id adopted from cell table alias, cohort filter applied")
    record(identical(unique(o$patient_id), c("01", "03")) && identical(unique(o$condition), "A"), "multi-table aliases: donor_id/group adopted into patient_id/condition with leading zeros")
  }

  ## ---- case 31: a second table contradicting the first is refused -----------
  cellmeta_donor <- file.path(tmp_root, "cellmeta_donor_alias.csv")
  write_table(cellmeta_donor, "cell_id,sample,donor", paste0(ph_cells, ",", ph_sample, ",", rep(c("D1", "D2", "D3"), each = 25)))
  conflict_subject_sm <- file.path(tmp_root, "sample_meta_conflict_subject.csv")
  write_table(conflict_subject_sm, "sample_id,subject", c("001,X1", "002,D2", "003,D3"))
  c31 <- run_case("case31_multitable_conflict", make_cfg(placeholder_rds,
    input_extra = list(metadata_path = cellmeta_donor, metadata_barcode_column = "cell_id",
                       sample_metadata_path = conflict_subject_sm, sample_metadata_key = "sample_id")))
  record(!c31$ok && grepl("contradicts", c31$msg, fixed = TRUE) && grepl("patient_id", c31$msg, fixed = TRUE), paste0("second table contradicting first table patient values: refused :: ", c31$msg))

  ## ---- case 32: multiple candidate columns respect config and keep extras ---
  so4_rds <- make_sample_only_rds(plain_ids, file.path(tmp_root, "input_sample_only4.rds"))
  multi_cand_sm <- file.path(tmp_root, "sample_meta_multi_candidate.csv")
  write_table(multi_cand_sm, "sample_id,donor_id,subject", c("S1,001,SUB1", "S2,002,SUB2", "S3,003,SUB3", "S4,004,SUB4"))
  c32a <- run_case("case32a_auto_candidate", make_cfg(so4_rds, input_extra = list(sample_metadata_path = multi_cand_sm, sample_metadata_key = "sample_id")))
  record(c32a$ok, "multiple candidates (auto): stage_main succeeds")
  if (c32a$ok) {
    o <- saved_obj(c32a)
    record(identical(unique(o$patient_id), c("001", "002", "003", "004")), "multiple candidates (auto): alias order picks donor_id into patient_id")
    record("subject" %in% names(o[[]]) && identical(unique(o$subject), c("SUB1", "SUB2", "SUB3", "SUB4")), "multiple candidates (auto): non-source subject column kept as legitimate extra column")
  }
  cfg32b <- make_cfg(so4_rds, input_extra = list(sample_metadata_path = multi_cand_sm, sample_metadata_key = "sample_id"))
  cfg32b$metadata$patient_column <- "subject"
  c32b <- run_case("case32b_explicit_candidate", cfg32b)
  record(c32b$ok, "multiple candidates (explicit patient_column): stage_main succeeds")
  if (c32b$ok) {
    o <- saved_obj(c32b)
    record(identical(unique(o$patient_id), c("SUB1", "SUB2", "SUB3", "SUB4")), "multiple candidates (explicit): configured subject column wins over donor_id alias")
    record("donor_id" %in% names(o[[]]) && identical(unique(o$donor_id), c("001", "002", "003", "004")), "multiple candidates (explicit): non-source donor_id column kept with leading zeros")
  }

  ## ---- case 33: explicitly configured sample column is not reset -------------
  lib_cellmeta <- file.path(tmp_root, "cellmeta_library_id.csv")
  write_table(lib_cellmeta, "cell_id,library_id", paste0(ph_cells, ",", ph_sample))
  cfg33 <- make_cfg(placeholder_rds, include = c("001", "003"),
    input_extra = list(metadata_path = lib_cellmeta, metadata_barcode_column = "cell_id"))
  cfg33$metadata$sample_column <- "library_id"
  c33 <- run_case("case33_explicit_sample_column", cfg33)
  record(c33$ok, "explicit sample column from cell table: stage_main succeeds (adopted IDs not reset)")
  if (c33$ok) {
    o <- saved_obj(c33)
    record(ncol(o) == 50L && identical(unique(o$sample_id), c("001", "003")), "explicit sample column: adopted library_id values survive standardize_metadata (no reset to placeholder)")
    a <- env$read_metadata_table(audit_path(c33), "sample_id")
    record(identical(a$sample_id, lz_ids) && identical(a$selected, c(TRUE, FALSE, TRUE)), "explicit sample column: cohort filter and audit see the adopted IDs")
  }

  ## ---- case 34: explicit patient column, partial cell match, NA guard -------
  partial_donor_rds <- make_partial_patient_rds(file.path(tmp_root, "input_partial_donor.rds"), column = "donor_id")
  cellmeta_partial <- file.path(tmp_root, "cellmeta_partial_donor.csv")
  write_table(cellmeta_partial, "cell_id,donor_id", paste0(paste0("S2_c", seq_len(25L)), ",002"))
  cfg34 <- make_cfg(partial_donor_rds, input_extra = list(metadata_path = cellmeta_partial, metadata_barcode_column = "cell_id"))
  cfg34$metadata$patient_column <- "donor_id"
  c34 <- run_case("case34_explicit_patient_na_guard", cfg34)
  record(c34$ok, "explicit patient column with partial cell match: stage_main succeeds")
  if (c34$ok) {
    o <- saved_obj(c34)
    pv <- tapply(o$patient_id, o$sample_id, function(x) unique(x[!is.na(x)]))
    record(identical(pv[["S1"]], "P1") && identical(pv[["S2"]], "002"), "explicit patient column: external NA rows never overwrite known patient_id (P1 kept, 002 adopted)")
  }

  ## ---- case 35-37: placeholder sample_id needs a valid ID for EVERY barcode --
  # Review counterexample: a cell-level table that supplies sample_id for only
  # part of the barcodes used to be adopted partially, letting unmatched cells
  # keep the orig.ident placeholder and silently form a fake sample.
  ph10_cells <- sprintf("cell%03d", 1:100)
  ph10_ids <- sprintf("S%02d", 1:10)
  ph10_sample <- rep(ph10_ids, each = 10)
  ph10_rds <- make_placeholder_rds(file.path(tmp_root, "input_placeholder10.rds"), n_cells = 100L)
  cellmeta_90 <- file.path(tmp_root, "cellmeta_sampleid_90pct.csv")
  write_table(cellmeta_90, "cell_id,sample_id", paste0(ph10_cells[1:90], ",", ph10_sample[1:90]))
  c35 <- run_case("case35_partial_sampleid_placeholder", make_cfg(ph10_rds,
    input_extra = list(metadata_path = cellmeta_90, metadata_barcode_column = "cell_id")))
  record(!c35$ok && grepl("every cell", c35$msg, fixed = TRUE), paste0("placeholder + sample_id table covering 90% of barcodes: stops :: ", c35$msg))
  record(!file.exists(file.path(c35$ctx$dirs$objects, "02_raw_standardized_seurat.rds")), "placeholder + 90% sample_id table: no object saved, no fake placeholder sample produced")

  cellmeta_blank_id <- file.path(tmp_root, "cellmeta_sampleid_blank.csv")
  blank_rows <- paste0(ph10_cells, ",", ph10_sample)
  blank_rows[7] <- paste0(ph10_cells[7], ",")
  write_table(cellmeta_blank_id, "cell_id,sample_id", blank_rows)
  c36 <- run_case("case36_blank_sampleid_cell", make_cfg(ph10_rds,
    input_extra = list(metadata_path = cellmeta_blank_id, metadata_barcode_column = "cell_id")))
  record(!c36$ok && grepl("every cell", c36$msg, fixed = TRUE), paste0("placeholder + one blank sample_id value: stops :: ", c36$msg))

  cellmeta_full10 <- file.path(tmp_root, "cellmeta_sampleid_full.csv")
  write_table(cellmeta_full10, "cell_id,sample_id", paste0(ph10_cells, ",", ph10_sample))
  c37 <- run_case("case37_full_sampleid_placeholder", make_cfg(ph10_rds, include = ph10_ids[c(1, 10)],
    input_extra = list(metadata_path = cellmeta_full10, metadata_barcode_column = "cell_id")))
  record(c37$ok, "placeholder + 100% sample_id table: stage_main succeeds (all barcodes adopted)")
  if (c37$ok) {
    o <- saved_obj(c37)
    record(ncol(o) == 20L && identical(sort(unique(o$sample_id)), ph10_ids[c(1, 10)]), "placeholder + 100% sample_id table: every barcode adopted, cohort filter applied")
  }

  ## ---- case 38-39: whole-sample omission from a cell-level table --------------
  # Review counterexample: 10 real samples, external cell table annotates condition
  # and donor for the first 9 only (exactly 90% barcode match, previously silent).
  so10_ids <- sprintf("S%02d", 1:10)
  so10_rds <- make_sample_only_rds(so10_ids, file.path(tmp_root, "input_sample_only10.rds"), cells_per_sample = 10L)
  so10_cells <- unlist(lapply(so10_ids, function(s) paste0(s, "_c", 1:10)), use.names = FALSE)
  rows_9of10 <- unlist(lapply(1:9, function(i) paste0(paste0(so10_ids[i], "_c", 1:10), ",",
    if (i %% 2L == 1L) "Ctrl" else "Treated", ",", sprintf("D%02d", i))))
  cellmeta_9of10 <- file.path(tmp_root, "cellmeta_condition_9of10.csv")
  write_table(cellmeta_9of10, "cell_id,condition,donor_id", rows_9of10)
  c38 <- run_case("case38_condition_9of10", make_cfg(so10_rds,
    input_extra = list(metadata_path = cellmeta_9of10, metadata_barcode_column = "cell_id")))
  record(!c38$ok && grepl("condition", c38$msg, fixed = TRUE) && grepl("S10", c38$msg, fixed = TRUE), paste0("cell table annotating 9 of 10 samples (exactly 90% match): stops naming the omitted sample :: ", c38$msg))
  record(ledger_has_warning(c38), "exactly-90% match: warning recorded in the issue ledger before the stop")

  c39 <- run_case("case39_condition_9of10_filtered", make_cfg(so10_rds, include = so10_ids[1:9],
    input_extra = list(metadata_path = cellmeta_9of10, metadata_barcode_column = "cell_id")))
  record(c39$ok, "9-of-10 annotation with the omitted sample excluded by the include list: allowed")
  if (c39$ok) {
    record(ncol(saved_obj(c39)) == 90L, "9-of-10 filtered: only the 9 annotated samples retained")
    record(ledger_has_warning(c39), "9-of-10 filtered: non-100% match still recorded as warning")
  }

  ## ---- case 40-42: patient partial across included samples --------------------
  rows_donor9 <- unlist(lapply(1:9, function(i) paste0(paste0(so10_ids[i], "_c", 1:10), ",", sprintf("D%02d", i))))
  cellmeta_donor9 <- file.path(tmp_root, "cellmeta_donor_9of10.csv")
  write_table(cellmeta_donor9, "cell_id,donor_id", rows_donor9)
  c40 <- run_case("case40_donor_9of10", make_cfg(so10_rds,
    input_extra = list(metadata_path = cellmeta_donor9, metadata_barcode_column = "cell_id")))
  record(!c40$ok && grepl("patient_id", c40$msg, fixed = TRUE) && grepl("S10", c40$msg, fixed = TRUE), paste0("external donor for only 9 of 10 included samples: stops :: ", c40$msg))

  cellmeta_score95 <- file.path(tmp_root, "cellmeta_score_95pct.csv")
  write_table(cellmeta_score95, "cell_id,score", paste0(so10_cells[1:95], ",", seq_len(95) / 100))
  c41 <- run_case("case41_score_only_95pct", make_cfg(so10_rds,
    input_extra = list(metadata_path = cellmeta_score95, metadata_barcode_column = "cell_id")))
  record(c41$ok, "score-only external table at 95% match, no donor/group anywhere: allowed (descriptive scenario)")
  if (c41$ok) {
    o <- saved_obj(c41)
    record(ncol(o) == 100L && "score" %in% names(o[[]]) && sum(!is.na(o$score)) == 95L, "score-only 95%: all cells kept, score attached to matched cells only")
    record(ledger_has_warning(c41), "score-only 95%: warning recorded (any non-100% match warns)")
  }

  score95_plain <- file.path(tmp_root, "cellmeta_score95_plain.csv")
  write_table(score95_plain, "cell_id,score", paste0(plain_cells[1:95], ",", seq_len(95) / 100))
  c42 <- run_case("case42_score95_complete_design", make_cfg(plain_rds,
    input_extra = list(metadata_path = score95_plain, metadata_barcode_column = "cell_id")))
  record(c42$ok, "score-only 95% match on an already-complete design: allowed, design unchanged")
  if (c42$ok) {
    o <- saved_obj(c42)
    record(ncol(o) == 100L && identical(sort(unique(o$condition)), c("Control", "Treatment")), "score-only 95% complete design: no cells dropped, condition intact")
    record(ledger_has_warning(c42), "score-only 95% complete design: warning recorded")
  }

  ## ---- case 43-44: blank barcode keys are rejected ----------------------------
  blank_key_csv <- file.path(tmp_root, "cell_meta_blank_key.csv")
  write_table(blank_key_csv, "cell_id,score", c("S1_c1,0.1", ",0.2", "S1_c3,0.3"))
  c43 <- run_case("case43_blank_cellkey", make_cfg(plain_rds,
    input_extra = list(metadata_path = blank_key_csv, metadata_barcode_column = "cell_id")))
  record(!c43$ok && grepl("blank", c43$msg, fixed = TRUE), paste0("blank barcode in cell metadata key: rejected :: ", c43$msg))

  blank_sm_csv <- file.path(tmp_root, "sample_meta_blank_key.csv")
  write_table(blank_sm_csv, "sample_id,group_label", c("S1,grpA", ",grpB", "S3,grpC", "S4,grpD"))
  c44 <- run_case("case44_blank_samplekey", make_cfg(plain_rds,
    input_extra = list(sample_metadata_path = blank_sm_csv, sample_metadata_key = "sample_id")))
  record(!c44$ok && grepl("blank", c44$msg, fixed = TRUE), paste0("blank key in sample metadata: rejected :: ", c44$msg))

  ## ---- case 45-46: entirely missing sample_id behaves like a placeholder ------
  na_rds <- make_na_sample_rds(file.path(tmp_root, "input_na_sampleid.rds"), n_cells = 50L)
  na_cells <- sprintf("nacell%03d", 1:50)
  na_sample <- rep(c("A1", "A2"), each = 25)
  cellmeta_na_full <- file.path(tmp_root, "cellmeta_na_sampleid_full.csv")
  write_table(cellmeta_na_full, "cell_id,sample_id", paste0(na_cells, ",", na_sample))
  c45 <- run_case("case45_na_sampleid_adopted", make_cfg(na_rds, include = "A1",
    input_extra = list(metadata_path = cellmeta_na_full, metadata_barcode_column = "cell_id")))
  record(c45$ok, "all-NA sample_id + 100% external sample column: adopted (missing sample_id treated as placeholder)")
  if (c45$ok) {
    o <- saved_obj(c45)
    record(ncol(o) == 25L && identical(unique(o$sample_id), "A1"), "all-NA sample_id adopted: cohort filter sees the adopted IDs")
  }

  cellmeta_na_partial <- file.path(tmp_root, "cellmeta_na_sampleid_partial.csv")
  write_table(cellmeta_na_partial, "cell_id,sample_id", paste0(na_cells[1:40], ",", na_sample[1:40]))
  c46 <- run_case("case46_na_sampleid_partial", make_cfg(na_rds,
    input_extra = list(metadata_path = cellmeta_na_partial, metadata_barcode_column = "cell_id")))
  record(!c46$ok && grepl("every cell", c46$msg, fixed = TRUE), paste0("all-NA sample_id + partial external sample column: stops :: ", c46$msg))
}

harness_error <- NULL
tryCatch(run_all_tests(), error = function(e) { harness_error <<- conditionMessage(e); logf("HARNESS ERROR | ", harness_error) })

summary_line <- sprintf("COHORT_LOCK_TESTS pass=%d fail=%d%s", n_pass, n_fail, if (is.null(harness_error)) "" else " harness_error=TRUE")
logf(summary_line)
if (n_fail) logf("FAILED: ", paste(fail_labels, collapse = " | "))
close(log_con)
cat(summary_line, "\n")
if (!is.null(harness_error)) stop(harness_error)
if (n_fail) stop(paste(fail_labels, collapse = "\n"))

stage_main <- function(ctx) {
  cfg <- ctx$cfg
  # Clear this stage's own previous outputs first so a re-run can never read
  # stale statistics (limited to 09's own result files).
  remove_if_exists(c(
    file.path(ctx$dirs$de, "de_status.csv"),
    file.path(ctx$dirs$de, "de_sample_audit.csv"),
    file.path(ctx$dirs$de, "pseudobulk_sample_metadata.csv"),
    file.path(ctx$dirs$de, "pseudobulk_raw_counts.rds"),
    file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv"),
    file.path(ctx$dirs$source, "pseudobulk_DE_source_data.csv"),
    file.path(ctx$dirs$source, "pseudobulk_DE_plot_source_data.csv")
  ))
  if (!as_flag(cfg$analysis$run_pseudobulk_de, TRUE)) {
    write_csv_safe(status_table("NOT_RUN", "disabled"), file.path(ctx$dirs$de, "de_status.csv"))
    return(invisible())
  }
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    write_csv_safe(status_table("NOT_RUN", "edgeR unavailable"), file.path(ctx$dirs$de, "de_status.csv"))
    append_issue(ctx, "09", "WARNING", "edgeR unavailable")
    return(invisible())
  }
  audit_path <- file.path(ctx$dirs$input, "count_layer_audit.csv")
  if (file.exists(audit_path) && !isTRUE(read_csv_safe(audit_path)$integer_like[1])) {
    write_csv_safe(status_table("NOT_EVALUABLE", "count layer is not integer-like"), file.path(ctx$dirs$de, "de_status.csv"))
    return(invisible())
  }
  obj <- readRDS(file.path(ctx$dirs$objects, "06_annotated.rds"))
  obj <- join_layers_safe(obj, "RNA")
  md <- obj[[]]
  allowed <- unlist(cfg$comparisons$allowed_annotation_confidence %||% c("High", "Medium"))
  excluded <- unlist(cfg$comparisons$exclude_celltypes %||% "Unresolved")
  keep_cells <- md$annotation_confidence %in% allowed & !md$cell_type_l1 %in% excluded
  if (sum(keep_cells) < 50) {
    write_csv_safe(status_table("NOT_EVALUABLE", "fewer than 50 confidently annotated cells"), file.path(ctx$dirs$de, "de_status.csv"))
    return(invisible())
  }
  obj <- subset(obj, cells = colnames(obj)[keep_cells])
  md <- obj[[]]
  counts <- get_layer_safe(obj, "RNA", "counts")
  # Align count columns to metadata rows and reject invalid raw counts BEFORE
  # aggregation; checking only the aggregated matrix is not sufficient.
  if (ncol(counts) != nrow(md)) {
    msg <- sprintf("count columns (%d) do not match metadata rows (%d)", ncol(counts), nrow(md))
    write_csv_safe(status_table("NOT_EVALUABLE", msg), file.path(ctx$dirs$de, "de_status.csv"))
    append_issue(ctx, "09", "FAIL", msg)
    return(invisible())
  }
  counts <- tryCatch(align_counts_to_meta(counts, rownames(md)), error = function(e) e)
  if (inherits(counts, "error")) {
    msg <- paste("count alignment failed:", conditionMessage(counts))
    write_csv_safe(status_table("NOT_EVALUABLE", msg), file.path(ctx$dirs$de, "de_status.csv"))
    append_issue(ctx, "09", "FAIL", msg)
    return(invisible())
  }
  cv0 <- validate_count_matrix(counts)
  if (!isTRUE(cv0$ok)) {
    msg <- paste("invalid raw count layer:", cv0$reason)
    write_csv_safe(status_table("NOT_EVALUABLE", msg), file.path(ctx$dirs$de, "de_status.csv"))
    append_issue(ctx, "09", "FAIL", msg)
    return(invisible())
  }
  design_fields <- c("sample_id", "patient_id", "condition", "batch", "tissue")
  design_per_sample <- unique(md[, design_fields, drop = FALSE])
  if (anyDuplicated(design_per_sample$sample_id))
    stop("Contradictory sample-level metadata: multiple rows per sample_id")
  if (any(grepl("|||", md$sample_id, fixed = TRUE)) || any(grepl("|||", md$cell_type_l1, fixed = TRUE)))
    stop("Ambiguous pseudobulk identifier: sample or cell type contains the reserved delimiter")
  key <- paste(md$sample_id, md$cell_type_l1, sep = "|||")
  lev <- unique(key)
  mm <- Matrix::sparse.model.matrix(~ 0 + factor(key, levels = lev))
  colnames(mm) <- lev
  pb <- counts %*% mm
  # Reject non-integer / invalid pseudobulk counts; sparsity is preserved.
  cv <- validate_count_matrix(pb)
  if (!isTRUE(cv$ok)) {
    write_csv_safe(status_table("NOT_EVALUABLE", paste("invalid pseudobulk counts:", cv$reason)), file.path(ctx$dirs$de, "de_status.csv"))
    append_issue(ctx, "09", "FAIL", paste("invalid pseudobulk counts:", cv$reason))
    return(invisible())
  }
  if (!isTRUE(cv$sparse)) append_issue(ctx, "09", "WARNING", "pseudobulk count matrix is not sparse")
  meta <- do.call(rbind, lapply(lev, function(k) {
    idx <- which(key == k)
    data.frame(pb_id = k, sample_id = md$sample_id[idx[1]], cell_type = md$cell_type_l1[idx[1]],
               patient_id = md$patient_id[idx[1]], condition = md$condition[idx[1]],
               batch = md$batch[idx[1]], tissue = md$tissue[idx[1]], cell_count = length(idx),
               stringsAsFactors = FALSE)
  }))
  rownames(meta) <- meta$pb_id
  colnames(pb) <- lev
  write_csv_safe(meta, file.path(ctx$dirs$de, "pseudobulk_sample_metadata.csv"))
  saveRDS(pb, file.path(ctx$dirs$de, "pseudobulk_raw_counts.rds"), compress = FALSE)
  ref <- cfg$comparisons$reference; tar <- cfg$comparisons$target
  if (identical(as.character(ref), as.character(tar))) stop("comparisons$reference and comparisons$target must be distinct")
  mincells <- cfg$comparisons$minimum_cells_per_pseudobulk %||% 20
  minrep <- cfg$comparisons$minimum_replicates_per_condition %||% 3
  paired_cfg <- as_flag(cfg$metadata$paired, FALSE)
  covs_cfg <- unlist(cfg$comparisons$covariates %||% list())
  if (is.null(covs_cfg)) covs_cfg <- character()
  # The donor effect already participates in every paired design.
  if (paired_cfg) covs_cfg <- setdiff(covs_cfg, "patient_id")
  outs <- list(); stat <- list(); audits <- list()
  for (tp in unique(meta$cell_type)) {
    m0 <- meta[meta$cell_type == tp, , drop = FALSE]
    in_scope <- m0$condition %in% c(ref, tar)
    # Unknown or entirely missing configured covariates make the cell type
    # NOT_EVALUABLE: unadjusted P values must never be generated.
    cov_problem <- character()
    # Only the sample-level covariates carried by import can enter this model.
    # In particular, refactoring "condition" can silently reverse the contrast.
    supported_covs <- c("batch", "tissue")
    unknown_covs <- setdiff(covs_cfg, supported_covs)
    if (length(unknown_covs))
      cov_problem <- c(cov_problem, paste("unknown covariate(s) for this model (supported: batch, tissue):", paste(unknown_covs, collapse = ", ")))
    na_covs <- character(); usable_covs <- character()
    for (cc in intersect(covs_cfg, supported_covs)) {
      v <- m0[[cc]][in_scope]
      miss <- is.na(v) | (is.character(v) & !nzchar(trimws(as.character(v))))
      if (length(v) > 0L && all(miss)) {
        cov_problem <- c(cov_problem, paste("covariate", cc, "is entirely missing for the compared samples"))
      } else if (length(v) > 0L) {
        usable_covs <- c(usable_covs, cc)
        if (any(miss)) na_covs <- c(na_covs, cc)
      }
    }
    # Shared design validation (paired rules / unpaired interception / audit);
    # rows below minimum_cells_per_pseudobulk are excluded with a recorded reason.
    vd <- validate_design(m0, ref, tar, paired = paired_cfg, min_rep = minrep,
                          na_columns = na_covs, min_cells = mincells, cells_col = "cell_count")
    a <- vd$audit
    if (nrow(a)) {
      a$cell_type <- tp
      a$pb_id <- m0$pb_id[match(a$sample_id, m0$sample_id)]
      audits[[length(audits) + 1L]] <- a[, c("cell_type", "pb_id", "sample_id", "patient_id", "condition", "included", "reason")]
    }
    stat_row <- function(status, reason) {
      data.frame(cell_type = tp, status = status, reason = reason,
                 n_reference = vd$n_reference, n_target = vd$n_target,
                 n_pairs = vd$n_pairs, unit = vd$unit, stringsAsFactors = FALSE)
    }
    if (length(cov_problem)) {
      for (msg in cov_problem) append_issue(ctx, "09", "WARNING", msg, tp)
      stat[[tp]] <- stat_row("NOT_EVALUABLE", paste(c(cov_problem, vd$reason), collapse = " | "))
      next
    }
    if (vd$status == "NOT_EVALUABLE") { stat[[tp]] <- stat_row("NOT_EVALUABLE", vd$reason); next }
    if (vd$status == "DESCRIPTIVE") { stat[[tp]] <- stat_row("NOT_EVALUABLE", vd$reason); next }
    m <- vd$data
    notes <- character()
    # Single-level covariates cannot be estimated; drop them loudly.
    covs <- character()
    for (cc in usable_covs) {
      v <- m[[cc]]
      if (length(unique(v[!is.na(v)])) < 2L) {
        msg <- paste("covariate", cc, "has a single level among included samples; dropped from the design (recorded)")
        append_issue(ctx, "09", "WARNING", msg, tp)
        notes <- c(notes, msg)
      } else covs <- c(covs, cc)
    }
    nr <- vd$n_reference; nt <- vd$n_target
    ans <- try({
      cond <- relevel(factor(m$condition), ref = ref)
      df <- data.frame(condition = cond, row.names = m$pb_id)
      if (isTRUE(vd$paired_effective)) df$patient_id <- factor(m$patient_id)
      for (cc in covs) df[[cc]] <- if (is.numeric(m[[cc]])) m[[cc]] else factor(m[[cc]])
      terms <- c(if (isTRUE(vd$paired_effective)) "patient_id", "condition", covs)
      form <- as.formula(paste("~", paste(unique(terms), collapse = " + ")))
      # Guards: no silent NA row dropping, no confounding rank deficiency,
      # sufficient residual degrees of freedom.
      dc <- build_design_checked(df, form, min_resid_df = 1L)
      design <- dc$design
      # Count columns are aligned to metadata by explicit id match.
      sub_counts <- align_counts_to_meta(pb, m$pb_id)
      if (!identical(rownames(design), colnames(sub_counts)))
        stop("design rows and count columns are misaligned")
      y <- edgeR::DGEList(counts = sub_counts)
      keep <- edgeR::filterByExpr(y, design = design)
      if (sum(keep) < 50) stop("fewer than 50 expressed genes after filtering")
      y <- y[keep, , keep.lib.sizes = FALSE]
      y <- edgeR::calcNormFactors(y)
      y <- edgeR::estimateDisp(y, design)
      fit <- edgeR::glmQLFit(y, design, robust = TRUE)
      coefn <- grep("^condition", colnames(design), value = TRUE)
      if (length(coefn) != 1) stop("condition coefficient ambiguous")
      qlf <- edgeR::glmQLFTest(fit, coef = match(coefn, colnames(design)))
      tt <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table
      list(table = tt, formula = form, resid_df = dc$resid_df)
    }, silent = TRUE)
    if (inherits(ans, "try-error")) {
      stat[[tp]] <- stat_row("NOT_EVALUABLE", paste(c(as.character(ans), notes), collapse = " | "))
      next
    }
    tt <- ans$table
    tt$gene <- rownames(tt); tt$cell_type <- tp; tt$contrast <- paste(tar, "vs", ref)
    # Actual included n after design filtering (old field names retained).
    tt$n_reference <- nr; tt$n_target <- nt
    outs[[tp]] <- tt
    stat[[tp]] <- stat_row("EVALUABLE", paste(c(paste("design", deparse(ans$formula)),
                                                sprintf("residual df=%d", ans$resid_df), notes), collapse = " | "))
  }
  write_csv_safe(do.call(rbind, stat), file.path(ctx$dirs$de, "de_status.csv"))
  if (length(audits)) write_csv_safe(do.call(rbind, audits), file.path(ctx$dirs$de, "de_sample_audit.csv"))
  if (!length(outs)) {
    append_issue(ctx, "09", "WARNING", "No cell type had sufficient pseudobulk replication")
    return(invisible())
  }
  all <- do.call(rbind, outs)
  write_csv_safe(all, file.path(ctx$dirs$de, "pseudobulk_edgeR_all_results.csv"))
  write_csv_safe(all, file.path(ctx$dirs$source, "pseudobulk_DE_source_data.csv"))
  all$neglog10FDR <- -log10(pmax(all$FDR, 1e-300))
  all$display <- all$FDR < (cfg$comparisons$fdr_threshold %||% .05) & abs(all$logFC) >= (cfg$comparisons$logfc_display_threshold %||% .5)
  write_csv_safe(all, file.path(ctx$dirs$source, "pseudobulk_DE_plot_source_data.csv"))
  # Publication volcano figures are generated centrally in stage 11, one per cell type.
}

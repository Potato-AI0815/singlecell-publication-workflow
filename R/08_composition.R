stage_main <- function(ctx) {
  cfg <- ctx$cfg
  # Clear this stage's own previous outputs first so a re-run can never read
  # stale statistics (limited to 08's own result files).
  remove_if_exists(c(
    file.path(ctx$dirs$composition, "composition_status.csv"),
    file.path(ctx$dirs$composition, "composition_statistics.csv"),
    file.path(ctx$dirs$composition, "composition_sample_audit.csv"),
    file.path(ctx$dirs$source, "sample_celltype_composition.csv")
  ))
  if (!as_flag(cfg$analysis$run_composition, TRUE)) {
    write_csv_safe(status_table("NOT_RUN", "disabled"), file.path(ctx$dirs$composition, "composition_status.csv"))
    return(invisible())
  }
  obj <- readRDS(file.path(ctx$dirs$objects, "06_annotated.rds"))
  ref <- cfg$comparisons$reference; tar <- cfg$comparisons$target
  if (identical(as.character(ref), as.character(tar))) stop("comparisons$reference and comparisons$target must be distinct")
  md <- obj[[]]
  obs <- as.data.frame(table(sample_id = md$sample_id, cell_type = md$cell_type_l1), stringsAsFactors = FALSE)
  names(obs)[3] <- "cell_count"
  grid <- expand.grid(sample_id = unique(md$sample_id), cell_type = unique(md$cell_type_l1), stringsAsFactors = FALSE)
  ct <- merge(grid, obs, by = c("sample_id", "cell_type"), all.x = TRUE)
  ct$cell_count[is.na(ct$cell_count)] <- 0
  totals <- aggregate(cell_count ~ sample_id, ct, sum); names(totals)[2] <- "sample_total"
  ct <- merge(ct, totals, by = "sample_id"); ct$percentage <- 100 * ct$cell_count / ct$sample_total
  cols <- c("sample_id", "patient_id", "condition", "batch", "tissue")
  sm0 <- unique(md[, cols, drop = FALSE])
  if (any(duplicated(sm0$sample_id))) stop("Contradictory sample-level metadata: multiple rows per sample_id")
  ct <- merge(ct, sm0, by = "sample_id", all.x = TRUE)
  write_csv_safe(ct, file.path(ctx$dirs$source, "sample_celltype_composition.csv"))
  if (!all(c(ref, tar) %in% unique(ct$condition))) {
    write_csv_safe(status_table("NOT_EVALUABLE", "configured conditions absent"), file.path(ctx$dirs$composition, "composition_status.csv"))
    return(invisible())
  }
  min_rep <- cfg$comparisons$minimum_replicates_per_condition %||% 3
  paired_cfg <- as_flag(cfg$metadata$paired, FALSE)
  stats <- list(); audits <- list()
  for (tp in unique(ct$cell_type)) {
    d <- ct[ct$cell_type == tp, , drop = FALSE]
    # Shared design validation: paired designs keep complete 1:1 pairs only and
    # are never downgraded; unpaired designs intercept same-patient repeats,
    # cross-condition patients and partial patient_id missingness.
    vd <- validate_design(d, ref, tar, paired = paired_cfg, min_rep = min_rep)
    a <- vd$audit
    if (nrow(a)) {
      a <- data.frame(cell_type = tp, a, stringsAsFactors = FALSE)
      audits[[length(audits) + 1L]] <- a[, c("cell_type", "sample_id", "patient_id", "condition", "included", "reason")]
    }
    inc <- vd$data
    effect <- NA_real_; p <- NA_real_; method <- "not evaluable"
    if (vd$status != "NOT_EVALUABLE" && nrow(inc)) {
      if (isTRUE(vd$paired_effective)) {
        r <- inc[inc$condition == ref, , drop = FALSE]
        tt <- inc[inc$condition == tar, , drop = FALSE]
        ord <- match(r$patient_id, tt$patient_id)
        if (any(is.na(ord))) stop("internal pair alignment error for cell type: ", tp)
        # Paired effect is the median of within-pair differences.
        effect <- median(tt$percentage[ord] - r$percentage)
        if (vd$status == "EVALUABLE") {
          p <- tryCatch(wilcox.test(tt$percentage[ord], r$percentage, paired = TRUE, exact = FALSE)$p.value, error = function(e) NA_real_)
          method <- "paired Wilcoxon"
        } else method <- "descriptive (paired)"
      } else {
        effect <- median(inc$percentage[inc$condition == tar]) - median(inc$percentage[inc$condition == ref])
        if (vd$status == "EVALUABLE") {
          p <- tryCatch(wilcox.test(percentage ~ condition, data = inc, exact = FALSE)$p.value, error = function(e) NA_real_)
          method <- "sample-level Wilcoxon"
        } else method <- "descriptive"
      }
    }
    # Old fields are retained; n_reference/n_target now report the actual
    # included samples after design filtering.
    stats[[tp]] <- data.frame(cell_type = tp, reference = ref, target = tar,
      n_reference = vd$n_reference, n_target = vd$n_target,
      effect_percentage_points = effect, p_value = p, method = method,
      status = vd$status, n_pairs = vd$n_pairs, unit = vd$unit, reason = vd$reason,
      stringsAsFactors = FALSE)
  }
  st <- do.call(rbind, stats)
  st$fdr <- p.adjust(st$p_value, "BH")
  write_csv_safe(st, file.path(ctx$dirs$composition, "composition_statistics.csv"))
  if (length(audits)) write_csv_safe(do.call(rbind, audits), file.path(ctx$dirs$composition, "composition_sample_audit.csv"))
  overall <- if (any(st$status == "EVALUABLE")) "EVALUABLE" else if (any(st$status == "DESCRIPTIVE")) "DESCRIPTIVE" else "NOT_EVALUABLE"
  write_csv_safe(status_table(overall, "per-cell-type design validation; see composition_statistics.csv and composition_sample_audit.csv", sum(st$status == "EVALUABLE")),
                 file.path(ctx$dirs$composition, "composition_status.csv"))
  # Publication composition figures are generated centrally in stage 11.
}

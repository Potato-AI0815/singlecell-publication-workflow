options(stringsAsFactors = FALSE, width = 180)

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L || (length(x) == 1L && is.na(x))) y else x

skill_script_path <- function() {
  x <- grep("^--file=", commandArgs(), value = TRUE)
  if (!length(x)) return(normalizePath(getwd(), winslash = "/", mustWork = TRUE))
  normalizePath(sub("^--file=", "", x[[1]]), winslash = "/", mustWork = TRUE)
}

now_stamp <- function() format(Sys.time(), "%Y%m%d_%H%M%S")
now_iso <- function() format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")

safe_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

read_yaml_strict <- function(path) {
  if (!requireNamespace("yaml", quietly = TRUE)) stop("Package 'yaml' is required.")
  if (!file.exists(path)) stop("Config not found: ", path)
  yaml::read_yaml(path)
}

as_flag <- function(x, default = FALSE) {
  if (is.null(x) || length(x) == 0L || is.na(x)) return(default)
  isTRUE(x) || identical(tolower(as.character(x)), "true")
}

write_yaml <- function(x, path) yaml::write_yaml(x, path)
write_csv_safe <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (requireNamespace("data.table", quietly = TRUE)) data.table::fwrite(as.data.frame(x), path, na = "NA") else utils::write.csv(x, path, row.names = FALSE, na = "NA")
}
read_csv_safe <- function(path) {
  # keepLeadingZeros preserves identifiers such as "01" vs "1" instead of
  # merging them into one integer when reading CSVs back.
  if (requireNamespace("data.table", quietly = TRUE)) data.table::fread(path, data.table = FALSE, keepLeadingZeros = TRUE) else utils::read.csv(path, check.names = FALSE)
}

append_issue <- function(ctx, stage, severity, message, evidence = NA_character_) {
  row <- data.frame(time = now_iso(), stage = stage, severity = severity, message = as.character(message), evidence = as.character(evidence), stringsAsFactors = FALSE)
  path <- file.path(ctx$dirs$audit, "issue_ledger.csv")
  old <- if (file.exists(path)) read_csv_safe(path) else row[0,]
  write_csv_safe(rbind(old, row), path)
  invisible(row)
}

log_msg <- function(...) cat(now_iso(), "|", paste(..., collapse = " "), "\n")

required_packages <- function() c("yaml","digest","data.table","Matrix","ggplot2","Seurat","SeuratObject","scales")
optional_packages <- function() c(
  "SingleCellExperiment","scDblFinder","SingleR","celldex","edgeR","limma","fgsea","msigdbr",
  "zellkonverter","sctransform","glmGamPoi","svglite","ragg","ggrepel","ggrastr","ggforce",
  "concaveman","dbscan","png","clustree","CellChat","slingshot","tradeSeq","BiocParallel",
  "GeneNMF","RcppML","NMF","hdWGCNA","WGCNA","UCell","copykat","infercna","spacexr","FNN",
  "oncoPredict","ComplexHeatmap","circlize","scTenifoldKnk","scTenifoldNet","igraph"
)

package_table <- function() {
  pkgs <- unique(c(required_packages(), optional_packages()))
  data.frame(package = pkgs, available = vapply(pkgs, requireNamespace, logical(1), quietly = TRUE), version = vapply(pkgs, function(p) if (requireNamespace(p, quietly=TRUE)) as.character(utils::packageVersion(p)) else NA_character_, character(1)), stringsAsFactors = FALSE)
}

sha256_file <- function(path, max_gb = Inf) {
  size <- file.info(path)$size
  if (is.na(size) || size > max_gb * 1024^3) return(NA_character_)
  if (!requireNamespace("digest", quietly = TRUE)) return(NA_character_)
  digest::digest(file = path, algo = "sha256", serialize = FALSE)
}

inventory_path <- function(path, hash = TRUE, max_gb = 20) {
  paths <- if (dir.exists(path)) list.files(path, recursive = TRUE, full.names = TRUE, all.files = TRUE, no.. = TRUE) else path
  paths <- paths[file.exists(paths) & !dir.exists(paths)]
  if (!length(paths)) return(data.frame())
  info <- file.info(paths)
  data.frame(path = normalizePath(paths, winslash = "/", mustWork = TRUE), bytes = info$size, modified = format(info$mtime, "%Y-%m-%d %H:%M:%S %Z"), sha256 = if (hash) vapply(paths, sha256_file, character(1), max_gb=max_gb) else NA_character_, stringsAsFactors = FALSE)
}

# A completed stage can only be reused for the same cohort and model.
# Store a digest rather than a second copy of sample identifiers.
analysis_design_id <- function(cfg) {
  ids <- cfg$input$include_sample_ids
  if (!is.null(ids) && length(ids) && (!is.character(ids) || anyNA(ids) ||
      any(!nzchar(ids)) || any(ids != trimws(ids)) || anyDuplicated(ids)))
    stop("Invalid input.include_sample_ids. Use unique quoted IDs without whitespace padding.")
  if (!is.null(cfg$metadata$paired) && (!is.logical(cfg$metadata$paired) ||
      length(cfg$metadata$paired) != 1L || is.na(cfg$metadata$paired)))
    stop("metadata.paired must be a boolean")
  for (key in c("minimum_replicates_per_condition", "minimum_cells_per_pseudobulk")) {
    v <- cfg$comparisons[[key]]
    if (!is.null(v) && (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v != floor(v)))
      stop(key, " must be a positive integer")
  }
  input <- cfg$input
  input$include_sample_ids <- if (length(ids)) sort(ids, method = "radix") else NULL
  paths <- c(input$metadata_path, input$sample_metadata_path)
  metadata_hash <- vapply(paths, sha256_file, character(1))
  digest::digest(list(project = cfg$project_name, input = input, metadata = cfg$metadata,
                      metadata_hash = metadata_hash, comparisons = cfg$comparisons), algo = "sha256")
}

check_cached_design <- function(root, design_id) {
  file <- file.path(root, "00_input_audit", "analysis_design.sha256")
  if (!file.exists(file) || !identical(readLines(file, warn = FALSE), design_id))
    stop("Cached cohort or design differs or predates design checks. Use a new run_id for a full run.")
}

init_context <- function(config_path, skill_root, mode_override = NULL) {
  cfg <- read_yaml_strict(config_path)
  if (!is.null(mode_override) && nzchar(mode_override)) cfg$analysis$mode <- mode_override
  project_root <- normalizePath(cfg$project_root, winslash = "/", mustWork = FALSE)
  dir.create(project_root, recursive = TRUE, showWarnings = FALSE)
  project_root <- normalizePath(project_root, winslash = "/", mustWork = TRUE)
  mode <- cfg$analysis$mode %||% "full"
  output_base <- cfg$output$root %||% "auto"
  if (identical(output_base, "auto")) output_base <- file.path(project_root, "single_cell_results")
  output_base <- safe_dir(output_base)
  design_id <- analysis_design_id(cfg)
  latest_pointer <- file.path(output_base, "LATEST_RUN.txt")
  existing_root <- cfg$output$existing_result_root %||% NULL
  if (identical(mode, "figures_only")) {
    if (is.null(existing_root) || !dir.exists(existing_root))
      stop("output.existing_result_root is required for mode figures_only")
    check_cached_design(existing_root, design_id)
  }
  if (identical(mode, "resume") && file.exists(latest_pointer)) {
    result_root <- trimws(readLines(latest_pointer, warn = FALSE)[1])
    if (!dir.exists(result_root)) stop("LATEST_RUN points to missing directory: ", result_root)
    result_root <- normalizePath(result_root, winslash = "/", mustWork = TRUE)
    check_cached_design(result_root, design_id)
  } else {
    run_id <- cfg$run_id %||% "auto"
    if (identical(run_id, "auto")) run_id <- now_stamp()
    result_root <- safe_dir(file.path(output_base, paste0(cfg$project_name %||% "scRNA", "_", run_id)))
    if (length(list.files(result_root, all.files = TRUE, no.. = TRUE)))
      stop("Result directory already contains files. Use a new run_id or resume the same design.")
    writeLines(result_root, latest_pointer)
  }
  keys <- c("input","objects","qc","cluster","annotation","markers","composition","de","pathways","main","extended","source","text","logs","qa","audit","manifests","plot_rds","advanced")
  # The issue ledger is an audit artifact stored with the run logs; retain the
  # documented numbered output contract while exposing a semantic audit alias.
  vals <- c("00_input_audit","01_objects","02_qc","03_reduction_clustering","04_annotation","05_markers","06_composition","07_differential_expression","08_pathways","09_main_figures","10_extended_figures","11_source_data","12_methods_legends","13_logs","14_qa","13_logs","15_manifests","16_plot_rds","17_advanced_modules")
  dirs <- setNames(lapply(file.path(result_root, vals), safe_dir), keys)
  target_root <- if(!is.null(existing_root) && dir.exists(existing_root)) normalizePath(existing_root,winslash="/",mustWork=TRUE) else NULL
  if(mode%in%c("audit","figures_only") && is.null(target_root)) stop("output.existing_result_root is required for mode ",mode)
  ctx <- list(cfg=cfg, config_path=normalizePath(config_path,winslash="/",mustWork=TRUE), skill_root=normalizePath(skill_root,winslash="/",mustWork=TRUE), project_root=project_root, result_root=result_root, target_result_root=target_root, dirs=dirs)
  writeLines(design_id, file.path(dirs$input, "analysis_design.sha256"))
  write_yaml(cfg, file.path(dirs$input, "config_resolved.yml"))
  manifest <- list(project_name=cfg$project_name, mode=mode, start_time=now_iso(), config_path=ctx$config_path, skill_root=ctx$skill_root, result_root=result_root)
  write_yaml(manifest, file.path(dirs$input, "run_manifest.yml"))
  if (!file.exists(file.path(dirs$audit,"issue_ledger.csv"))) write_csv_safe(data.frame(time=character(),stage=character(),severity=character(),message=character(),evidence=character()), file.path(dirs$audit,"issue_ledger.csv"))
  accepted <- cfg$input$accepted_object_path %||% NULL
  if (!is.null(accepted) && file.exists(accepted) && mode %in% c("reannotate","figures_only")) {
    target <- file.path(dirs$objects, if (mode=="reannotate") "05_clustered.rds" else "06_annotated.rds")
    if (!file.exists(target)) file.copy(accepted,target,overwrite=FALSE)
  }
  if(mode=="figures_only" && !is.null(target_root)) {
    copies <- list(
      c(file.path(target_root,"01_objects","06_annotated.rds"),file.path(dirs$objects,"06_annotated.rds")),
      c(file.path(target_root,"04_annotation","annotation_evidence.csv"),file.path(dirs$annotation,"annotation_evidence.csv")),
      c(file.path(target_root,"11_source_data","sample_celltype_composition.csv"),file.path(dirs$source,"sample_celltype_composition.csv")),
      c(file.path(target_root,"07_differential_expression","pseudobulk_edgeR_all_results.csv"),file.path(dirs$de,"pseudobulk_edgeR_all_results.csv")),
      c(file.path(target_root,"08_pathways","fgsea_all_results.csv"),file.path(dirs$pathways,"fgsea_all_results.csv"))
    )
    for(z in copies) if(file.exists(z[1])&&!file.exists(z[2])) file.copy(z[1],z[2],overwrite=FALSE)
    src_adv <- file.path(target_root,"17_advanced_modules")
    if (dir.exists(src_adv)) {
      files <- list.files(src_adv, recursive=TRUE, full.names=TRUE, all.files=TRUE, no..=TRUE)
      files <- files[file.exists(files) & !dir.exists(files)]
      for (f in files) {
        rel <- substring(normalizePath(f,winslash="/",mustWork=TRUE), nchar(normalizePath(src_adv,winslash="/",mustWork=TRUE))+2L)
        dest <- file.path(dirs$advanced, rel); dir.create(dirname(dest), recursive=TRUE, showWarnings=FALSE)
        if (!file.exists(dest)) file.copy(f,dest,overwrite=FALSE)
      }
    }
  }
  ctx
}

stage_done <- function(ctx, id) file.exists(file.path(ctx$dirs$logs, paste0(id, ".done")))

run_stage <- function(ctx, id, script) {
  force <- as_flag(ctx$cfg$analysis$force, FALSE)
  if (stage_done(ctx,id) && !force) { log_msg("SKIP", id, "already complete"); return(invisible(TRUE)) }
  path <- file.path(ctx$skill_root, "R", script)
  if (!file.exists(path)) stop("Missing stage script: ", path)
  log_path <- file.path(ctx$dirs$logs, paste0(id, "_", sub("\\.R$","",script), ".log"))
  con <- file(log_path, open="wt")
  sink(con, split=TRUE); sink(con, type="message")
  ok <- FALSE
  on.exit({sink(type="message"); sink(); close(con)}, add=TRUE)
  log_msg("START", id, script)
  tryCatch({
    env <- new.env(parent=globalenv())
    sys.source(path, envir=env)
    if (!exists("stage_main", envir=env, inherits=FALSE)) stop("stage_main(ctx) missing in ", script)
    withCallingHandlers(env$stage_main(ctx), warning = function(w) {
      # Record details in this stage's log without suppressing the R warning.
      message("[R warning] ", conditionMessage(w))
    })
    ok <- TRUE
  }, error=function(e){
    append_issue(ctx,id,"FAIL",conditionMessage(e),script)
    cat("ERROR:",conditionMessage(e),"\n")
  })
  if (ok) {
    writeLines(paste("completed",now_iso()), file.path(ctx$dirs$logs,paste0(id,".done")))
    log_msg("PASS",id,script)
  } else stop("Stage failed: ",id," ",script,". See ",log_path)
  invisible(ok)
}

resolve_alias <- function(nms, configured, aliases) {
  if (!is.null(configured) && !identical(configured,"auto")) return(if (configured %in% nms) configured else NA_character_)
  low <- tolower(nms)
  for (a in aliases) {
    hit <- nms[low==tolower(a)]
    if (length(hit)==1L) return(hit)
    if (length(hit)>1L) stop("Ambiguous duplicated metadata name for alias: ",a)
  }
  NA_character_
}

standardize_metadata <- function(obj, cfg) {
  md <- obj[[]]
  aliases <- list(sample=c("sample_id","sample","orig.ident","library","library_id","dataset","specimen"), patient=c("patient_id","patient","donor","donor_id","subject","case_id","individual"), condition=c("condition","group","status","treatment","response","disease"), batch=c("batch","run","lane","chemistry","library_batch","seq_batch"), tissue=c("tissue","site","organ","compartment"))
  mapping <- c(sample_id=resolve_alias(names(md),cfg$metadata$sample_column,aliases$sample), patient_id=resolve_alias(names(md),cfg$metadata$patient_column,aliases$patient), condition=resolve_alias(names(md),cfg$metadata$condition_column,aliases$condition), batch=resolve_alias(names(md),cfg$metadata$batch_column,aliases$batch), tissue=resolve_alias(names(md),cfg$metadata$tissue_column,aliases$tissue))
  for (target in names(mapping)) {
    src <- mapping[[target]]
    obj[[target]] <- if (!is.na(src)) as.character(md[[src]]) else if (target=="sample_id") "sample1" else NA_character_
  }
  obj$cell_id <- colnames(obj)
  obj$species <- cfg$input$species %||% NA_character_
  obj$input_source <- cfg$input$path
  for (nm in c("qc_pass","doublet_class","cluster_raw","cell_type_l1","cell_type_l2","annotation_confidence","annotation_reason","analysis_inclusion")) if (!nm %in% colnames(obj[[]])) obj[[nm]] <- NA
  attr(obj,"metadata_mapping") <- mapping
  obj
}

get_layer_safe <- function(obj, assay="RNA", layer="counts") {
  if (!assay %in% names(obj@assays)) stop("Assay missing: ",assay)
  layers <- SeuratObject::Layers(obj[[assay]])
  exact <- layers[layers==layer]
  if (length(exact)==1L) return(SeuratObject::LayerData(obj,assay=assay,layer=exact))
  hits <- layers[startsWith(layers,paste0(layer,"."))]
  if (length(hits)>1L) {
    tmp <- SeuratObject::JoinLayers(obj,assay=assay)
    return(SeuratObject::LayerData(tmp,assay=assay,layer=layer))
  }
  if (length(hits)==1L) return(SeuratObject::LayerData(obj,assay=assay,layer=hits))
  stop("Layer missing: ",assay,"/",layer)
}

join_layers_safe <- function(obj, assay="RNA") {
  if (!assay %in% names(obj@assays)) return(obj)
  ly <- SeuratObject::Layers(obj[[assay]])
  if (sum(startsWith(ly,"counts."))>1L || sum(startsWith(ly,"data."))>1L) obj <- SeuratObject::JoinLayers(obj,assay=assay)
  obj
}

choose_font <- function(requested="Arial") {
  if (requireNamespace("systemfonts",quietly=TRUE)) {
    fam <- unique(systemfonts::system_fonts()$family)
    if (requested %in% fam) return(requested)
    for (x in c("Arial","Liberation Sans","DejaVu Sans","sans")) if (x %in% fam || x=="sans") return(x)
  }
  "sans"
}

pub_theme <- function(ctx, base_size=NULL) {
  cfg <- ctx$cfg$figures
  fam <- choose_font(cfg$font_family %||% "Arial")
  bs <- base_size %||% cfg$base_size_pt %||% 10
  ggplot2::theme_classic(base_size=bs, base_family=fam) + ggplot2::theme(panel.grid=ggplot2::element_blank(), plot.background=ggplot2::element_rect(fill="white",colour=NA), panel.background=ggplot2::element_rect(fill="white",colour=NA), axis.text=ggplot2::element_text(size=max(8,bs-2)), strip.background=ggplot2::element_rect(fill="white",colour="#222222",linewidth=.3), strip.text=ggplot2::element_text(face="bold",size=max(8,bs-1)), legend.title=ggplot2::element_text(face="bold",size=max(8,bs-1)), legend.text=ggplot2::element_text(size=max(8,bs-2)), plot.title=ggplot2::element_text(face="bold",size=bs+2,hjust=0), plot.tag=ggplot2::element_text(face="bold",size=cfg$panel_tag_pt %||% 16), plot.margin=ggplot2::margin(4,5,4,5))
}

categorical_palette <- function(n) {
  base <- c("#4C78A8","#F58518","#54A24B","#E45756","#72B7B2","#B279A2","#FF9DA6","#9D755D","#BAB0AC","#2F4B7C","#A05195","#D45087","#F95D6A","#FF7C43","#FFA600","#1B9E77","#D95F02","#7570B3","#E7298A","#66A61E")
  if (n<=length(base)) base[seq_len(n)] else grDevices::hcl.colors(n,"Dark 3")
}

# export_plot_set is defined only in R/lib/figure_engine.R so every figure follows the V4 sidecar and QA contract.

save_session <- function(ctx) {
  capture.output(sessionInfo(), file=file.path(ctx$dirs$manifests,"sessionInfo.txt"))
  write_csv_safe(package_table(),file.path(ctx$dirs$manifests,"package_versions.csv"))
}

score_program <- function(mat, positive, negative=character()) {
  pos <- intersect(positive,rownames(mat)); neg <- intersect(negative,rownames(mat))
  if (!length(pos)) return(rep(NA_real_,ncol(mat)))
  ps <- Matrix::colMeans(mat[pos,,drop=FALSE])
  ns <- if(length(neg)) Matrix::colMeans(mat[neg,,drop=FALSE]) else 0
  as.numeric(ps - 0.25*ns)
}

split_genes <- function(x) {
  if (is.na(x) || !nzchar(x)) character() else unique(trimws(unlist(strsplit(x,"[;,|]"))))
}

status_table <- function(status, reason, n=NA_integer_) data.frame(status=status,reason=reason,n=n,stringsAsFactors=FALSE)

# ---------------------------------------------------------------------------
# Shared design guards for stages 08 (composition) and 09 (pseudobulk DE).
# All guards operate on one row per biological sample within a single cell
# type and return per-sample inclusion audits so no sample is ever dropped
# silently. Inference statuses: EVALUABLE (thresholds met), DESCRIPTIVE
# (valid data below the inference threshold), NOT_EVALUABLE (structurally
# invalid; never downgraded to a different design).
# ---------------------------------------------------------------------------

# Delete only the listed files (used by 08/09 to clear their own previous
# outputs so a re-run can never read stale statistics).
remove_if_exists <- function(paths) {
  existing <- paths[file.exists(paths)]
  if (any(dir.exists(existing))) stop("Refusing to replace an output directory")
  if (length(existing) && !all(file.remove(existing)))
    stop("Could not retire a previous stage output. Use a new run directory.")
  invisible(TRUE)
}

# Validate the sample-level design of one cell type against the configured
# comparison. df must contain sample_col, condition_col and (optionally)
# patient_col; na_columns lists additional columns that must be non-missing
# for a row to enter the model (e.g. covariates); min_cells/cells_col exclude
# rows below a per-pseudobulk cell-count minimum with a recorded reason.
# Rows with missing/blank sample_id are never admitted. min_rep must be a
# single positive whole number.
#
# paired=TRUE: patient_id must be valid; only complete 1:1 pairs are kept;
#   duplicated patient x condition excludes every row of that patient (no
#   arbitrary pickup, no pseudo-replication); unmatched patients are
#   explicitly excluded; a paired design is never downgraded to unpaired.
# paired=FALSE: when patient_id is provided, patient structure is judged on
#   every eligible row after technical filtering. A patient contributing more
#   than one row (repeated within a condition or spanning both conditions)
#   loses all of its rows, and partial patient_id missingness is intercepted;
#   when no patient information exists at all, sample_id is used as the
#   independent unit and this is recorded.
validate_design <- function(df, ref, tar, paired = FALSE, min_rep = 3,
                            sample_col = "sample_id", patient_col = "patient_id",
                            condition_col = "condition", na_columns = character(),
                            min_cells = NULL, cells_col = "cell_count") {
  ref <- as.character(ref); tar <- as.character(tar)
  if (length(ref) != 1L || length(tar) != 1L || is.na(ref) || is.na(tar) || !nzchar(ref) || !nzchar(tar))
    stop("reference and target conditions must be single non-missing values")
  if (identical(ref, tar)) stop("reference and target conditions must be distinct: ", ref)
  mr <- suppressWarnings(as.numeric(min_rep))
  if (length(mr) != 1L || is.na(mr) || !is.finite(mr) || mr <= 0 || mr != floor(mr))
    stop("min_rep must be a single positive whole number, got: ", paste(deparse(min_rep), collapse = ""))
  min_rep <- as.integer(mr)
  if (!is.null(min_cells)) {
    mc <- suppressWarnings(as.numeric(min_cells))
    if (length(mc) != 1L || is.na(mc) || !is.finite(mc) || mc < 0)
      stop("min_cells must be a single non-negative finite number, got: ", paste(deparse(min_cells), collapse = ""))
    min_cells <- mc
    if (!cells_col %in% names(df)) stop("cells_col not found in data: ", cells_col)
  }

  result <- function(status, reason, data, audit, n_reference, n_target, n_pairs, paired_effective, unit) {
    list(status = status, reason = reason, data = data, audit = audit,
         n_reference = as.integer(n_reference), n_target = as.integer(n_target),
         n_pairs = as.integer(n_pairs), paired_effective = isTRUE(paired_effective), unit = unit)
  }

  has_patient <- patient_col %in% names(df)
  pat <- if (has_patient) as.character(df[[patient_col]]) else rep(NA_character_, nrow(df))
  pat[is.na(pat) | !nzchar(trimws(pat))] <- NA_character_
  cond <- as.character(df[[condition_col]])
  samp <- as.character(df[[sample_col]])
  samp_missing <- is.na(samp) | !nzchar(trimws(samp))

  scope <- cond %in% c(ref, tar)
  n <- sum(scope)
  w <- df[scope, , drop = FALSE]
  audit <- data.frame(sample_id = samp[scope], patient_id = pat[scope], condition = cond[scope],
                      included = rep(FALSE, n), reason = rep(NA_character_, n), stringsAsFactors = FALSE)
  if (n == 0L)
    return(result("NOT_EVALUABLE", "no samples in the compared conditions", w, audit, 0L, 0L, 0L, FALSE, NA_character_))

  reason <- rep(NA_character_, n)
  sm <- samp_missing[scope]
  reason[sm] <- "excluded: missing or blank sample_id"
  dup_samp <- duplicated(audit$sample_id) | duplicated(audit$sample_id, fromLast = TRUE)
  reason[dup_samp & is.na(reason)] <- "excluded: duplicated sample_id within cell type (contradictory metadata)"
  if (!is.null(min_cells)) {
    cc <- suppressWarnings(as.numeric(w[[cells_col]]))
    below <- is.na(cc) | cc < min_cells
    reason[below & is.na(reason)] <- paste0("excluded: cell count below minimum per pseudobulk (minimum ", min_cells, ")")
  }
  miss_names <- rep("", n)
  for (cc in na_columns) {
    if (!cc %in% names(w)) next
    v <- w[[cc]]
    miss <- is.na(v) | (is.character(v) & !nzchar(trimws(v)))
    miss_names[miss] <- paste0(miss_names[miss], ifelse(nzchar(miss_names[miss]), ",", ""), cc)
  }
  hit <- nzchar(miss_names) & is.na(reason)
  reason[hit] <- paste0("excluded: missing value in required column(s): ", miss_names[hit])

  finish <- function(status, msg, keep, n_reference, n_target, n_pairs, paired_effective, unit) {
    audit$included <- keep
    audit$reason <- reason
    result(status, msg, w[keep, , drop = FALSE], audit, n_reference, n_target, n_pairs, paired_effective, unit)
  }

  if (isTRUE(paired)) {
    unit <- "patient_id"
    if (!has_patient || all(is.na(audit$patient_id))) {
      reason[is.na(reason)] <- "excluded: paired design requires valid patient_id; none available"
      return(finish("NOT_EVALUABLE",
                    "paired design requires valid patient_id; none available (downgrade to unpaired is not permitted)",
                    rep(FALSE, n), 0L, 0L, 0L, FALSE, unit))
    }
    miss_pat <- is.na(audit$patient_id)
    reason[miss_pat & is.na(reason)] <- "excluded: patient_id missing under paired design"
    cand <- is.na(reason)
    pair_patients <- character()
    for (p in unique(audit$patient_id[cand])) {
      rows <- which(cand & audit$patient_id == p)
      nref <- sum(audit$condition[rows] == ref)
      ntar <- sum(audit$condition[rows] == tar)
      if (nref == 1L && ntar == 1L) {
        pair_patients <- c(pair_patients, p)
      } else if (nref >= 1L && ntar >= 1L) {
        reason[rows] <- "excluded: duplicated patient x condition; arbitrary pickup forbidden (pseudo-replication guard)"
      } else {
        reason[rows] <- paste0("excluded: unmatched patient (only ", if (nref >= 1L) ref else tar, " present)")
      }
    }
    keep <- cand & audit$patient_id %in% pair_patients
    reason[keep] <- "included: complete 1:1 pair"
    n_pairs <- length(pair_patients)
    if (n_pairs == 0L)
      return(finish("NOT_EVALUABLE",
                    "no complete 1:1 pairs under paired design; downgrade to unpaired is not permitted",
                    keep, 0L, 0L, 0L, FALSE, unit))
    status <- if (n_pairs >= min_rep) "EVALUABLE" else "DESCRIPTIVE"
    msg <- sprintf("%d complete 1:1 pairs (minimum %d for inference)%s",
                   n_pairs, min_rep, if (status == "DESCRIPTIVE") "; descriptive only" else "")
    return(finish(status, msg, keep, n_pairs, n_pairs, n_pairs, TRUE, unit))
  }

  if (!has_patient || all(is.na(audit$patient_id))) {
    unit <- "sample_id"
    keep <- is.na(reason)
    reason[keep] <- "included: independent sample (no patient_id available; sample_id used as independent unit)"
    nref <- sum(keep & audit$condition == ref)
    ntar <- sum(keep & audit$condition == tar)
    if (nref == 0L || ntar == 0L)
      return(finish("NOT_EVALUABLE", "one compared group has no valid independent samples after design filtering",
                    keep, nref, ntar, 0L, FALSE, unit))
    status <- if (min(nref, ntar) >= min_rep) "EVALUABLE" else "DESCRIPTIVE"
    msg <- sprintf("independent units (sample_id; no patient_id available): %d %s vs %d %s (minimum %d per group)%s",
                   nref, ref, ntar, tar, min_rep, if (status == "DESCRIPTIVE") "; descriptive only" else "")
    return(finish(status, msg, keep, nref, ntar, 0L, FALSE, unit))
  }

  unit <- "patient_id"
  miss_pat <- is.na(audit$patient_id)
  if (any(miss_pat)) reason[miss_pat & is.na(reason)] <- "excluded: patient_id partially missing under unpaired design"
  # Count only technically eligible rows, just as in the paired branch.
  # Multiple eligible libraries from a donor must never be counted twice.
  tab <- is.na(reason)
  for (p in unique(audit$patient_id[tab])) {
    rows <- which(tab & audit$patient_id == p)
    if (length(rows) == 1L) next
    nref <- sum(audit$condition[rows] == ref)
    ntar <- sum(audit$condition[rows] == tar)
    parts <- character()
    if (nref > 1L || ntar > 1L) parts <- c(parts, "same patient repeated within condition (pseudo-replication risk)")
    if (nref >= 1L && ntar >= 1L) parts <- c(parts, "patient spans both conditions under unpaired design")
    fresh <- rows[is.na(reason[rows])]
    reason[fresh] <- paste0("excluded: ", paste(parts, collapse = "; "))
  }
  keep <- is.na(reason)
  reason[keep] <- "included: independent patient unit"
  nref <- sum(keep & audit$condition == ref)
  ntar <- sum(keep & audit$condition == tar)
  if (nref == 0L || ntar == 0L)
    return(finish("NOT_EVALUABLE", "one compared group has no valid independent samples after design filtering",
                  keep, nref, ntar, 0L, FALSE, unit))
  status <- if (min(nref, ntar) >= min_rep) "EVALUABLE" else "DESCRIPTIVE"
  msg <- sprintf("independent units (patient_id): %d %s vs %d %s (minimum %d per group)%s",
                 nref, ref, ntar, tar, min_rep, if (status == "DESCRIPTIVE") "; descriptive only" else "")
  finish(status, msg, keep, nref, ntar, 0L, FALSE, unit)
}

# Reject non-integer, negative or non-finite count values while preserving
# sparsity (only the non-zero slot is inspected for sparse matrices).
validate_count_matrix <- function(mat) {
  if (!is.matrix(mat) && !inherits(mat, "Matrix"))
    return(list(ok = FALSE, reason = "count matrix has unsupported class", sparse = FALSE))
  sparse <- inherits(mat, "sparseMatrix")
  if (sparse && !"x" %in% methods::slotNames(mat))
    return(list(ok = FALSE, reason = "sparse counts have no numeric values", sparse = TRUE))
  v <- if (sparse) mat@x else as.vector(mat)
  if (!is.numeric(v))
    return(list(ok = FALSE, reason = "count values must be numeric", sparse = sparse))
  if (!length(v)) return(list(ok = FALSE, reason = "count matrix is empty", sparse = sparse))
  if (any(!is.finite(v))) return(list(ok = FALSE, reason = "count matrix contains non-finite values", sparse = sparse))
  if (any(v < 0)) return(list(ok = FALSE, reason = "count matrix contains negative values", sparse = sparse))
  if (any(abs(v - round(v)) > 1e-6)) return(list(ok = FALSE, reason = "count matrix contains non-integer values", sparse = sparse))
  list(ok = TRUE, reason = NA_character_, sparse = sparse)
}

# Subset count columns by explicit id match so row/column order can never
# silently mismatch the metadata; stops on duplicated column names, duplicated
# or invalid requested ids, and ids with no count column.
align_counts_to_meta <- function(counts, ids) {
  ids <- as.character(ids)
  cn <- colnames(counts)
  if (is.null(cn)) stop("count matrix has no column names")
  if (any(duplicated(cn)))
    stop("count matrix has duplicated column names: ", paste(unique(cn[duplicated(cn)]), collapse = ", "))
  if (any(is.na(ids))) stop("requested ids contain missing values")
  if (any(!nzchar(ids))) stop("requested ids contain blank values")
  if (any(duplicated(ids)))
    stop("requested ids contain duplicates: ", paste(unique(ids[duplicated(ids)]), collapse = ", "))
  idx <- match(ids, cn)
  if (any(is.na(idx)))
    stop("count matrix columns missing for id(s): ", paste(ids[is.na(idx)], collapse = ", "))
  out <- counts[, idx, drop = FALSE]
  if (!identical(colnames(out), ids)) stop("count column alignment failed")
  out
}

# Build a model matrix with explicit guards: no silent row dropping from
# missing values, no rank deficiency (confounding), and a minimum residual
# degrees of freedom for dispersion estimation.
build_design_checked <- function(df, form, min_resid_df = 1L) {
  design <- model.matrix(form, df)
  if (nrow(design) != nrow(df))
    stop("model matrix dropped rows because of missing values; screen covariates before modelling")
  r <- qr(design)$rank
  if (r < ncol(design)) stop("design matrix is rank deficient; condition may be confounded")
  resid_df <- nrow(design) - r
  if (resid_df < min_resid_df)
    stop("insufficient residual degrees of freedom: ", resid_df, " < ", min_resid_df)
  list(design = design, resid_df = resid_df)
}

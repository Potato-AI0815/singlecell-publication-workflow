read_table_counts <- function(path) {
  x <- data.table::fread(path,data.table=FALSE,check.names=FALSE)
  if(ncol(x)<3 || nrow(x)<100) stop("Count table is too small or malformed")
  genes <- as.character(x[[1]]); x[[1]] <- NULL
  m <- as.matrix(x); storage.mode(m) <- "numeric"; rownames(m) <- make.unique(genes)
  if(any(m<0,na.rm=TRUE)) stop("Negative values detected")
  if(nrow(m)<100 || ncol(m)<20) stop("Matrix requires >=100 genes and >=20 cells")
  Matrix::Matrix(m,sparse=TRUE)
}

# Mirrors the role aliases inside standardize_metadata() (00_utils.R, not modified
# here). Used to preserve leading zeros in ID columns and to detect external
# metadata columns that claim the sample role.
metadata_role_aliases <- list(
  sample = c("sample_id", "sample", "orig.ident", "library", "library_id", "dataset", "specimen"),
  patient = c("patient_id", "patient", "donor", "donor_id", "subject", "case_id", "individual"),
  condition = c("condition", "group", "status", "treatment", "response", "disease"),
  batch = c("batch", "run", "lane", "chemistry", "library_batch", "seq_batch"),
  tissue = c("tissue", "site", "organ", "compartment")
)

metadata_id_columns <- function(cfg) {
  configured <- c(cfg$metadata$sample_column, cfg$metadata$patient_column, cfg$metadata$condition_column,
                  cfg$metadata$batch_column, cfg$metadata$tissue_column)
  configured <- configured[!is.na(configured) & nzchar(configured) & configured != "auto"]
  unique(c(unlist(metadata_role_aliases, use.names = FALSE), "cell_id", "barcode", configured))
}

read_metadata_table <- function(path, key_column = NULL, id_columns = NULL) {
  ext <- tolower(tools::file_ext(path))
  key_column <- if (length(key_column) == 0L) NULL else as.character(key_column[[1]])
  id_columns <- unique(c(key_column, id_columns))
  id_columns <- id_columns[!is.na(id_columns) & nzchar(id_columns)]
  read_once <- function(col_classes) {
    if (ext == "csv") {
      if (is.null(col_classes)) utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
      else utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = col_classes)
    } else {
      data.table::fread(path, data.table = FALSE, check.names = FALSE, colClasses = col_classes)
    }
  }
  df <- read_once(NULL)
  id_hits <- names(df)[tolower(names(df)) %in% tolower(id_columns)]
  force <- id_hits[!vapply(df[id_hits], is.character, logical(1))]
  if (length(force)) {
    # Default type conversion can silently drop leading zeros ("001" -> 1).
    # Re-read ID columns as character and keep the character values whenever the
    # default conversion changed them; lossless numeric columns keep their type.
    fixed <- read_once(setNames(rep("character", length(force)), force))
    for (nm in force) {
      if (!identical(as.character(df[[nm]]), as.character(fixed[[nm]]))) df[[nm]] <- fixed[[nm]]
    }
    if (any(grepl("^0[0-9]+$", unlist(df[id_hits], use.names = FALSE)))) {
      log_msg("metadata ID column(s) preserved as character (leading zeros): ", paste(id_hits, collapse = ","), " in ", basename(path))
    }
  }
  df
}

resolve_include_sample_ids <- function(cfg) {
  raw <- cfg$input$include_sample_ids
  if (is.null(raw) || length(raw) == 0L) return(NULL)
  if (!is.character(raw)) stop("input.include_sample_ids must be a list of quoted strings (for example [\"001\", \"002\"]); unquoted numeric or mixed-type IDs lose leading zeros and are ambiguous")
  if (any(is.na(raw))) stop("input.include_sample_ids contains missing (NA) IDs; quote every ID or omit the key entirely")
  if (any(!nzchar(raw))) stop("input.include_sample_ids contains empty IDs")
  ws <- raw != trimws(raw)
  if (any(ws)) stop("input.include_sample_ids contains IDs with leading/trailing whitespace: ", paste(raw[ws], collapse = ","))
  if (anyDuplicated(raw)) stop("input.include_sample_ids contains duplicated IDs: ", paste(unique(raw[duplicated(raw)]), collapse = ","))
  raw
}

sample_id_is_placeholder <- function(mapping, sample_id, cfg) {
  src <- mapping[["sample_id"]]
  configured <- cfg$metadata$sample_column
  explicitly <- !is.null(configured) && length(configured) == 1L && !is.na(configured) && nzchar(configured) && configured != "auto"
  if (explicitly && length(src) == 1L && !is.na(src) && identical(src, configured)) return(FALSE)
  if (length(src) == 0L || is.na(src)) return(TRUE)
  # An entirely missing/blank sample_id carries no real sample information, so it
  # is treated like a placeholder: an external sample column may resolve it, but
  # only under the all-barcodes rule enforced in merge_external_metadata().
  if (all(is.na(sample_id) | !nzchar(trimws(as.character(sample_id))))) return(TRUE)
  # A real sample column remains authoritative even in a single-sample file.
  !explicitly && identical(src, "orig.ident") && length(unique(sample_id)) <= 1L
}

# Merges one external metadata table into obj. sample_id handling is explicit:
# - if the table carries a sample-role column and the current sample_id is a
#   placeholder (unresolved fallback, auto orig.ident that is uniform, or entirely
#   missing), the external values are adopted only when every barcode receives a
#   valid ID; any gap stops instead of letting unmatched cells keep the placeholder
#   and silently form a fake sample;
# - if the current sample_id is non-placeholder, differing external values are
#   refused with an explicit error instead of a silent replacement;
# - the sample-role column is removed from the added metadata so AddMetaData
#   cannot overwrite sample_id with NA rows of unmatched cells, unless it is the
#   explicitly configured sample column, which is kept carrying the merged values
#   so the re-run of standardize_metadata() keeps resolving sample_id to it
#   instead of resetting the adopted IDs to the placeholder.
# patient_id/condition/batch/tissue are merged cell-wise from external alias or
# explicitly configured columns: external values are adopted only where the
# current standard field is missing, contradictory non-empty values stop with an
# explicit error, and external NA never overwrites a known value. Columns that
# are not the resolved source stay untouched as legitimate extra columns.
merge_external_metadata <- function(obj, add, cfg, source_label) {
  cur_id <- as.character(obj$sample_id)
  cur_placeholder <- sample_id_is_placeholder(attr(obj, "metadata_mapping"), cur_id, cfg)
  src <- resolve_alias(names(add), cfg$metadata$sample_column, metadata_role_aliases$sample)
  if (!is.na(src)) {
    new_id <- as.character(add[[src]])
    usable <- !is.na(new_id) & nzchar(trimws(new_id))
    if (cur_placeholder) {
      # A placeholder or missing sample_id may only be resolved from an external
      # sample column when EVERY barcode receives a valid ID. Partial adoption
      # would let unmatched cells keep the orig.ident placeholder and silently
      # form a fake sample, so any gap stops the import instead.
      if (any(!usable)) {
        stop("External metadata column '", src, "' (", source_label, ") must provide a valid sample ID for every cell because the current sample_id is a placeholder or missing; ",
             sum(!usable), " of ", length(usable), " cell(s) have a missing/blank sample ID. Unmatched barcodes must not silently become a new sample; complete the metadata table or fix the barcode key")
      }
      obj$sample_id <- new_id
      log_msg("sample_id adopted from external metadata column '", src, "' (", source_label, ") for all ", length(usable), " cells")
    } else if (any(usable) && !identical(new_id[usable], cur_id[usable])) {
      stop("External metadata column '", src, "' (", source_label, ") would replace the existing non-placeholder sample_id; refusing silent replacement")
    }
    merged_id <- as.character(obj$sample_id)
    configured <- cfg$metadata$sample_column
    explicit <- !is.null(configured) && length(configured) == 1L && !is.na(configured) && nzchar(configured) && configured != "auto"
    if (identical(src, "sample_id") || !explicit) {
      add <- add[, setdiff(names(add), src), drop = FALSE]
    } else {
      # Explicitly configured sample column living only in the external table:
      # keep it with the merged values so standardize_metadata() resolves
      # sample_id to it instead of resetting the adopted IDs.
      add[[src]] <- merged_id
    }
  }
  md_now <- obj[[]]
  for (target in c("patient_id", "condition", "batch", "tissue")) {
    role <- sub("_id$", "", target)
    configured <- cfg$metadata[[paste0(role, "_column")]]
    src <- resolve_alias(names(add), configured, metadata_role_aliases[[role]])
    if (is.na(src)) next
    new_val <- as.character(add[[src]])
    usable <- !is.na(new_val) & nzchar(new_val)
    cur_val <- if (target %in% names(md_now)) as.character(md_now[[target]]) else rep(NA_character_, nrow(add))
    known <- !is.na(cur_val) & nzchar(cur_val)
    conflict <- known & usable & cur_val != new_val
    if (any(conflict)) {
      stop("External metadata column '", src, "' (", source_label, ") contradicts the existing non-empty ", target,
           " for ", sum(conflict), " cell(s); refusing silent replacement")
    }
    adopt <- !known & usable
    merged <- cur_val
    if (any(adopt)) {
      merged[adopt] <- new_val[adopt]
      obj[[target]] <- merged
      log_msg(target, " adopted from external metadata column '", src, "' (", source_label, ") for ", sum(adopt), " of ", length(adopt), " cells")
    }
    explicit <- !is.null(configured) && length(configured) == 1L && !is.na(configured) && nzchar(configured) && configured != "auto"
    if (identical(src, target)) {
      # Merged cell-wise above; drop the raw column so AddMetaData cannot
      # overwrite the standard field with NA rows of unmatched cells.
      add <- add[, setdiff(names(add), src), drop = FALSE]
    } else if (explicit) {
      # Explicitly configured column living only in the external table: keep it
      # with the merged values so standardize_metadata() keeps resolving the
      # role to it instead of resetting the standard field to NA.
      add[[src]] <- merged
    }
  }
  if (ncol(add) > 0L) obj <- Seurat::AddMetaData(obj, add)
  obj <- standardize_metadata(obj, cfg)
  post_id <- as.character(obj$sample_id)
  if (!cur_placeholder && !identical(post_id, cur_id)) {
    stop("External metadata (", source_label, ") changed the standardized non-placeholder sample_id; refusing silent replacement")
  }
  obj
}

apply_cohort_selection <- function(obj, ctx, include_ids) {
  sample_ids <- as.character(obj$sample_id)
  if (any(is.na(sample_ids)) || any(!nzchar(sample_ids))) stop("Standardized sample_id contains missing or empty values; cannot apply input.include_sample_ids")
  counts <- table(sample_ids)
  if (is.null(include_ids)) {
    audit <- data.frame(
      sample_id = names(counts),
      n_cells = as.integer(counts),
      selected = TRUE,
      reason = "included: no input.include_sample_ids configured; all samples retained",
      stringsAsFactors = FALSE
    )
    write_csv_safe(audit, file.path(ctx$dirs$input, "cohort_selection_audit.csv"))
    log_msg("cohort selection: no input.include_sample_ids configured; all ", length(counts), " samples retained")
    return(obj)
  }
  missing_ids <- setdiff(include_ids, names(counts))
  if (length(missing_ids)) stop("input.include_sample_ids not present in object sample_id (no automatic substitution): ", paste(missing_ids, collapse = ","), "; available: ", paste(names(counts), collapse = ","))
  selected <- names(counts) %in% include_ids
  audit <- data.frame(
    sample_id = names(counts),
    n_cells = as.integer(counts),
    selected = selected,
    reason = ifelse(selected, "included: exact sample_id match in input.include_sample_ids", "excluded: sample_id not listed in input.include_sample_ids"),
    stringsAsFactors = FALSE
  )
  write_csv_safe(audit, file.path(ctx$dirs$input, "cohort_selection_audit.csv"))
  log_msg("cohort selection:", sum(selected), "of", length(selected), "samples retained,", sum(audit$n_cells[selected]), "of", sum(audit$n_cells), "cells")
  if (all(selected)) return(obj)
  keep <- colnames(obj)[sample_ids %in% include_ids]
  mapping <- attr(obj, "metadata_mapping")
  obj <- obj[, keep]
  attr(obj, "metadata_mapping") <- mapping
  obj
}

# Post-merge, post-selection completeness over the INCLUDED samples only.
# - condition: when some included samples carry a condition while any other
#   included sample is entirely missing/blank, stop with an explicit error (this
#   catches a whole sample omitted from an external table). Cohorts where no
#   included sample has a condition remain allowed for descriptive use.
# - patient_id: the same partial-missingness stop, but only when an external
#   table explicitly provided patient information (>=1 usable value); cohorts
#   with no donor information at all remain allowed.
assert_included_design_complete <- function(obj, external_roles = character()) {
  md <- obj[[]]
  samp <- as.character(md$sample_id)
  samples <- unique(samp)
  if (length(samples) <= 1L) return(invisible(TRUE))
  per_sample_any <- function(col) {
    v <- if (col %in% names(md)) as.character(md[[col]]) else rep(NA_character_, length(samp))
    ok <- !is.na(v) & nzchar(trimws(v))
    as.logical(tapply(ok, samp, any)[samples])
  }
  cond_has <- per_sample_any("condition")
  if (any(cond_has) && any(!cond_has)) {
    stop("Included sample(s) entirely missing or blank condition while other included samples have one: ",
         paste(samples[!cond_has], collapse = ", "),
         ". Every included sample must carry a condition or none may; a sample omitted from external metadata must not silently lose its grouping")
  }
  if ("patient_id" %in% external_roles) {
    pat_has <- per_sample_any("patient_id")
    if (any(pat_has) && any(!pat_has)) {
      stop("External metadata provided patient_id, but included sample(s) have no patient information at all: ",
           paste(samples[!pat_has], collapse = ", "),
           ". Partial patient annotation across included samples is not allowed; provide patient_id for every included sample or for none")
    }
  }
  invisible(TRUE)
}

is_complete_10x_dir <- function(path) {
  if (!dir.exists(path)) return(FALSE)
  f <- tolower(basename(list.files(path, full.names = FALSE)))
  any(grepl("^matrix\\.mtx(\\.gz)?$", f)) &&
    any(grepl("^barcodes\\.tsv(\\.gz)?$", f)) &&
    any(grepl("^(features|genes)\\.tsv(\\.gz)?$", f))
}

list_complete_10x_dirs <- function(path) {
  if (!dir.exists(path)) return(character())
  subs <- list.dirs(path, recursive = FALSE, full.names = TRUE)
  root_norm <- normalizePath(path, winslash = "/", mustWork = TRUE)
  subs <- subs[normalizePath(subs, winslash = "/", mustWork = TRUE) != root_norm]
  sort(subs[vapply(subs, is_complete_10x_dir, logical(1))])
}

detect_type <- function(path) {
  if(dir.exists(path)) {
    if (is_complete_10x_dir(path)) return("10x_mtx")
    if (length(list_complete_10x_dirs(path))) return("multi_10x")
  }
  ext <- tolower(tools::file_ext(path))
  if(ext=="h5") return("10x_h5")
  if(ext=="h5ad") return("h5ad")
  if(ext=="rds") return("rds")
  if(ext %in% c("csv","tsv","txt")) return("table")
  stop("Unable to detect input type")
}

stage_main <- function(ctx) {
  cfg <- ctx$cfg; path <- cfg$input$path; typ <- cfg$input$type %||% "auto"; if(typ=="auto") typ <- detect_type(path)
  obj <- switch(typ,
    "10x_mtx"={m<-Seurat::Read10X(path); if(is.list(m))m<-m[[1]]; Seurat::CreateSeuratObject(m,project=cfg$project_name,min.cells=0,min.features=0)},
    "10x_h5"={m<-Seurat::Read10X_h5(path); if(is.list(m))m<-m[[1]]; Seurat::CreateSeuratObject(m,project=cfg$project_name,min.cells=0,min.features=0)},
    "multi_10x"={
      subs <- list_complete_10x_dirs(path)
      if (!length(subs)) stop("No complete immediate 10x sample directories were found under: ", path)
      ids <- basename(subs)
      if (anyDuplicated(ids)) stop("Duplicated sample directory names in multi_10x input")
      objs <- lapply(seq_along(subs),function(i){
        m<-Seurat::Read10X(subs[[i]]);if(is.list(m))m<-m[[1]]
        z<-Seurat::CreateSeuratObject(m,project=ids[[i]],min.cells=0,min.features=0)
        z$sample_id<-ids[[i]]
        z
      })
      if(length(objs)==1)objs[[1]] else merge(objs[[1]],y=objs[-1],add.cell.ids=ids)
    },
    "table"={m<-read_table_counts(path);Seurat::CreateSeuratObject(m,project=cfg$project_name,min.cells=0,min.features=0)},
    "h5ad"={if(!requireNamespace("zellkonverter",quietly=TRUE))stop("zellkonverter required for h5ad");sce<-zellkonverter::readH5AD(path);Seurat::as.Seurat(sce,counts=if("counts"%in%SummarizedExperiment::assayNames(sce))"counts" else SummarizedExperiment::assayNames(sce)[1])},
    "seurat_rds"=readRDS(path),
    "sce_rds"={sce<-readRDS(path);Seurat::as.Seurat(sce,counts=if("counts"%in%SummarizedExperiment::assayNames(sce))"counts" else SummarizedExperiment::assayNames(sce)[1])},
    "rds"={x<-readRDS(path);if(inherits(x,"Seurat"))x else if(inherits(x,"SingleCellExperiment"))Seurat::as.Seurat(x,counts=if("counts"%in%SummarizedExperiment::assayNames(x))"counts" else SummarizedExperiment::assayNames(x)[1]) else stop("Unsupported RDS class")},
    stop("Unsupported input type: ",typ)
  )
  if(!inherits(obj,"Seurat")) stop("Import did not create a Seurat object")
  if(nrow(obj)<100 || ncol(obj)<20) stop("Object requires >=100 genes and >=20 cells")
  obj <- standardize_metadata(obj,cfg)
  id_cols <- metadata_id_columns(cfg)

  external_roles <- character()
  note_external_roles <- function(add) {
    # Roles an external table explicitly provides (>=1 usable value). Used after
    # cohort selection to reject partial patient annotation across included samples.
    for (target in c("patient_id", "condition", "batch", "tissue")) {
      role <- sub("_id$", "", target)
      configured <- cfg$metadata[[paste0(role, "_column")]]
      src <- resolve_alias(names(add), configured, metadata_role_aliases[[role]])
      if (is.na(src)) next
      v <- as.character(add[[src]])
      if (any(!is.na(v) & nzchar(trimws(v)))) external_roles <<- union(external_roles, target)
    }
    invisible(NULL)
  }
  merge_cell_table <- function(obj) {
    if(!is.null(cfg$input$metadata_path) && file.exists(cfg$input$metadata_path)) {
      key <- cfg$input$metadata_barcode_column %||% "cell_id"
      md <- read_metadata_table(cfg$input$metadata_path, key, id_cols)
      if(!key %in% names(md)) stop("Metadata barcode key missing: ",key)
      key_vals <- as.character(md[[key]])
      if(any(is.na(key_vals) | !nzchar(trimws(key_vals)))) stop("Metadata barcode key contains missing or blank barcode values: ",key)
      if(anyDuplicated(key_vals)) stop("Metadata barcode key is duplicated: ",key)
      idx <- match(colnames(obj),key_vals); match_rate<-mean(!is.na(idx));if(match_rate==0)stop("No cell barcodes matched the external metadata");if(match_rate<1)append_issue(ctx,"02","WARNING",sprintf("Fewer than 100%% of cells matched external metadata (match rate %.3f); unmatched cells receive no external values",match_rate),round(match_rate,3));add <- md[idx,setdiff(names(md),key),drop=FALSE]; rownames(add)<-colnames(obj)
      note_external_roles(add)
      obj <- merge_external_metadata(obj, add, cfg, "cell metadata")
    } else if (!is.null(cfg$input$metadata_path)) stop("Configured metadata_path does not exist: ", cfg$input$metadata_path)
    obj
  }
  cell_first <- sample_id_is_placeholder(attr(obj, "metadata_mapping"), as.character(obj$sample_id), cfg)
  if (cell_first) obj <- merge_cell_table(obj)
  sample_meta_path <- cfg$input$sample_metadata_path %||% NULL
  if(!is.null(sample_meta_path) && file.exists(sample_meta_path)) {
    key <- cfg$input$sample_metadata_key %||% "sample_id"
    sm <- read_metadata_table(sample_meta_path, key, id_cols)
    if(!key %in% names(sm)) stop("Sample metadata key missing: ",key)
    key_vals <- as.character(sm[[key]])
    if(any(is.na(key_vals) | !nzchar(trimws(key_vals)))) stop("Sample metadata key contains missing or blank values: ",key)
    if(anyDuplicated(key_vals)) stop("Sample metadata key is duplicated: ",key)
    idx <- match(as.character(obj$sample_id),key_vals)
    if(anyNA(idx)) stop("Sample metadata is missing sample_id values: ",paste(unique(obj$sample_id[is.na(idx)]),collapse=","))
    add <- sm[idx,setdiff(names(sm),key),drop=FALSE]
    rownames(add) <- colnames(obj)
    note_external_roles(add)
    obj <- merge_external_metadata(obj, add, cfg, "sample metadata")
    write_csv_safe(sm,file.path(ctx$dirs$input,"sample_metadata_input.csv"))
    write_csv_safe(data.frame(sample_id=unique(obj$sample_id),matched=unique(obj$sample_id)%in%as.character(sm[[key]])),file.path(ctx$dirs$input,"sample_metadata_match_audit.csv"))
  } else if(!is.null(sample_meta_path)) stop("Configured sample_metadata_path does not exist: ",sample_meta_path)

  if (!cell_first) obj <- merge_cell_table(obj)
  obj <- apply_cohort_selection(obj, ctx, resolve_include_sample_ids(cfg))
  assert_included_design_complete(obj, external_roles)
  counts <- get_layer_safe(obj,cfg$input$assay %||% "RNA","counts")
  if(any(counts<0)) stop("Negative count values detected")
  vals<-if(inherits(counts,"sparseMatrix"))counts@x else as.numeric(counts);if(length(vals)>1000000){set.seed(cfg$runtime$seed %||% 20260804);vals<-sample(vals,1000000)};integer_like<-all(abs(vals-round(vals))<1e-6);write_csv_safe(data.frame(nonnegative=TRUE,integer_like=integer_like,n_genes=nrow(counts),n_cells=ncol(counts)),file.path(ctx$dirs$input,"count_layer_audit.csv"));if(!integer_like)append_issue(ctx,"02","WARNING","The count layer is not integer-like; count-based DE will be disabled")
  mapping <- attr(obj,"metadata_mapping")
  write_csv_safe(data.frame(role=names(mapping),source_column=unname(mapping)),file.path(ctx$dirs$input,"metadata_mapping.csv"))
  fmeta <- data.frame(feature_id=rownames(obj),feature_symbol=rownames(obj),stringsAsFactors=FALSE)
  write_csv_safe(fmeta,file.path(ctx$dirs$input,"feature_metadata.csv"))
  roles <- c("patient_id", "condition", "batch", "tissue")
  sm <- unique(obj[[]][, c("sample_id", roles), drop = FALSE])
  # Never let an NA and a known value coexist in one sample. They would
  # split the sample at stage 08 or leave stage 09 dependent on cell order.
  if (anyDuplicated(sm$sample_id)) {
    bad_roles <- roles[vapply(roles, function(r) {
      any(vapply(split(sm[[r]], sm$sample_id), function(x) length(unique(x)) > 1L, logical(1)))
    }, logical(1))]
    stop("Metadata role ", paste(bad_roles, collapse = ", "),
         " has multiple values within sample(s), including partial missingness")
  }
  sm$n_cells <- as.integer(table(obj$sample_id)[sm$sample_id])
  write_csv_safe(sm, file.path(ctx$dirs$input, "sample_design_table.csv"))
  write_csv_safe(obj[[]],file.path(ctx$dirs$source,"all_cells_import_metadata.csv"))
  saveRDS(obj,file.path(ctx$dirs$objects,"02_raw_standardized_seurat.rds"),compress=FALSE)
  writeLines(typ,file.path(ctx$dirs$input,"detected_input_type.txt"))
}

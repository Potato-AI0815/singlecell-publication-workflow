# Run with Rscript tests/test_cache_and_pairs.R from the repository root.
source("R/00_utils.R")
source("R/11_figures.R")
root <- tempfile("cache_test_")
dir.create(root)
cfg <- list(project_name = "mock", project_root = root, run_id = "fixture",
            input = list(include_sample_ids = c("01", "1", "03", "04")),
            metadata = list(paired = TRUE),
            comparisons = list(reference = "C", target = "T"),
            analysis = list(mode = "full"))
yaml_path <- file.path(root, "mock.yml")
write_yaml(cfg, yaml_path)
ctx <- init_context(yaml_path, getwd())
stopifnot(identical(ctx$cfg$input$include_sample_ids, cfg$input$include_sample_ids))
resume <- function() init_context(yaml_path, getwd(), mode_override = "resume")
stopifnot(identical(resume()$result_root, ctx$result_root))
old <- file.path(ctx$dirs$input, "config_resolved.yml")
first <- readLines(old)
changed <- cfg
changed$input$include_sample_ids <- c("01", "1")
write_yaml(changed, yaml_path)
stopifnot(inherits(try(resume(), silent = TRUE), "try-error"), identical(first, readLines(old)))
changed <- cfg
changed$metadata$paired <- FALSE
write_yaml(changed, yaml_path)
stopifnot(inherits(try(resume(), silent = TRUE), "try-error"))
changed$metadata$paired <- "yes"
stopifnot(inherits(try(analysis_design_id(changed), silent = TRUE), "try-error"))
changed <- cfg
changed$comparisons$minimum_cells_per_pseudobulk <- 2.25
stopifnot(inherits(try(analysis_design_id(changed), silent = TRUE), "try-error"))
d <- data.frame(sample_id = as.character(1:8), cell_type = "A",
                patient_id = c("01", "01", "1", "1", "3", "4", "4", "4"),
                condition = c("C","T","T","C","C","C","C","T"), percentage = 1:8)
z <- paired_composition_rows(ctx,d)
stopifnot(nrow(z)==4L, setequal(z$patient_id, c("01", "1")),
          identical(levels(z$condition),c("C","T")),
          nrow(paired_composition_rows(ctx, d[5:8,]))==0L)
cat("PASS: resume rejects changed design before overwriting a config. Paired figures include only complete pairs.\n")


# Regression tests for design reuse and counts after sample-level filtering.
empty_cfg <- cfg
empty_cfg$input$include_sample_ids <- list()
empty_cfg$run_id <- "all_samples"
write_yaml(empty_cfg, yaml_path)
src <- init_context(yaml_path, getwd())
use <- empty_cfg
use$run_id <- "fresh_figures"
use$output <- list(existing_result_root = src$result_root)
use$metadata$paired <- !empty_cfg$metadata$paired
write_yaml(use,yaml_path)
bad_copy <- try(init_context(yaml_path, getwd(), mode_override="figures_only"), silent=TRUE)
cat("Empty allow-list + changed pairing rejected:",inherits(bad_copy,"try-error"),"\n")
pair_probe <- data.frame(
  sample_id = paste0("Lib",1:9), patient_id = c(paste0("p",1:8), "p1"),
  condition = c(rep("C", 4),rep("T",4),"C"),cell_count=c(rep(40,8),5))
vd <- validate_design(pair_probe, "C", "T", paired=FALSE, min_rep=4, min_cells=20)
cat("Same donor with one ineligible library:",vd$status,vd$n_reference,vd$n_target,"\n")
stopifnot(inherits(bad_copy, "try-error"),vd$status=="EVALUABLE",vd$n_reference==4L,
          vd$n_target==4L,vd$audit$included[1L],!vd$audit$included[9L])
use$metadata$paired <- empty_cfg$metadata$paired
write_yaml(use,yaml_path)
usable <- init_context(yaml_path, getwd(), mode_override="figures_only")
stopifnot(identical(usable$target_result_root,src$result_root))
use$output$existing_result_root <- NULL
write_yaml(use,yaml_path)
stopifnot(grepl("existing_result_root",as.character(try(init_context(yaml_path,getwd(),mode_override="figures_only"),silent=TRUE)),fixed=TRUE))
cat("PASS: figures-only reuse verifies the design even for all samples. Technical exclusions precede replicate counts.\n")

# A sparse matrix stored by row should never be expanded for a value audit.
row_counts <- methods::as(Matrix::sparseMatrix(i = c(1, 2), j = c(1, 2), x = c(1, 2)), "RsparseMatrix")
stopifnot(isTRUE(validate_count_matrix(row_counts)$ok))
row_counts@x[2] <- 2.5
stopifnot(!validate_count_matrix(row_counts)$ok)

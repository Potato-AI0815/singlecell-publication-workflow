# tests/test_embedding_visibility.R
# Offline synthetic regression test for embedding point-layer visibility
# (R/lib/figure_engine.R). Verifies:
#   1. resolve_embedding_point_size() respects any configured positive number
#      exactly, and "auto"/omitted/non-positive falls back to a size scaled by
#      the DISPLAYED point count (1200 -> ~1.05, 10000 -> 0.5, 50000 -> 0.25).
#   2. plot_embedding_discrete() / plot_embedding_continuous() /
#      plot_trajectory_embedding() record the actual size in parameters and
#      never alter source coordinates or cell counts.
#   3. Rendered PNGs (labels off, hulls off, title stripped) show visible
#      non-white pixels in the CENTRE data region via png::readPNG - the check
#      cannot be satisfied by title, border or legend alone because those lie
#      outside the centre window and a tiny-size (0.2) control must score >=2.5x
#      lower there. Discrete legend override.aes keys are checked the same way.
#
# Run from the project root (offline, synthetic data only, no network):
#   Rscript tests/test_embedding_visibility.R
#
# Temporary PNGs go to a temporary directory and are
# removed again when all checks pass; no fixed directory is ever deleted and
# no absolute path is hardcoded.
#
options(stringsAsFactors = FALSE, width = 160, device = function(...) grDevices::pdf(file = NULL, ...))

.script_arg <- grep("^--file=", commandArgs(), value = TRUE)
.script_path <- if (length(.script_arg)) sub("^--file=", "", .script_arg[[1L]]) else file.path("tests", "test_embedding_visibility.R")
root <- normalizePath(file.path(dirname(.script_path), ".."), winslash = "/", mustWork = TRUE)
source(file.path(root, "R", "00_utils.R"))
source(file.path(root, "R", "lib", "figure_engine.R"))

scratch <- tempfile("embedding_visibility_")
dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
created <- character()

pass <- 0L; fail <- 0L; failed <- character()
ok <- function(name, cond, evidence = "") {
  if (isTRUE(cond)) { pass <<- pass + 1L; cat(sprintf("PASS  %s  %s\n", name, evidence)) }
  else { fail <<- fail + 1L; failed <<- c(failed, name); cat(sprintf("FAIL  %s  %s\n", name, evidence)) }
  invisible(isTRUE(cond))
}
ok_eq <- function(name, a, b) ok(name, isTRUE(all.equal(a, b)), sprintf("got=%s want=%s", paste(a, collapse = ","), paste(b, collapse = ",")))

## ---------------------------------------------------------------------------
## Synthetic input: 4 independent samples, 2 per condition, 1202 cells total,
## 5 Gaussian blobs in UMAP space, one marker gene (GENE1) for continuous plots.
## ---------------------------------------------------------------------------
build_synthetic_object <- function() {
  set.seed(20261230L)
  n_per_sample <- c(300L, 300L, 301L, 301L)
  sample_id <- rep(paste0("S", seq_along(n_per_sample)), n_per_sample)
  condition <- ifelse(sample_id %in% c("S1", "S2"), "Control", "Treated")
  n <- length(sample_id)
  cell_id <- sprintf("cell%04d", seq_len(n))
  centers <- matrix(c(-4, 3, 0, 4, -3, 2.5, -2.5, 0, 3, -3.5), ncol = 2L, byrow = TRUE)
  blob <- sample(seq_len(nrow(centers)), n, replace = TRUE)
  emb <- centers[blob, , drop = FALSE] + matrix(rnorm(n * 2L, sd = 0.55), ncol = 2L)
  colnames(emb) <- c("UMAP_1", "UMAP_2"); rownames(emb) <- cell_id
  genes <- paste0("GENE", seq_len(40L))
  counts <- matrix(rpois(length(genes) * n, lambda = 2), nrow = length(genes), dimnames = list(genes, cell_id))
  counts["GENE1", ] <- rpois(n, lambda = 1 + 4 * (blob == 2L))
  obj <- Seurat::CreateSeuratObject(counts = counts, min.cells = 0L, min.features = 0L)
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj[["umap"]] <- SeuratObject::CreateDimReducObject(embeddings = emb, key = "UMAP_", assay = "RNA")
  idx <- match(colnames(obj), cell_id)
  obj$sample_id <- sample_id[idx]
  obj$condition <- condition[idx]
  obj$cluster_raw <- paste0("C", blob[idx])
  obj$cell_type_l1 <- paste0("Type", (blob[idx] - 1L) %% 3L + 1L)
  list(obj = obj, emb = emb, cell_id = cell_id, n = n, sample_id = sample_id, condition = condition)
}

make_ctx <- function(figures = list()) list(cfg = list(figures = figures, runtime = list(seed = 1L)))

render_png <- function(plot, name, width_mm = 183, height_mm = 155, dpi = 150) {
  path <- file.path(scratch, name)
  created <<- c(created, path)
  ggplot2::ggsave(path, plot, width = width_mm, height = height_mm, units = "mm",
                  device = "png", dpi = dpi, limitsize = FALSE, bg = "white")
  png::readPNG(path)
}

strip_title <- function(p) { p$labels$title <- NULL; p }

## Fraction of non-white pixels inside the central data window. Title (top),
## legend (right) and corner axis arrows all lie outside this window.
center_nonwhite_fraction <- function(img, row_range = c(0.30, 0.70), col_range = c(0.25, 0.65), tol = 0.04) {
  d <- dim(img)
  if (length(d) < 3L) return(NA_real_)
  rows <- seq(max(1L, floor(d[1L] * row_range[1L])), min(d[1L], ceiling(d[1L] * row_range[2L])))
  cols <- seq(max(1L, floor(d[2L] * col_range[1L])), min(d[2L], ceiling(d[2L] * col_range[2L])))
  sub <- img[rows, cols, seq_len(min(3L, d[3L])), drop = FALSE]
  nonwhite <- (sub[, , 1L] < 1 - tol) | (sub[, , 2L] < 1 - tol) | (sub[, , 3L] < 1 - tol)
  mean(nonwhite)
}

## Pixel diff between two renders that differ only in legend key size. The
## diff isolates the legend keys: returns the diff size, the fraction of diff
## pixels inside the right quarter (legend strip, away from the data panel),
## and palette-core pixel counts inside the diff bounding box for both renders.
legend_key_diff <- function(img_a, img_b, palette_hex, right_col = 0.75, diff_tol = 0.02, core_tol = 0.15) {
  da <- dim(img_a); db <- dim(img_b)
  if (length(da) < 3L || !identical(da, db))
    return(list(diff_px = NA_integer_, right_fraction = NA_real_, core_default = NA_integer_, core_tiny = NA_integer_))
  d3 <- (abs(img_a[, , 1L] - img_b[, , 1L]) > diff_tol) | (abs(img_a[, , 2L] - img_b[, , 2L]) > diff_tol) | (abs(img_a[, , 3L] - img_b[, , 3L]) > diff_tol)
  cnt <- sum(d3)
  if (cnt == 0L) return(list(diff_px = 0L, right_fraction = NA_real_, core_default = 0L, core_tiny = 0L))
  right_fraction <- sum(d3 & col(d3) >= floor(da[2L] * right_col)) / cnt
  rr <- which(rowSums(d3) > 0L); cc <- which(colSums(d3) > 0L)
  r0 <- max(1L, min(rr) - 3L); r1 <- min(da[1L], max(rr) + 3L)
  c0 <- max(1L, min(cc) - 3L); c1 <- min(da[2L], max(cc) + 3L)
  pal <- t(grDevices::col2rgb(palette_hex)) / 255
  core_count <- function(img) {
    sub <- img[r0:r1, c0:c1, seq_len(min(3L, da[3L])), drop = FALSE]
    total <- 0L
    for (k in seq_len(nrow(pal))) {
      dist <- sqrt((sub[, , 1L] - pal[k, 1L])^2 + (sub[, , 2L] - pal[k, 2L])^2 + (sub[, , 3L] - pal[k, 3L])^2)
      total <- total + sum(dist < core_tol)
    }
    as.integer(total)
  }
  list(diff_px = as.integer(cnt), right_fraction = right_fraction, core_default = core_count(img_a), core_tiny = core_count(img_b))
}

first_point_layer <- function(built, n_rows) {
  hit <- which(vapply(built$data, function(z) nrow(z) == n_rows && "size" %in% names(z), logical(1)))
  if (length(hit)) hit[[1L]] else NA_integer_
}

main <- function() {
  sim <- build_synthetic_object()
  obj <- sim$obj; emb <- sim$emb; n <- sim$n; cell_id <- sim$cell_id
  ok("synthetic input: 1202 cells, 4 samples, 2 conditions, umap present",
     n == 1202L && length(unique(sim$sample_id)) == 4L && length(unique(sim$condition)) == 2L &&
       "umap" %in% names(obj@reductions) && all(colnames(obj) %in% cell_id),
     sprintf("n=%d cells=%d", n, length(colnames(obj))))

  ## -----------------------------------------------------------------------
  ## Part 1: resolve_embedding_point_size unit behaviour
  ## -----------------------------------------------------------------------
  ok_eq("unit: configured positive numeric respected exactly", resolve_embedding_point_size(0.2, 1202), 0.2)
  ok_eq("unit: configured positive string respected exactly", resolve_embedding_point_size("0.95", 50000), 0.95)
  a1200 <- resolve_embedding_point_size("auto", 1200)
  a1202 <- resolve_embedding_point_size(NULL, 1202)
  a10k <- resolve_embedding_point_size("auto", 10000)
  a50k <- resolve_embedding_point_size("auto", 50000)
  ok("unit: auto anchors 1200 in [0.95,1.2], 10k~0.5, 50k~0.25",
     a1200 >= 0.95 && a1200 <= 1.2 && a1202 >= 0.95 && a1202 <= 1.2 &&
       abs(a10k - 0.5) <= 0.05 && abs(a50k - 0.25) <= 0.03,
     sprintf("1200=%.3f 1202=%.3f 10k=%.3f 50k=%.3f", a1200, a1202, a10k, a50k))
  ns <- c(300, 1200, 3000, 10000, 30000, 50000, 200000)
  sizes <- vapply(ns, function(z) resolve_embedding_point_size("auto", z), numeric(1))
  ok("unit: auto monotone non-increasing, clamped to [0.2,1.2]",
     all(diff(sizes) <= 1e-9) && all(sizes >= 0.2 & sizes <= 1.2),
     paste(sprintf("%d=%.3f", ns, sizes), collapse = " "))
  ok("unit: omitted / 'auto' / non-positive all fall back to the same auto size",
     resolve_embedding_point_size("auto", 1202) == a1202 && resolve_embedding_point_size(0, 1202) == a1202 &&
       resolve_embedding_point_size(-2, 1202) == a1202)

  ## -----------------------------------------------------------------------
  ## Part 2: discrete embedding (Embedding_03_condition scenario: no labels,
  ## no hulls). Default config (embedding_point_size omitted) must auto-scale.
  ## -----------------------------------------------------------------------
  ctx <- make_ctx()
  disc <- plot_embedding_discrete(ctx, obj, "condition", labels = FALSE, hulls = FALSE)
  ps <- disc$parameters$point_size
  ok("discrete: parameters record actual auto size for 1202 displayed points",
     is.numeric(ps) && length(ps) == 1L && ps >= 0.95 && ps <= 1.2 && isTRUE(all.equal(ps, a1202)),
     sprintf("point_size=%.3f config=%s legend=%.3f", ps, disc$parameters$point_size_config, disc$parameters$legend_point_size))
  ok("discrete: cell counts unchanged (total = plotted = 1202)",
     disc$parameters$n_cells_total == n && disc$parameters$n_cells_plotted == n)
  cells <- disc$source_data$cells
  ok("discrete: source coordinates and cell ids unchanged",
     nrow(cells) == n && identical(cells$cell_id, cell_id) &&
       isTRUE(all.equal(as.numeric(cells$embedding_1), as.numeric(emb[, 1L]))) &&
       isTRUE(all.equal(as.numeric(cells$embedding_2), as.numeric(emb[, 2L]))))
  b <- ggplot2::ggplot_build(disc$plot)
  lyr <- first_point_layer(b, n)
  ok("discrete: built point layer carries the resolved size on every point",
     !is.na(lyr) && isTRUE(all.equal(unique(b$data[[lyr]]$size), ps)),
     sprintf("layer=%s sizes=%s", lyr, if (!is.na(lyr)) paste(unique(b$data[[lyr]]$size), collapse = ",") else "NA"))

  disc_tiny <- plot_embedding_discrete(make_ctx(list(embedding_point_size = 0.2)), obj, "condition", labels = FALSE, hulls = FALSE)
  ok_eq("discrete: configured 0.2 respected end-to-end", disc_tiny$parameters$point_size, 0.2)
  disc_arg <- plot_embedding_discrete(ctx, obj, "condition", labels = FALSE, hulls = FALSE, point_size = 1.5)
  ok_eq("discrete: explicit point_size argument respected", disc_arg$parameters$point_size, 1.5)
  disc_auto <- plot_embedding_discrete(make_ctx(list(embedding_point_size = "auto")), obj, "condition", labels = FALSE, hulls = FALSE)
  ok_eq("discrete: explicit 'auto' config equals omitted config", disc_auto$parameters$point_size, ps)

  ## Centre-region visibility: title stripped, labels off, hulls off, so the
  ## central window contains point pixels only (legend/arrows outside it).
  p_vis <- strip_title(disc$plot)
  f150 <- center_nonwhite_fraction(render_png(p_vis, "discrete_auto_183mm_150dpi.png", dpi = 150))
  f300 <- center_nonwhite_fraction(render_png(p_vis, "discrete_auto_183mm_300dpi.png", dpi = 300))
  fthumb <- center_nonwhite_fraction(render_png(p_vis, "discrete_auto_90mm_150dpi.png", width_mm = 90, height_mm = 155 * 90 / 183, dpi = 150))
  ftiny <- center_nonwhite_fraction(render_png(strip_title(disc_tiny$plot), "discrete_tiny02_183mm_150dpi.png", dpi = 150))
  ok("discrete: centre data region visibly non-white at 183mm/150dpi",
     is.finite(f150) && f150 >= 0.015, sprintf("fraction=%.4f", f150))
  ok("discrete: centre data region visibly non-white at 183mm/300dpi proof",
     is.finite(f300) && f300 >= 0.015, sprintf("fraction=%.4f", f300))
  ok("discrete: centre data region visibly non-white at 90mm thumbnail",
     is.finite(fthumb) && fthumb >= 0.015, sprintf("fraction=%.4f", fthumb))
  ok("discrete: auto size beats old 0.2 default >=2.5x in centre (proves points, not title/border/legend)",
     is.finite(ftiny) && f150 >= 2.5 * max(ftiny, 1e-4),
     sprintf("auto=%.4f tiny0.2=%.4f ratio=%.1f", f150, ftiny, f150 / max(ftiny, 1e-4)))

  ## Legend override.aes must be clearly visible. The default-override render
  ## and a tiny-override (0.2) control differ ONLY in legend key size, so their
  ## pixel diff isolates the keys: it must be large, confined to the right-hand
  ## legend strip (not the data panel), and palette-coloured in the default render.
  img_leg_default <- render_png(disc$plot, "discrete_legend_default_150dpi.png", dpi = 150)
  disc_legtiny <- plot_embedding_discrete(make_ctx(list(embedding_legend_point_size = 0.2)), obj, "condition", labels = FALSE, hulls = FALSE)
  img_leg_tiny <- render_png(disc_legtiny$plot, "discrete_legend_tiny_150dpi.png", dpi = 150)
  leg <- legend_key_diff(img_leg_default, img_leg_tiny, categorical_palette(2))
  ok("discrete: legend override.aes keys clearly visible (diff vs 0.2 control, legend-confined, palette-coloured)",
     is.finite(leg$diff_px) && leg$diff_px >= 200 && leg$right_fraction >= 0.9 &&
       leg$core_default >= 150 && leg$core_tiny <= 0.25 * leg$core_default,
     sprintf("diff_px=%d right_frac=%.2f core_default=%d core_tiny=%d",
             leg$diff_px, leg$right_fraction, leg$core_default, leg$core_tiny))
  ok_eq("discrete: legend point size recorded in parameters", disc$parameters$legend_point_size, 3)

  ## Rasterized high-density path (ggrastr) must keep centre visibility.
  disc_rast <- plot_embedding_discrete(make_ctx(list(raster_threshold = 100L)), obj, "condition", labels = FALSE, hulls = FALSE)
  frast <- center_nonwhite_fraction(render_png(strip_title(disc_rast$plot), "discrete_raster_150dpi.png", dpi = 150))
  ok("discrete: rasterized path (raster_threshold=100) keeps centre visibility",
     is.finite(frast) && frast >= 0.015, sprintf("fraction=%.4f", frast))

  ## Auto size must follow the DISPLAYED count after downsampling, and the
  ## plotted subset must keep unmutated coordinates.
  disc_down <- plot_embedding_discrete(make_ctx(list(max_embedding_points = 600L)), obj, "condition", labels = FALSE, hulls = FALSE)
  ok("discrete: auto size follows displayed count after downsampling to 600",
     disc_down$parameters$n_cells_plotted == 600L && disc_down$parameters$n_cells_total == n &&
       isTRUE(all.equal(disc_down$parameters$point_size, resolve_embedding_point_size("auto", 600))) &&
       disc_down$parameters$point_size > ps,
     sprintf("plotted=600 size=%.3f vs full=%.3f", disc_down$parameters$point_size, ps))
  bd <- ggplot2::ggplot_build(disc_down$plot)
  dlyr <- first_point_layer(bd, 600L)
  orig_key <- paste(round(emb[, 1L], 6L), round(emb[, 2L], 6L))
  plot_key <- if (!is.na(dlyr)) paste(round(bd$data[[dlyr]]$x, 6L), round(bd$data[[dlyr]]$y, 6L)) else character()
  ok("discrete: downsampled layer is a 600-cell subset with unmutated coordinates",
     !is.na(dlyr) && length(plot_key) == 600L && all(plot_key %in% orig_key))

  ## -----------------------------------------------------------------------
  ## Part 3: continuous embedding
  ## -----------------------------------------------------------------------
  cont <- plot_embedding_continuous(ctx, obj, "GENE1")
  psc <- cont$parameters$point_size
  ok("continuous: parameters record actual auto size",
     is.numeric(psc) && length(psc) == 1L && psc >= 0.95 && psc <= 1.2 && isTRUE(all.equal(psc, a1202)),
     sprintf("point_size=%.3f config=%s", psc, cont$parameters$point_size_config))
  ok("continuous: cell counts unchanged", cont$parameters$n_cells_total == n && cont$parameters$n_cells_plotted == n)
  csd <- cont$source_data
  ok("continuous: source coordinates and cell ids unchanged",
     nrow(csd) == n && identical(csd$cell_id, cell_id) &&
       isTRUE(all.equal(as.numeric(csd$embedding_1), as.numeric(emb[, 1L]))) &&
       isTRUE(all.equal(as.numeric(csd$embedding_2), as.numeric(emb[, 2L]))))
  fcont <- center_nonwhite_fraction(render_png(strip_title(cont$plot), "continuous_auto_183mm_150dpi.png", dpi = 150))
  ok("continuous: centre data region visibly non-white at 183mm/150dpi",
     is.finite(fcont) && fcont >= 0.015, sprintf("fraction=%.4f", fcont))
  cont_tiny <- plot_embedding_continuous(make_ctx(list(embedding_point_size = 0.2)), obj, "GENE1")
  ok_eq("continuous: configured 0.2 respected end-to-end", cont_tiny$parameters$point_size, 0.2)
  fconttiny <- center_nonwhite_fraction(render_png(strip_title(cont_tiny$plot), "continuous_tiny02_150dpi.png", dpi = 150))
  ok("continuous: auto size beats old 0.2 default >=2.5x in centre",
     is.finite(fconttiny) && fcont >= 2.5 * max(fconttiny, 1e-4),
     sprintf("auto=%.4f tiny0.2=%.4f ratio=%.1f", fcont, fconttiny, fcont / max(fconttiny, 1e-4)))

  ## -----------------------------------------------------------------------
  ## Part 4: trajectory embedding (third embedding_point_size consumer)
  ## -----------------------------------------------------------------------
  tc <- data.frame(cell_id = cell_id, embedding_1 = as.numeric(emb[, 1L]), embedding_2 = as.numeric(emb[, 2L]),
                   pseudotime = seq_len(n) / n, stringsAsFactors = FALSE)
  curve <- data.frame(embedding_1 = c(-4, 0, 4), embedding_2 = c(3, 0, -3), lineage = "L1", curve_order = 1:3,
                      stringsAsFactors = FALSE)
  traj <- plot_trajectory_embedding(ctx, tc, curve, NULL, "synthetic trajectory")
  ok("trajectory: parameters record actual auto size",
     is.numeric(traj$parameters$point_size) && length(traj$parameters$point_size) == 1L &&
       traj$parameters$point_size >= 0.95 && traj$parameters$point_size <= 1.2,
     sprintf("point_size=%.3f", traj$parameters$point_size))
  traj_tiny <- plot_trajectory_embedding(make_ctx(list(embedding_point_size = 0.2)), tc, curve, NULL, "synthetic trajectory")
  ok_eq("trajectory: configured 0.2 respected end-to-end", traj_tiny$parameters$point_size, 0.2)

  ## -----------------------------------------------------------------------
  ## Part 5: regression smoke - labels+hulls variant still builds and renders
  ## (the added guides() layer must stay inert for other embedding figures).
  ## -----------------------------------------------------------------------
  disc_full <- plot_embedding_discrete(ctx, obj, "cluster_raw", labels = TRUE, hulls = TRUE)
  bfull <- tryCatch(ggplot2::ggplot_build(disc_full$plot), error = function(e) e)
  ok("smoke: labels+hulls discrete variant still builds", !inherits(bfull, "error") && length(bfull$data) >= 2L)
  img_full <- tryCatch(render_png(strip_title(disc_full$plot), "discrete_labels_hulls_150dpi.png", dpi = 150), error = function(e) e)
  ok("smoke: labels+hulls variant renders to PNG", !inherits(img_full, "error"))

  cat(sprintf("versions: R=%s ggplot2=%s Seurat=%s png=%s ggrastr=%s\n",
              R.version.string,
              as.character(utils::packageVersion("ggplot2")),
              as.character(utils::packageVersion("Seurat")),
              as.character(utils::packageVersion("png")),
              if (requireNamespace("ggrastr", quietly = TRUE)) as.character(utils::packageVersion("ggrastr")) else "absent"))
  invisible()
}

res <- tryCatch(main(), error = function(e) {
  cat("FATAL ERROR:", conditionMessage(e), "\n")
  fail <<- fail + 1L
  failed <<- c(failed, paste("fatal:", conditionMessage(e)))
  invisible()
})
if (fail == 0L) {
  if (length(created)) unlink(created)
  if (dir.exists(scratch) && !length(list.files(scratch, all.files = TRUE, no.. = TRUE))) unlink(scratch, recursive = TRUE)
  cat("temp artifacts cleaned:", scratch, "\n")
} else {
  cat("artifacts kept for debugging:", scratch, "\n")
}
cat(sprintf("\n==== SUMMARY: %d passed, %d failed ====\n", pass, fail))
if (fail > 0L) {
  cat("Failed checks:\n")
  for (f in failed) cat(" -", f, "\n")
  cat(sprintf("TEST_VERDICT: FAIL (%d failed)\n", fail))
  quit(status = 1L)
}
cat("TEST_VERDICT: PASS\n")
quit(status = 0L)

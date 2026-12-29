# Independent verification with only seeded artificial inputs; no project data.
# Run from the repository root with Rscript tests/test_paired_contrast.R.
w <- normalizePath(getwd(), winslash = "/")
refdir <- tempfile("paired_contrast_")
source(file.path(w,"R","00_utils.R"))
source(file.path(w,"R","11_figures.R"))
suppressPackageStartupMessages(library(Seurat))
set.seed(21073)
donors <- c("001","1","002","2","R5","R6","R7")
samples <- expand.grid(condition=c("Z_ref","A_test"),patient_id=donors,stringsAsFactors=FALSE)
samples$sample_id <- paste0("lib",seq_len(nrow(samples)))
samples$tissue <- "artificial"
samples$batch <- "uniform"
samples <- samples[-nrow(samples), ]
x <- do.call(rbind,lapply(seq_len(nrow(samples)), function(i){
  n <- if(i==12) 5L else if(samples$condition[i]=="Z_ref") 26L else 35L
  md <- samples[rep(i,60L), ];md$cell_type_l1 <- rep(c("U","V"),c(n,60L-n));md
}))
rownames(x) <- paste0("C",seq_len(nrow(x)))
x$annotation_confidence <- "High"
z <- matrix(rpois(nrow(x)*230L,lambda=2.1),nrow=230L,dimnames=list(paste0("G",1:230),rownames(x)))
z[1:9,x$condition=="A_test"] <- z[1:9,x$condition=="A_test"]+5
shuffle <- sample(ncol(z))
seu <- CreateSeuratObject(counts=Matrix::Matrix(z[,shuffle],sparse=TRUE),meta.data=x[shuffle,])
verify <- function(label,a,b){
 dirs <- setNames(lapply(c("de","input","source","composition","objects","audit"),function(f){
  p <- file.path(refdir,label,f);dir.create(p,recursive=TRUE,showWarnings=FALSE);p
 }),c("de","input","source","composition","objects","audit"))
 cfg <- list(analysis=list(run_composition=TRUE,run_pseudobulk_de=TRUE),
             comparisons=list(reference=a,target=b,minimum_cells_per_pseudobulk=20,
                              minimum_replicates_per_condition=3),metadata=list(paired=TRUE))
 ctx <- list(dirs=dirs,cfg=cfg)
 saveRDS(seu,file.path(dirs$objects,"06_annotated.rds"))
 for(scr in c("08_composition.R","09_pseudobulk_de.R")){
   e<-new.env(parent=globalenv());sys.source(file.path(w,"R",scr),envir=e);e$stage_main(ctx)
 }
 gettab <- function(f, dir=dirs$de) read_csv_safe(file.path(dir,paste0(f,".csv")))
 m <- gettab("pseudobulk_sample_metadata")
 pb <- readRDS(file.path(dirs$de,"pseudobulk_raw_counts.rds"))
 for(k in seq_len(nrow(m))){
    ids <- rownames(x)[x$sample_id==m$sample_id[k] & x$cell_type_l1==m$cell_type[k]]
    stopifnot(length(ids)==m$cell_count[k],all(rowSums(z[,ids,drop=FALSE])==pb[,m$pb_id[k]]))
 }
 s <- gettab("de_status"); print(s[,c("cell_type","n_pairs","n_reference","n_target","status")])
 stopifnot(s$n_pairs[s$cell_type=="U"]==5,s$n_pairs[s$cell_type=="V"]==6,all(s$status=="EVALUABLE"))
 comp <- gettab("composition_statistics",dirs$composition)
 d <- gettab("sample_celltype_composition",dirs$source)
 p <- paired_composition_rows(ctx,d);stopifnot(nrow(p)==24L,all(comp$n_pairs==6))
 expected <- if (label == "forward") 15 else -15
 stopifnot(isTRUE(all.equal(comp$effect_percentage_points[comp$cell_type=="U"],expected,check.attributes=FALSE)))
 full <- gettab("pseudobulk_edgeR_all_results")
 stopifnot(nrow(full)==460)
 full[order(full$gene,full$cell_type),]
}
f <-verify("forward","Z_ref","A_test")
g <-verify("reverse","A_test","Z_ref")
stopifnot(identical(f$gene,g$gene),identical(f$cell_type,g$cell_type),all(f$logFC[f$gene %in% paste0("G",1:9)]>0))
delta<-max(abs(f$logFC+g$logFC))
pdiff<-max(abs(f$PValue-g$PValue))
cat("max abs(logFC+reverse) =",delta," max abs(p-reverse) =",pdiff,"\n")
stopifnot(delta<1e-4,pdiff<1e-4)
cat("PASS: 13 libraries, 6 complete pairs before filtering, 5 and 6 after filtering. All pseudobulk counts verified. 460 two-sided tests per direction.\n")

# A recovered sample with no observed U cells contributes 0% to composition.
# Do not impose the U-specific DE readout threshold on this denominator.
paths <- setNames(lapply(c("objects","composition","source"),function(k){
  out <- file.path(refdir,"zero_observed",k)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  out
}), c("objects","composition","source"))
obj_zero <- seu
obj_zero$cell_type_l1 <- ifelse(obj_zero$sample_id == "lib1", "V", obj_zero$cell_type_l1)
saveRDS(obj_zero, file.path(paths$objects,"06_annotated.rds"))
ctx <- list(dirs=paths,cfg=list(metadata=list(paired=TRUE),
  comparisons=list(reference="Z_ref",target="A_test",minimum_cells_per_pseudobulk=20)))
e <- new.env(parent=globalenv())
sys.source(file.path(w,"R","08_composition.R"),envir=e)
e$stage_main(ctx)
obs <- read_csv_safe(file.path(paths$source,"sample_celltype_composition.csv"))
st <- read_csv_safe(file.path(paths$composition,"composition_statistics.csv"))
u1 <- obs[obs$sample_id=="lib1" & obs$cell_type=="U",]
stopifnot(nrow(u1)==1L,u1$sample_total==60L,u1$percentage==0,all(st$n_pairs==6L))
cat("PASS: composition preserves a real zero in a recovered sample.\n")

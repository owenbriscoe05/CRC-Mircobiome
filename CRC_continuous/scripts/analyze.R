suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
out <- normalizePath(args[1])
source_dir <- normalizePath("CRC_three_cohort_comparison")
read_tab <- function(path) fread(path, sep="\t", quote="", check.names=FALSE, na.strings="NA")
save_tab <- function(tab, path) {
  dest <- file.path(out,path)
  dir.create(dirname(dest), recursive=TRUE, showWarnings=FALSE)
  fwrite(tab,dest,sep="\t",quote=FALSE,na="NA",compress="auto",compressLevel=4)
}
drivers <- read_tab(file.path(source_dir,"downloads/Aim1_drivers.tsv"))
prior <- read_tab(file.path(source_dir,"downloads/microbial_abundance.tsv"))
samples <- read_tab(file.path(out,"qc/samples.tsv"))
genera <- read_tab(file.path(out,"qc/genera.tsv"))
original <- names(prior)[4:6]
Rcpp::sourceCpp("CRC_continuous/scripts/ranks.cpp")
setDTthreads(3)
rank_cols <- function(m) {
  r <- apply(m,2,rank,ties.method="average")
  storage.mode(r) <- "double"
  r
}
normalize <- function(x) {
  centered <- sweep(x,2,colMeans(x))
  sweep(centered,2,sqrt(colSums(centered^2)),"/")
}
pval <- function(r,df) 2*pt(-abs(r)*sqrt(df/pmax(0,1-r*r)),df)
adjust <- function(x) p.adjust(x,method="BH")
expression_data <- function(d) {
  if (d=="GSE50760") return(read_tab(file.path(out,"work/GSE50760.tsv")))
  tag <- if (startsWith(d,"AC_")) "AC_ICAM" else d
  path <- file.path(source_dir,"downloads",paste0("expression_",tag,".tsv.gz"))
  fread(cmd=paste("gzip -dc",shQuote(path)),sep="\t",quote="",check.names=FALSE,na.strings=NULL)
}
sensitivity <- function(x,y,meta,tag) {
  design <- if (tag=="TCGA") model.matrix(~site,meta) else
    model.matrix(~site+msi+age+sex,meta)
  stopifnot(nrow(design)==nrow(x))
  fit <- qr(design)
  rho <- crossprod(normalize(qr.resid(fit,x)),normalize(qr.resid(fit,y)))
  p <- pval(rho,nrow(x)-fit$rank-1)
  list(rho=rho,p=p,q=matrix(adjust(as.vector(p)),nrow(p)))
}
run <- function(d) {
  cat("Analyzing",d,"\n")
  meta <- samples[dataset==d & included==1]
  ids <- meta$sample
  n <- length(ids)
  small <- startsWith(d,"GSE")
  a <- read_tab(file.path(out,"matrices",d,"abundance.tsv"))
  stopifnot(identical(names(a)[-1],ids), !anyDuplicated(a$genus),!anyDuplicated(ids))
  e <- expression_data(d)
  vals <- as.matrix(e[, ..ids])
  stopifnot(all(is.finite(vals)))
  distinct <- apply(vals,1,uniqueN)
  positive <- rowSums(vals>0)
  usable <- distinct>=4 & positive>=ceiling(.1*n)
  matched <- !duplicated(e$gene_id) & !duplicated(e$gene_id,fromLast=TRUE) &
    !startsWith(e$gene_id,"UNRESOLVED:") & nzchar(e$gene_id)
  save_tab(data.table(gene=e$gene,gene_id=e$gene_id,positive,distinct,usable,matched),
           paste0("qc/genes_",d,".tsv.gz"))
  save_tab(e[usable,c("gene","gene_id",ids),with=FALSE],file.path("matrices",d,"expression.tsv.gz"))
  genes <- e[usable,.(gene,gene_id)]
  genes[,comparable:=matched[usable]]
  x <- rank_cols(t(vals[usable,,drop=FALSE]))
  y <- rank_cols(t(as.matrix(a[,-1])))
  colnames(y) <- a$genus
  rho <- crossprod(normalize(x),normalize(y))
  rho[abs(rho)<1e-14] <- 0
  if (small) p <- exact_tails(x,y) else p <- pval(rho,n-2)
  stopifnot(all(is.finite(p)), all(p>0 & p<=1),all(abs(rho)<=1+1e-12))
  q <- matrix(adjust(as.vector(p)), nrow(p))
  adj <- if (!small) sensitivity(x,y,meta,d) else NULL
  gene_idx <- which(genes$comparable & genes$gene_id %in% drivers$gene_id)
  aim <- CJ(i=gene_idx,j=seq_len(nrow(a)))
  aim[, `:=`(dataset=d, genus=a$genus[j],gene_id=genes$gene_id[i],gene=genes$gene[i],
            rho=rho[cbind(i,j)],p=p[cbind(i,j)],q_screen=q[cbind(i,j)])]
  aim[,q_all_genera_drivers:=adjust(p)]
  aim[genus %in% original,q_original_drivers:=adjust(p)]
  aim[, c("i","j"):=NULL]
  save_tab(aim,file.path("drivers",paste0(d,".tsv.gz")))
  prior_sets <- list()
  summary <- list()
  fullpath <- file.path(out,"correlations",paste0(d,".tsv.gz"))
  dir.create(dirname(fullpath),showWarnings=FALSE)
  if (file.exists(fullpath)) unlink(fullpath)
  for (j in seq_len(nrow(a))) {
    m <- a$genus[j]
    tab <- copy(genes)
    tab[, `:=`(genus=m,rho=rho[,j],p=p[,j],q_screen=q[,j],q_genus=adjust(p[,j]))]
    if (!small) tab[, `:=`(rho_adjusted=adj$rho[,j],p_adjusted=adj$p[,j],q_adjusted=adj$q[,j])]
    fwrite(tab,fullpath,sep="\t",quote=FALSE,append=j>1,compress="gzip",compressLevel=3,na="NA")
    summary[[j]] <- data.table(dataset=d,n,genus=m,genes=nrow(tab),
       hits=sum(tab$q_screen<.05),positive_hits=sum(tab$q_screen<.05 & tab$rho>0),
       adjusted_hits=if (small) NA_integer_ else sum(tab$q_adjusted<.05),
       per_genus_hits=sum(tab$q_genus<.05), min_q=min(tab$q_screen))
    if (m %in% original && !endsWith(d,"matched")) {
      file <- file.path(source_dir,"results/microbe results",d,paste0("DE_",m,"_high_vs_low.tsv"))
      if (file.exists(file)) {
        old <- read_tab(file)
        same <- tab[old,on=.(gene,gene_id)]
        same[,dataset:=d]
        same[,genus:=m]
        prior_sets[[m]] <- same
      }
    }
  }
  if (length(prior_sets)) save_tab(rbindlist(prior_sets,fill=TRUE),file.path("prior",paste0(d,".tsv.gz")))
  if (!small) {
    # Separate stability check for RNA-derived immune and stromal scores.
    idx <- which(complete.cases(meta[,.(immune,stroma)]))
    covars <- if (d=="TCGA") model.matrix(~immune+stroma,meta[idx]) else
      model.matrix(~site+msi+age+sex+immune+stroma,meta[idx])
    scores <- qr(covars)
    xx <- rank_cols(t(vals[usable,,drop=FALSE])[idx,gene_idx,drop=FALSE])
    yy <- rank_cols(t(as.matrix(a[,-1]))[idx,,drop=FALSE])
    controlled <- crossprod(normalize(qr.resid(scores,xx)),normalize(qr.resid(scores,yy)))
    baseline <- crossprod(normalize(xx),normalize(yy))
    panels <- data.table(dataset=d,n=length(idx),genus=rep(a$genus,each=length(gene_idx)),
       gene=rep(genes$gene[gene_idx],nrow(a)),rho_subset=c(baseline),rho_controlled=c(controlled),
       p_controlled=c(pval(controlled,length(idx)-scores$rank-1)))
    panels[,q_controlled:=adjust(p_controlled)]
    save_tab(panels,file.path("sensitivity",paste0(d,"_composition.tsv")))
    if (d=="TCGA") {
      all_ids <- prior[dataset=="TCGA",sample]
      all_rho <- cor(t(as.matrix(e[usable,..all_ids])),as.matrix(prior[dataset=="TCGA",..original]),method="spearman")
      check <- rbindlist(lapply(original,function(m) data.table(gene=genes$gene,gene_id=genes$gene_id,
        genus=m,rho_377=all_rho[,m],rho_364=rho[,match(m,a$genus)])))
      save_tab(check,"sensitivity/TCGA_zero_profiles.tsv.gz")
    }
  }
  # Keep compact matrices for cross-cohort matching during the build.
  saveRDS(list(genes=genes,genera=a$genus,rho=rho,p=p,q=q,adj=adj),
          file.path(out,"work",paste0(d,".rds")),compress=FALSE)
  ans <- rbindlist(summary)
  cat(d, n,nrow(a),nrow(genes),sum(ans$hits),"hits\n")
  save_tab(ans,file.path("work",paste0(d,"_summary.tsv")))
}
for (d in unique(samples$dataset)) {
  run(d)
  gc()
}

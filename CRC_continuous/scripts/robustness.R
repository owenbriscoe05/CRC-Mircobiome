library(data.table)
out <- normalizePath(commandArgs(trailingOnly=TRUE)[1])
read <- function(p) {
  f <- file.path(out,p)
  if (endsWith(f,".gz")) return(fread(cmd=paste("gzip -dc",shQuote(f)),sep="\t",quote="",na.strings=NULL))
  fread(f,sep="\t",quote="",na.strings="NA")
}
save_tab <- function(x,path) fwrite(x,file.path(out,path),sep="\t",quote=FALSE,na="NA")
get_fit <- function(d) readRDS(file.path(out,"work",paste0(d,".rds")))
# Hold gene and sample eligibility constant when comparing the two statistical methods.
# For ties at a cutoff, use the original stable sample order, just as in the first analysis.
previous <- fread("CRC_three_cohort_comparison/downloads/microbial_abundance.tsv")
original <- names(previous)[4:6]
samples <- read("qc/samples.tsv")
disc <- read("validation/discoveries.tsv")
selected <- read("validation/same_direction.tsv")[dataset=="AC_ICAM_16S"]
lead <- unique(rbind(selected[,.(genus,gene_id)],data.table(genus="Faecalibacterium",gene_id="ENTREZ:3569")))
get_ranks <- function(x) apply(x,2,rank,ties.method="average")
cor_rank <- function(x,y) crossprod(scale(x),scale(y))/(nrow(x)-1)
do_one <- function(d) {
  a <- read(file.path("matrices",d,"abundance.tsv"))
  e <- read(file.path("matrices",d,"expression.tsv.gz"))
  fit <- get_fit(d)
  ids <- names(a)[-1]
  stopifnot(identical(ids,names(e)[-(1:2)]))
  microbes <- t(as.matrix(a[,-1]))
  colnames(microbes) <- a$genus
  x <- t(as.matrix(e[,..ids]))
  n <- nrow(x)
  # Half of each genus's smallest measured nonzero value replaces zeros only.
  # CLR is relative to the geometric mean over eligible genera in that dataset.
  replaced <- apply(microbes,2,function(z) {z[z==0] <- min(z[z>0])/2;z})
  clr <- log(replaced)-rowMeans(log(replaced))
  save_tab(data.table(genus=a$genus,as.data.table(t(clr))),file.path("matrices",d,"abundance_clr.tsv"))
  clr_rho <- cor_rank(get_ranks(x),get_ranks(clr))
  clr_p <- 2*pt(-abs(clr_rho)*sqrt((n-2)/pmax(0,1-clr_rho^2)),n-2)
  clr_q <- matrix(p.adjust(c(clr_p),"BH"),ncol(x))
  key <- ifelse(fit$genes$comparable,e$gene_id,NA_character_)
  tested <- copy(disc)
  idx <- cbind(match(tested$gene_id,key),match(tested$genus,a$genus))
  tested[, `:=`(dataset=d,raw_rho=fit$rho[idx],clr_rho=clr_rho[idx],clr_p=clr_p[idx],clr_q_screen=clr_q[idx])]
  if (d!="TCGA") tested[!is.na(clr_p),clr_q_validation:=p.adjust(clr_p,"BH")]
  save_tab(tested,paste0("sensitivity/",d,"_logratio.tsv"))
  subset <- copy(lead)
  pairs <- cbind(match(subset$gene_id,key),match(subset$genus,a$genus))
  subset[, `:=`(dataset=d,gene=e$gene[pairs[,1]],rho=fit$rho[pairs],q=fit$q[pairs],
     partial_rho=fit$adj$rho[pairs],partial_q=fit$adj$q[pairs],clr_rho=clr_rho[pairs],clr_q=clr_q[pairs])]
  plot_data <- rbindlist(lapply(seq_len(nrow(subset)),function(i) {
    if (anyNA(pairs[i,])) return(NULL)
    data.table(dataset=d,sample=ids,genus=subset$genus[i],gene=subset$gene[i],
      abundance=microbes[,pairs[i,2]],expression=x[,pairs[i,1]])
  }))
  save_tab(plot_data,paste0("work/",d,"_points.tsv"))
  # Mann-Whitney two-sided normal approximation, continuity and tie corrected.
  third <- n%/%3
  same <- rbindlist(lapply(original,function(m) {
    ix <- order(microbes[,m])
    high <- tail(ix,third)
    low <- head(ix,third)
    y <- x[c(high,low),,drop=FALSE]
    ranks <- get_ranks(y)
    v <- colSums((ranks-(2*third+1)/2)^2)*third^2/(2*third*(2*third-1))
    diff <- colSums(ranks[seq_len(third),,drop=FALSE])-third*(2*third+1)/2
    p <- ifelse(v==0,1,2*pnorm(-pmax(0,abs(diff)-.5)/sqrt(v)))
    j <- match(m,fit$genera)
    rho <- fit$rho[,j]
    data.table(dataset=d,genus=m,gene=e$gene,gene_id=e$gene_id,
       mean_difference=colMeans(x[high,,drop=FALSE])-colMeans(x[low,,drop=FALSE]),
       rank_p=p,rank_q=p.adjust(p,"BH"),rho,continuous_q=p.adjust(fit$p[,j],"BH"))
  }))
  save_tab(same,paste0("prior/",d,"_same_inputs.tsv.gz"))
  list(lead=subset,comparison=same[,.(genes=.N,high_low=sum(rank_q<.05),continuous=sum(continuous_q<.05),
    overlap=sum(rank_q<.05 & continuous_q<.05),same_sign_overlap=sum(rank_q<.05 & continuous_q<.05 & mean_difference*rho>0)),by=.(dataset,genus)])
}
large <- c("TCGA","AC_ICAM_16S","AC_ICAM_WGS","AC_ICAM_16S_matched")
res <- lapply(large,do_one)
controls <- rbindlist(lapply(res,"[[","lead"))
save_tab(controls,"sensitivity/lead_pairs.tsv")
comparison <- rbindlist(lapply(res,"[[","comparison"))
save_tab(comparison,"prior/same_input_summary.tsv")
print(comparison)
print(controls[gene %in% c("IL6","AIFM3","WNT2B") & genus!="Fusicatenibacter"])
# A short handoff table preserves the difference between screening and follow-up q values.
shortlist <- selected[,.(genus,gene,gene_id,TCGA_rho,TCGA_q,AC_16S_rho=rho,
  AC_16S_screen_q=q_screen,AC_16S_validation_q=q_validation,AC_16S_adjusted_rho=adjusted,
  AC_16S_adjusted_validation_q=adjusted_validation_q)]
for (d in large) {
  z <- controls[dataset==d,.(genus,gene_id,raw=rho,clr_rho,clr_q)]
  setnames(z,3:5,paste0(d,c("_raw","_clr_rho","_clr_screen_q")))
  shortlist <- merge(shortlist,z,by=c("genus","gene_id"),all.x=TRUE,sort=FALSE)
}
shortlist[, c("TCGA_raw","AC_ICAM_16S_raw"):=NULL]
save_tab(shortlist[order(AC_16S_validation_q)],"validation/primary_shortlist.tsv")

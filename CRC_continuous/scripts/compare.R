suppressPackageStartupMessages(library(data.table))
out <- normalizePath(commandArgs(trailingOnly=TRUE)[1])
read <- function(path) {
  file <- file.path(out,path)
  if (endsWith(path,".gz")) return(fread(cmd=paste("gzip -dc",shQuote(file)),sep="\t",quote=""))
  fread(file,sep="\t",quote="")
}
save_tab <- function(x,name) {
  dest <- file.path(out,name)
  dir.create(dirname(dest),recursive=TRUE,showWarnings=FALSE)
  fwrite(x,dest,sep="\t",quote=FALSE,na="NA")
}
get_fit <- function(d) readRDS(file.path(out,"work",paste0(d,".rds")))
cov <- read("qc/genera.tsv")
ds <- unique(cov$dataset)
original <- unique(cov[original==1,genus])
focus <- fread("CRC_three_cohort_comparison/downloads/Aim1_drivers.tsv")
overall <- rbindlist(lapply(ds,function(d) read(paste0("work/",d,"_summary.tsv"))))
save_tab(overall,"by_genus.tsv")
summary <- overall[,.(n=first(n),genera=.N,genes=first(genes),pairs=sum(genes),hits=sum(hits),
                       adjusted_hits=sum(adjusted_hits),genera_with_hits=sum(hits>0)),by=dataset]
save_tab(summary,"overview.tsv")
print(summary)
save_tab(dcast(cov,genus~dataset,value.var="status",fill="absent"),"qc/genus_coverage.tsv")
save_tab(cov[original==1],"qc/original_genera.tsv")
aim <- rbindlist(lapply(ds,function(d) read(paste0("drivers/",d,".tsv.gz"))))
aim <- merge(aim,focus[,.(gene_id,Aim1_modules)],by="gene_id",all.x=TRUE)
save_tab(aim[,.(tested_genes=uniqueN(gene_id),all_pairs=.N,all_hits=sum(q_all_genera_drivers<.05),
   original_pairs=sum(!is.na(q_original_drivers)),original_hits=sum(q_original_drivers<.05,na.rm=TRUE)),
   by=dataset],"drivers/summary.tsv")
frame <- CJ(dataset=ds,genus=original,gene_id=focus$gene_id)
frame <- merge(frame,focus[,.(gene_id,driver=gene)],by="gene_id")
focus_results <- merge(frame,aim,by=c("dataset","genus","gene_id"),all.x=TRUE)
focus_results <- merge(focus_results,cov[original==1,.(dataset,genus,status)],by=c("dataset","genus"))
focus_results[status=="eligible" & is.na(p),status:="gene unavailable or filtered"]
save_tab(focus_results,"drivers/original_by_driver.tsv")
print(focus_results[driver=="IL6" & genus=="Faecalibacterium",.(dataset,rho,p,q_screen,q_original_drivers)])
compare_old <- function(d) {
  path <- paste0("prior/",d,".tsv.gz")
  if (!file.exists(file.path(out,path))) return(NULL)
  z <- read(path)
  z[,.(old_genes=.N,common=sum(!is.na(rho)),previous_hits=sum(FDR<.05),
       previous_hits_eligible=sum(FDR<.05 & !is.na(rho)),
       continuous_per_genus_hits=sum(q_genus<.05,na.rm=TRUE),
       continuous_screen_hits=sum(q_screen<.05,na.rm=TRUE),
       same_sign_significant_both_per_genus=sum(FDR<.05 & q_genus<.05 & rho*log2FC_high_minus_low>0,na.rm=TRUE),
       direction_fraction=mean(rho*log2FC_high_minus_low>0 & !is.na(rho),na.rm=TRUE) * .N/sum(!is.na(rho)),
       prior_hits_same_direction=sum(FDR<.05 & rho*log2FC_high_minus_low>0,na.rm=TRUE)),
       by=.(dataset,genus)]
}
old <- rbindlist(lapply(ds,compare_old))
save_tab(old,"prior/comparison.tsv")
print(old[dataset=="TCGA"])
ref <- get_fit("TCGA")
selected <- which(ref$q<.05 & ref$genes$comparable, arr.ind=TRUE)
discoveries <- data.table(gene_id=ref$genes$gene_id[selected[,1]],gene=ref$genes$gene[selected[,1]],
                           genus=ref$genera[selected[,2]],TCGA_rho=ref$rho[selected],TCGA_q=ref$q[selected],
                           TCGA_adjusted=ref$adj$rho[selected],TCGA_adjusted_q=ref$adj$q[selected])
save_tab(discoveries[order(TCGA_q)],"validation/discoveries.tsv")
validate <- function(d) {
  fit <- get_fit(d)
  z <- copy(discoveries)
  z[,dataset:=d]
  gene_key <- ifelse(fit$genes$comparable,fit$genes$gene_id,NA_character_)
  ix <- cbind(match(z$gene_id,gene_key),match(z$genus,fit$genera))
  z[, `:=`(rho=fit$rho[ix],p=fit$p[ix],q_screen=fit$q[ix])]
  z[,coverage:=fifelse(is.na(ix[,2]),"genus unavailable or filtered",
              fifelse(is.na(ix[,1]),"gene unavailable or filtered","tested"))]
  z[coverage=="tested",q_validation:=p.adjust(p,"BH")]
  z[,same_direction:=rho*TCGA_rho>0]
  z[,supported:=!is.na(q_validation) & q_validation<.05 & same_direction]
  if (!is.null(fit$adj)) {
    z[, `:=`(adjusted=fit$adj$rho[ix],adjusted_p=fit$adj$p[ix])]
    z[coverage=="tested",adjusted_validation_q:=p.adjust(adjusted_p,"BH")]
  }
  i <- which(ref$genes$comparable & ref$genes$gene_id %in% gene_key)
  k <- match(ref$genes$gene_id[i],gene_key)
  shared <- intersect(ref$genera,fit$genera)
  per <- rbindlist(lapply(shared,function(m) {
    x <- ref$rho[i,match(m,ref$genera)]
    y <- fit$rho[k,match(m,fit$genera)]
    data.table(dataset=d,genus=m,common_genes=length(i),
      concordance=mean((x*y)[x*y!=0]>0),rho_pattern=cor(x,y,method="spearman"))
  }))
  save_tab(per,paste0("validation/",d,"_patterns.tsv"))
  z
}
v <- rbindlist(lapply(ds[-1],validate),fill=TRUE)
setorder(v,dataset,q_validation,na.last=TRUE)
save_tab(v,"validation/all_discovery_pairs.tsv")
save_tab(v[supported==TRUE],"validation/same_direction.tsv")
score <- v[,.(discoveries=.N,tested=sum(!is.na(p)),same_direction=sum(same_direction,na.rm=TRUE),
      supported=sum(supported),opposite_significant=sum(!same_direction & q_validation<.05,na.rm=TRUE),
      both_screens=sum(same_direction & q_screen<.05,na.rm=TRUE)),by=dataset]
print(score)
save_tab(score,"validation/summary.tsv")
print(v[dataset=="AC_ICAM_16S" & supported==TRUE, .N,by=genus][order(-N)])
print(head(v[dataset=="AC_ICAM_16S" & supported==TRUE,.(genus,gene,TCGA_rho,rho,q_validation)],8))
# Within-patient assay comparison using identical RNA samples and shared features.
a16 <- read("matrices/AC_ICAM_16S_matched/abundance.tsv")
wgs <- read("matrices/AC_ICAM_WGS/abundance.tsv")
stopifnot(identical(names(a16),names(wgs)))
s16 <- get_fit("AC_ICAM_16S_matched")
sw <- get_fit("AC_ICAM_WGS")
stopifnot(identical(s16$genes,sw$genes))
mat <- rbindlist(lapply(intersect(a16$genus,wgs$genus),function(m) {
  x <- as.numeric(a16[genus==m,-1])
  y <- as.numeric(wgs[genus==m,-1])
  test <- cor.test(x,y,method="spearman",exact=FALSE)
  a <- s16$rho[,match(m,s16$genera)]
  b <- sw$rho[,match(m,sw$genera)]
  data.table(genus=m,n=length(x),abundance_rho=unname(test$estimate),p=test$p.value,
    expression_pattern_rho=cor(a,b,method="spearman"),same_sign=mean(a[a*b!=0]*b[a*b!=0]>0))
}))
mat[,q:=p.adjust(p,"BH")]
save_tab(mat,"sensitivity/matched_assays.tsv")
print(mat[genus %in% original])

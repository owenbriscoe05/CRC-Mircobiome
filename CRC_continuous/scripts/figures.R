library(data.table)
library(ggplot2)
out <- normalizePath(commandArgs(trailingOnly=TRUE)[1])
fig <- file.path(out,"figures")
dir.create(fig,showWarnings=FALSE)
read <- function(path) fread(file.path(out,path),sep="\t")
ink <- "#152F40"
teal <- "#006E67"
orange <- "#B34A2B"
slate <- "#536878"
muted <- "#9BABB6"
pal <- c(teal,orange)
base <- theme_minimal(base_size=15,base_family="Arial") +
  theme(text=element_text(color=ink),axis.text=element_text(color=slate,size=13),
    axis.title=element_text(size=14),panel.grid.minor=element_blank(),
    panel.grid.major=element_line(colour="#DFE6E8",linewidth=.35),
    legend.position="top",legend.justification="left",legend.title=element_blank(),
    legend.margin=margin(0,0,4,0),strip.text=element_text(size=15,face="bold",color=ink),
    panel.spacing=grid::unit(15,"pt"),plot.margin=margin(6,9,5,6))
saveplot <- function(p,file,w,h) {
  ragg::agg_png(file.path(fig,paste0(file,".png")),width=w,height=h,units="in",res=190,background="white")
  print(p+base+theme(plot.background=element_rect(fill="white",colour=NA)))
  dev.off()
}
v <- read("validation/all_discovery_pairs.tsv")[dataset=="AC_ICAM_16S" & coverage=="tested"]
v[,group:=factor(ifelse(q_validation>=.05,"Other pairs",ifelse(same_direction,"Same direction","Opposite direction")),
    levels=c("Same direction","Opposite direction","Other pairs"))]
p <- ggplot(v[order(-as.integer(group))],aes(TCGA_rho,rho,color=group))+
  geom_hline(yintercept=0,colour=muted)+geom_vline(xintercept=0,colour=muted)+
  geom_point(aes(size=group),alpha=.87)+
  scale_color_manual(values=c(teal,orange,"#BECBD2"))+
  scale_size_manual(values=c(3.1,3.1,1.65))+
  labs(x="TCGA rank correlation",y="AC-ICAM 16S rank correlation")
saveplot(p,"discovery_validation",6.9,4.35)
large <- c("TCGA","AC_ICAM_16S","AC_ICAM_16S_matched","AC_ICAM_WGS")
points <- rbindlist(lapply(large,function(d)read(paste0("work/",d,"_points.tsv"))))
points[,cohort:=factor(dataset,levels=large,labels=c("TCGA","AC-ICAM 16S","Matched 16S","AC-ICAM WGS"))]
points[,pair:=paste(genus,gene,sep="  /  ")]
points[,abundance_rank:=100*(rank(abundance)-.5)/.N,by=.(pair,cohort)]
points[,expression_rank:=100*(rank(expression)-.5)/.N,by=.(pair,cohort)]
panels <- function(dat,form,clr=teal) {
  a <- dat[,.(rho=cor(abundance,expression,method="spearman")) ,by=.(pair,cohort)]
  ggplot(dat,aes(abundance_rank,expression_rank))+
   geom_point(colour=clr,size=1.05,alpha=.42)+
   geom_smooth(method="lm",formula=y~x,linewidth=.9,color=ink,se=FALSE)+
   geom_text(data=a,aes(x=0,y=114,label=sprintf("ρ = %+.3f",rho)),inherit.aes=FALSE,
      hjust=0,size=5,colour=ink,fontface="bold",family="Arial")+
   scale_x_continuous(breaks=c(0,25,50,75,100))+
   scale_y_continuous(breaks=c(0,50,100))+
   labs(x="Bacterial abundance percentile",y="Gene expression percentile")+form
}
t <- points[dataset %in% large[1:2] & ((gene=="WNT2B" & genus=="Parabacteroides") | gene=="AIFM3")]
t[,pair:=factor(gene,levels=c("WNT2B","AIFM3"))]
saveplot(panels(t,facet_grid(pair~cohort)),"leading_pairs",7.1,4.8)
il <- points[gene=="IL6" & cohort!="Matched 16S"]
il[,cohort:=factor(cohort,labels=c("TCGA   ·   364 tumors","AC-ICAM 16S   ·   246","AC-ICAM WGS   ·   167"))]
saveplot(panels(il,facet_wrap(~cohort,nrow=1)),"IL6_Faecalibacterium",11.75,3.55)
# A companion figure keeps observed units, including exact zeros, visible.
p <- ggplot(il,aes(100*abundance,expression))+
 geom_point(color=teal,size=1.25,alpha=.45)+facet_wrap(~cohort,scales="free",nrow=1)+
 labs(x="Faecalibacterium relative abundance (%)",y="IL6 expression (cohort log2 scale)")
saveplot(p,"IL6_observed",11.8,3.9)
mat <- read("sensitivity/matched_assays.tsv")
mat[,highlight:=genus %in% c("Faecalibacterium","Bacteroides","Fusobacterium")]
p <- ggplot(mat,aes(abundance_rho,expression_pattern_rho))+
 geom_hline(yintercept=0,color=muted)+geom_vline(xintercept=0,color=muted)+
 geom_point(aes(color=highlight),size=3.6)+scale_color_manual(values=c("#A4B4BE",teal),guide="none")+
 labs(x="Agreement in abundance across tumors (ρ)",y="Agreement in gene correlations (ρ)")
saveplot(p,"matched_assays",6.25,4.2)
s <- read("prior/same_input_summary.tsv")[dataset %in% large[c(1,2,4)] & genus!="Bacteroides"]
s[,label:=paste(factor(dataset,levels=large[c(1,2,4)],labels=c("TCGA","16S","WGS")),genus,sep="   /   ")]
s[,label:=factor(label,levels=rev(label))]
p <- ggplot(s,aes(y=label))+
 geom_segment(aes(x=high_low,xend=continuous,yend=label),color="#ADBFC6",linewidth=1.3)+
 geom_point(aes(x=high_low,colour="High vs. low"),size=3.8)+
 geom_point(aes(x=continuous,colour="Continuous"),size=3.4,shape=17)+
 scale_color_manual(values=c("High vs. low"=orange,"Continuous"=teal),breaks=c("High vs. low","Continuous"))+
 labs(x="Genes passing the 5% FDR threshold for each genus",y=NULL)
saveplot(p,"method_comparison",8.2,4.1)
a <- read("qc/genera.tsv")[dataset %in% large[c(1,2,4)]]
k <- a[status=="eligible",.(n=uniqueN(dataset)),by=genus][n==3,genus]
a <- a[genus %in% k]
a[,cohort:=factor(dataset,levels=large[c(1,2,4)],labels=c("TCGA","16S","WGS"))]
p <- ggplot(a,aes(cohort,reorder(genus,prevalence),fill=prevalence))+
  geom_tile(color="white",linewidth=1)+geom_text(aes(label=sprintf("%.0f%%",100*prevalence),
   color=prevalence>.60),size=4)+scale_color_manual(values=c(ink,"white"),guide="none")+
  scale_fill_gradient(low="#EDF6F5",high=teal,limits=c(.2,1),guide="none")+
  labs(x=NULL,y=NULL)+scale_x_discrete(position="top")
saveplot(p,"shared_coverage",6.4,max(5,.29*length(k)+.75))
cat("shared genera",length(k),"median paired",median(mat$abundance_rho),"\n")

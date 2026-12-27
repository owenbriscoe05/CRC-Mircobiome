# Standalone scientific figures using base R; no downloaded R packages needed.
args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
here <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
out <- if (length(args)) normalizePath(args[1]) else file.path(here, "results")
figures <- file.path(out, "figures")
dir.create(figures, showWarnings = FALSE, recursive = TRUE)
read_tsv <- function(name) read.delim(file.path(out, name), check.names = FALSE,
                                     stringsAsFactors = FALSE, na.strings = "NA")
studies <- c("GSE95132", "GSE104836", "GSE50760", "GSE137327")
microbes <- c("Fusobacterium", "Bacteroides", "Faecalibacterium")
summary <- read_tsv("comparison_summary.tsv")
signature <- read_tsv("signature_tests.tsv")
scores <- read_tsv("signature_sample_scores.tsv")

scatter_figure <- function(experiment) {
  data <- read_tsv(file.path(experiment, "all_shared_gene_effects.tsv"))
  par(mfrow = c(4, 3), mar = c(3.4, 3.6, 2.9, 0.6), oma = c(1, 1, 3, 0),
      cex.axis = 0.72, cex.lab = 0.8)
  for (study in studies) for (microbe in microbes) {
    d <- data[data$study == study & data$microbe == microbe, ]
    s <- summary[summary$experiment == experiment & summary$study == study & summary$microbe == microbe, ]
    if (!nrow(d)) {
      plot.new()
      title(paste(study, microbe, sep = " / "), cex.main = 0.8)
      text(0.5, 0.55, gsub("_", " ", s$status), cex = 0.85)
      text(0.5, 0.38, paste(s$matched_tumors, "tumors;", s$n_per_group, "per group"), cex = 0.8)
      next
    }
    smoothScatter(d$TCGA_log2FC, d$GEO_log2FC, nrpoints = 0, nbin = 160,
                  xlab = "", ylab = "",
                  main = paste(study, microbe, sep = " / "), cex.main = 0.8,
                  colramp = colorRampPalette(c("white", "#a6cee3", "#1f78b4", "#08306b")))
    abline(h = 0, v = 0, col = "#777777", lty = 3)
    selected <- d$TCGA_FDR < 0.05
    points(d$TCGA_log2FC[selected], d$GEO_log2FC[selected], pch = 1, cex = 0.27, col = "#d95f02")
    mtext("TCGA effect", side = 1, line = 2, cex = 0.65)
    mtext("GEO effect", side = 2, line = 2.2, cex = 0.65)
    mtext(sprintf("n=%s; r=%.2f; rho=%.2f", nrow(d), s$effect_Pearson_r, s$effect_Spearman_rho),
          side = 3, line = 0.15, cex = 0.65)
  }
  mtext(paste("TCGA vs GEO:", gsub("_", " ", experiment)), outer = TRUE, line = 1.2, cex = 1.1, font = 2)
  mtext("Blue: all shared genes. Orange circles: TCGA FDR < 0.05. Correlations are descriptive.",
        outer = TRUE, side = 1, line = 0, cex = 0.75)
}

for (experiment in c("exact_names", "source_ids")) {
  pdf(file.path(figures, paste0(experiment, "_effects.pdf")), width = 11, height = 12, useDingbats = FALSE)
  scatter_figure(experiment)
  dev.off()
  png(file.path(figures, paste0(experiment, "_effects.png")), width = 2200, height = 2400, res = 180)
  scatter_figure(experiment)
  dev.off()
}

signature_figure <- function() {
  par(mfrow = c(2, 2), mar = c(4, 4, 4, 1), oma = c(1, 0, 3, 0))
  for (experiment in c("exact_names", "source_ids")) for (study in c("GSE104836", "GSE137327")) {
    d <- scores[scores$experiment == experiment & scores$study == study, ]
    s <- signature[signature$experiment == experiment & signature$study == study &
                   signature$microbe == "Faecalibacterium", ]
    group <- factor(d$group, levels = c("low", "middle", "high"))
    boxplot(d$signature_score ~ group, outline = FALSE, col = c("#d9eaf5", "#eeeeee", "#f8d8bf"),
            ylab = "Mean signed gene z-score", xlab = "Faecalibacterium abundance group",
            main = paste(study, gsub("_", " ", experiment), sep = " / "), cex.main = 0.85)
    offsets <- rep(c(-0.1, 0, 0.1), length.out = nrow(d))
    points(as.numeric(group) + offsets, d$signature_score, pch = 21, bg = "#34495e", cex = 1.1)
    abline(h = 0, lty = 3, col = "#777777")
    mtext(sprintf("%s genes; exact p=%.3f; BH q=%.3f", s$TCGA_FDR_genes_scored,
                  s$two_sided_exact_permutation_p, s$BH_across_signature_tests), side = 3, line = 0.3, cex = 0.8)
  }
  mtext("Fixed TCGA Faecalibacterium signature in GEO tumors", outer = TRUE, line = 1, font = 2)
  mtext("Genes and directions selected in TCGA only; no pathway database used.", outer = TRUE, side = 1, line = 0, cex = 0.8)
}
pdf(file.path(figures, "Faecalibacterium_signature.pdf"), width = 11, height = 8, useDingbats = FALSE)
signature_figure()
dev.off()
png(file.path(figures, "Faecalibacterium_signature.png"), width = 2200, height = 1600, res = 180)
signature_figure()
dev.off()
writeLines(capture.output(sessionInfo()), file.path(out, "R_session_info.txt"))
cat("Saved six plot files to", figures, "\n")

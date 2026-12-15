# Rscript --vanilla benchmarks/readme_figure.R (requires ggplot2)
# Draw both GitHub themes from paired medians; never divide rounded bar labels.
library(ggplot2)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))))
d <- read.delim(file.path(here, "results/assays_table.tsv"), check.names = FALSE)
d <- subset(d, cache == "gnomAD AF>=1%" &
              (!startsWith(annotator, "fastVEP") | miss_width == ifelse(assay == "panel", "65 kb", "1 kb")))
stopifnot(nrow(d) == 12, all(table(d$assay, d$annotator) == 1))
d$y <- match(sub(" [0-9].*$", "", d$annotator), c("fastVEP", "vep-rs", "SnpEff", "Ensembl VEP"))
d$assay <- factor(d$assay, c("panel", "wes", "wgs"),
                  c("Gene panel   ·   270 variants", "Exome   ·   82k variants", "Genome   ·   4.8M variants"))
d$scale <- ave(d$direct_s, d$assay, FUN = max)  # independent linear scale per assay
d$fold <- paste0(floor(d$speedup * 10 + 0.50001) / 10, "×")
d$fold[d$speedup >= 10] <- paste0(round(d$speedup[d$speedup >= 10]), "×")
bars <- rbind(transform(d, value = direct_s, arm = "Direct", row = y + .17),
              transform(d, value = cached_s, arm = "VCFcache", row = y - .17))
duration <- function(s) {
  unit <- ifelse(s < 90, "s", ifelse(s < 5400, "min", "h"))
  n <- s / c(s = 1, min = 60, h = 3600)[unit]
  paste(ifelse(n < 10, round(n, 1), round(n)), unit)
}
for (dark in c(FALSE, TRUE)) {
  ink <- if (dark) "#F2F6FB" else "#162236"
  muted <- if (dark) "#B9C4D1" else "#48576A"
  colours <- c(Direct = if (dark) "#8693A4" else "#9BA6B3",
               VCFcache = if (dark) "#4BA5FF" else "#126FCA")
  p <- ggplot(bars) +
    geom_rect(aes(xmin = 0, xmax = value / scale, ymin = row - .148,
                  ymax = row + .148, fill = arm)) +
    geom_text(aes(x = value / scale + .03, y = row, label = duration(value)),
              colour = ink, hjust = 0, size = 4) +
    geom_text(data = d, aes(y = y, label = fold), x = 1.65,
              colour = ink, fontface = "bold", size = 5.7, hjust = 1) +
    facet_wrap(~assay, nrow = 1) +
    scale_fill_manual(values = colours, name = NULL) +
    scale_y_continuous(breaks = 1:4, labels = c("fastVEP", "vep-rs", "SnpEff", "Ensembl VEP"),
                       limits = c(.55, 4.45), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, 1.67), expand = c(0, 0)) +
    labs(title = "Annotation time per sample",
         caption = paste("Median times and paired speedups across 40 genomes and their panel and exome subsets.",
                         "16 cores · 8–11 sources · gnomAD ≥1% blueprint · fastVEP: 1 kb miss blocks for exome and genome.",
                         sep = "\n")) +
    theme_void(base_size = 14) +
    theme(text = element_text(colour = ink),
          axis.text.y = element_text(colour = ink, hjust = 1, margin = margin(r = 10)),
          strip.text = element_text(colour = ink, face = "bold", hjust = 0, margin = margin(b = 8)),
          plot.title = element_text(face = "bold", size = 21),
          plot.caption = element_text(colour = muted, size = 12, hjust = 0, margin = margin(t = 10)),
          plot.title.position = "plot", plot.caption.position = "plot",
          legend.position = "top", legend.justification = "left",
          panel.spacing = grid::unit(20, "pt"), plot.margin = margin(12, 12, 12, 12))
  filename <- if (dark) "vcfcache_speedup_dark.png" else "vcfcache_speedup.png"
  ggsave(file.path(here, "..", "docs", filename), p, width = 13, height = 6.1,
         dpi = 180, bg = "transparent", device = grDevices::png, type = "cairo")
}

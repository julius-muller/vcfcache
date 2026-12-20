# Rscript --vanilla plot.R <directory containing paired.tsv>
library(ggplot2)
folder <- commandArgs(trailingOnly = TRUE)[1]
x <- read.delim(file.path(folder,"paired.tsv"), stringsAsFactors=FALSE)
x$assay <- factor(x$assay, c("smoke","panel","wes","wgs"),
                  c("Panel control (one run)","Panel","Exome","Genome"))
# Reduce repeats within genomes first. Keep both CPU families separate.
med <- aggregate(cbind(standalone,bash,nextflow,split_ratio,nextflow_ratio,total_ratio) ~
                   assay + cluster + sample, data=x, FUN=median)
stack_measures <- function(columns, labels) {
    long <- do.call(rbind, lapply(seq_along(columns), function(i) {
        data.frame(med[c("assay","cluster","sample")], value=med[[columns[i]]], mode=labels[i])
    }))
    long$mode <- factor(long$mode, labels)
    long
}
base <- theme_classic(base_size=12) +
    theme(strip.background=element_blank(),strip.text=element_text(face="bold"),
          legend.position="bottom", panel.spacing=grid::unit(1.3,"lines"),
          axis.line=element_line(colour="#687682",linewidth=.35))
colours <- c("#126386","#b04c22","#307a58")
times <- stack_measures(c("standalone","bash","nextflow"), c("Standalone","Split Bash","Nextflow"))
p <- ggplot(times, aes(mode, value, group=sample,colour=sample)) +
    geom_line(linewidth=.65) + geom_point(size=2.7) +
    facet_grid(assay ~ cluster, scales="free_y") + scale_colour_manual(values=colours) +
    scale_y_continuous(limits=c(0,NA),expand=expansion(mult=c(0,.1))) +
    labs(x=NULL,y="Elapsed time per sample (seconds)", colour=NULL) + base
ggsave(file.path(folder,"runtime.png"),p,width=9,height=1.95*length(unique(med$assay))+1.6,dpi=320,bg="white")
ratios <- stack_measures(c("split_ratio","nextflow_ratio","total_ratio"),
                         c("Bash / standalone","Nextflow / Bash","Nextflow / standalone"))
p <- ggplot(ratios, aes(100*(value-1),mode,colour=sample)) +
    geom_vline(xintercept=0,colour="#89949b",linetype="dashed") +
    geom_point(size=2.7, position=position_dodge(width=.5)) +
    facet_grid(assay ~ cluster) + scale_colour_manual(values=colours) +
    labs(x="Change in runtime (%)    ·    positive = slower",y=NULL,colour=NULL) + base
ggsave(file.path(folder,"overhead.png"),p,width=9,height=1.75*length(unique(med$assay))+1.6,dpi=320,bg="white")

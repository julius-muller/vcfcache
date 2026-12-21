# Rscript --vanilla figure.R <directory with dev.tsv and prod.tsv>
library(ggplot2)
library(grid)
# Optional second argument: fresh output folder for the journal layout.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2)
input <- args[1]
journal <- length(args) == 2
out <- if (journal) args[2] else input
if (journal) {
  stopifnot(normalizePath(input) != normalizePath(out, mustWork = FALSE))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
}
x <- do.call(rbind, lapply(c("dev","prod"),function(site)
  read.delim(file.path(input,paste0(site,".tsv")),quote="",stringsAsFactors=FALSE)))
# No inferred times, no missing cells and no silently pooled technical repeats.
stopifnot(nrow(x)==72, all(x$status=="PASS"), !anyNA(x),
          all(x$host!="sl-w5"), all(table(x$site,x$tool,x$assay)==3),
          all(table(x$sample,x$tool,x$assay)==1),
          all(table(x$order,x$tool,x$assay)==1),
          all(x$direct>0 & x$standalone>0 & x$cached>0),
          all(x$hits+x$misses==x$records),all(x$hits>0 & x$misses>0))
for (g in split(x,list(x$sample,x$assay))) {
  stopifnot(nrow(g)==4, length(unique(g$input_sha256))==1,
            length(unique(g$site))==1,length(unique(g$records))==1)
}
if (journal) {
  # Verify both cached arms independently before plotting this frozen dataset.
  hgnc <- 0
  for (i in seq_len(nrow(x))) {
    counts <- jsonlite::fromJSON(x$comparison[i])
    stopifnot(setequal(names(counts), c("C", "S")))
    for (arm in counts) {
      allowed <- c("INFO_order", "identical", if (x$tool[i]=="vep116") "HGNC_ID")
      stopifnot(all(names(arm) %in% allowed), sum(unlist(arm)) == x$records[i])
    }
    hgnc <- hgnc + sum(counts$C$HGNC_ID)
    stopifnot(identical(counts$C, counts$S))
  }
  totals <- aggregate(records ~ tool, x, sum)
  stopifnot(hgnc == 1373, all(totals$records == 30344548))
  batch <- read.delim(file.path(input, "paired.tsv"))
  flows <- read.delim(file.path(input, "workflows.tsv"))
  resume <- read.delim(file.path(input, "resume.tsv"))
  stopifnot(all(table(batch$cluster,batch$sample)==1), nrow(batch)==18,
            all(batch$records==batch$identical+batch$hgnc+batch$clin_order+batch$info_order),
            all(tapply(batch$hgnc,batch$cluster,sum)==788),
            all(table(flows$cluster,flows$arm)==1), nrow(flows)==4,
            identical(flows$tasks,resume$total), identical(flows$cluster,resume$cluster),
            identical(flows$arm,resume$arm))
  print(reshape(flows[c("cluster","arm","elapsed_s")], idvar="cluster",
                timevar="arm", direction="wide"))
}
x$tool <- factor(x$tool,c("fastvep","veprs","snpeff","vep116"),
                 c("fastVEP","vep-rs","SnpEff + SnpSift","Ensembl VEP"))
x$assay <- factor(x$assay,c("panel","wes","wgs"),c("Panel","WES","WGS"))
stopifnot(!anyNA(x$tool),!anyNA(x$assay),length(unique(x$sample))==6)
x$speedup <- x$direct/x$cached
x$relative <- x$cached/x$standalone
x$saved_s <- x$direct-x$cached
x$hit_pct <- 100*x$hits/x$records
save.tab <- function(z,name) write.table(z,file.path(out,name),quote=FALSE,row.names=FALSE,sep="\t")
save.tab(x,"paired.tsv")
medians <- function(group) {
  aggregate(x[c("direct","cached","standalone","speedup","relative","saved_s","hit_pct")],x[group],median)
}
tab <- medians(c("assay","tool"))
save.tab(tab,"medians.tsv")
save.tab(medians(c("assay","tool","site")),"medians_by_site.tsv")
ink <- "#132D43"
teal <- "#007C72"
navy <- "#365781"
colours <- c(dev=teal,prod="#B6582D")
base <- theme_classic(base_size=10) +
  theme(axis.line=element_line(colour="#6E828E",linewidth=.28),
        axis.ticks=element_line(colour="#6E828E",linewidth=.28),
        axis.text=element_text(colour=ink),axis.title=element_text(colour=ink),
        strip.background=element_blank(),strip.text=element_text(face="bold",colour=ink),
        legend.position="bottom",legend.title=element_blank(),
        legend.key.width=unit(11,"pt"),legend.spacing.x=unit(3,"pt"),
        plot.tag=element_text(face="bold",size=14),plot.margin=margin(7,12,5,7))
# A: identical direct and cached deliverables, separate Nextflow processes.
boxes <- data.frame(x=c(1,3,5,7,3,4.35,5.7),y=c(1,1,1,1,0,0,0),
 label=c("Input VCF","Annotate all","", "Indexed VCF","Lookup","Annotate misses","Merge"),
 colour=c(ink,navy,NA,ink,teal,navy,teal))
boxes <- subset(boxes,!is.na(colour))
boxes$y[boxes$x %in% c(1,7)] <- .5
links <- data.frame(x=c(1.6,1.6,3.6,3.6,4.95,6.3),xend=c(2.4,2.4,6.4,3.75,5.1,6.4),
                    y=c(.5,.5,1,0,0,0),yend=c(1,0,.62,0,0,.35))
a <- ggplot() +
  geom_segment(data=links,aes(x=x,y=y,xend=xend,yend=yend),
    arrow=arrow(type="closed",length=unit(1.25,"mm")),colour=ink,linewidth=.38) +
  geom_rect(data=boxes,aes(xmin=x-.59,xmax=x+.59,ymin=y-.26,ymax=y+.26,fill=colour))+
  scale_fill_identity()+geom_text(data=boxes,aes(x,y,label=label),colour="white",size=2.7)+
  annotate("segment",x=c(3,3,5.7),xend=c(3,5.7,5.7),y=c(-.26,-.53,-.53),
           yend=c(-.53,-.53,-.26),colour=teal,linewidth=.45)+
  annotate("text",x=4.35,y=-.73,label="Cached annotations",size=2.65,colour=teal)+
  scale_y_continuous(breaks=c(0,1),labels=c("Cached","Direct"))+
  scale_x_continuous(expand=expansion(mult=.01))+labs(tag="A",x=NULL,y=NULL)+base+
  theme(axis.line=element_blank(),axis.ticks=element_blank(),axis.text.x=element_blank(),
        axis.text.y=element_text(face="bold"))

# B–D: same sample offsets throughout; horizontal coordinate for each
# point is always the observed metric, not jittered.
x$pos <- as.numeric(x$tool) + (as.numeric(factor(x$sample))-3.5)*.09
tab$pos <- as.numeric(tab$tool)
pointplot <- function(raw,summary,tag,label,baseline,log=TRUE) {
  g <- ggplot(raw,aes(value,pos)) +
    geom_vline(xintercept=baseline,linetype=2,linewidth=.4,colour="#8297A3")+
    geom_point(aes(colour=site,shape=site),size=1.85,alpha=.86)+
    geom_segment(data=summary,aes(xend=value,y=pos-.29,yend=pos+.29),
                 linewidth=.85,colour=ink)+
    scale_y_continuous(breaks=1:4,labels=levels(x$tool),limits=c(.5,4.5))+
    scale_colour_manual(values=colours,labels=c("Dev","Prod"))+
    scale_shape_manual(values=c(dev=16,prod=17),labels=c("Dev","Prod"))+
    facet_wrap(~assay,nrow=1,scales=if(log) "fixed" else "free_x")+
    labs(tag=tag,y=NULL,x=label)+base
  if (log) g <- g+scale_x_continuous(trans="log2",breaks=if (tag=="C") c(.25,.5,.75,1,1.25,1.5,2,3,4,6,8,16) else 2^(-5:7),
    labels=function(z) paste0(format(z,trim=TRUE,scientific=FALSE,drop0trailing=TRUE),"×"),
    guide=guide_axis(check.overlap=TRUE))
  g
}
b <- pointplot(transform(x,value=speedup),transform(tab,value=speedup),
               "B","Nextflow speedup (direct / cached)",1)
cc <- pointplot(transform(x,value=relative),transform(tab,value=relative),
                "C","Cached runtime ratio (Nextflow / standalone)",1)+theme(legend.position="none")
savings <- function(z) {
  z$value <- z$saved_s / c(1,60,3600)[as.integer(z$assay)]
  levels(z$assay) <- c("Panel (s)","WES (min)","WGS (h)")
  z
}
d <- pointplot(savings(x),savings(tab),"D","Time saved per input in Nextflow",0,FALSE)+
  theme(legend.position="none")
if (journal) {
  family <- "Lato"
  style <- theme(text=element_text(family=family, size=9), plot.tag=element_text(size=11),
                 legend.margin=margin(0,0,0,0), panel.spacing=unit(4,"mm"))
  b <- b + geom_text(data=transform(tab,value=speedup),
    aes(y=pos+.435, label=sprintf("%.2f×",value)),size=2.35,
    colour=ink, family=family, fontface="bold")
  figures <- list(
    Fig5_nextflow=list(panels=list(a+style,b+style),heights=c(39,91)),
    FigS3_workflows=list(panels=list(cc+style+theme(legend.position="bottom"),d+style),
                          heights=c(73,67)))
  export <- normalizePath("benchmarks/ggplot2/export.R", mustWork=TRUE)
  setwd(out)
  # Do not present a two-page proof as the complete manuscript figure set.
  source(export)
  quit(save="no")
}
plots <- list(A=a,B=b,C=cc,D=d)
heights <- c(1.55,2.85,2.4,2.4)
for (fmt in c("pdf","png")) {
  for (i in seq_along(plots))
    ggsave(file.path(out,paste0("S_matrix_",names(plots)[i],".",fmt)),
           plots[[i]],width=8.1,height=heights[i],dpi=600,bg="white",
           device=if(fmt=="png") "png" else cairo_pdf)
  target <- file.path(out,paste0("S_matrix.",fmt))
  if (fmt=="pdf") cairo_pdf(target,width=8.1,height=sum(heights)) else
    png(target,width=8.1,height=sum(heights),units="in",res=600,type="cairo")
  grid.newpage()
  pushViewport(viewport(layout=grid.layout(4,1,heights=unit(heights,"null"))))
  for(i in seq_along(plots))
    print(plots[[i]],vp=viewport(layout.pos.row=i,layout.pos.col=1))
  dev.off()
}
writeLines(c("# Nextflow integration across assays", "",
  "Each of six GRCh38 genomes (three KPGP, three SGDP) provided a whole genome, a Twist exome subset and an ACMG panel subset. Subsets are not independent donors. We compared three fresh invocations on the same exclusive worker per input and recipe, rotating all six execution orders. Three donors ran on each cluster; site and sample effects cannot be separated.",
  "", "All paths wrote an indexed VCF.gz to local scratch. Wall times include process startup, staging and output publication, excluding Slurm queue time, input preparation, one-time cache construction and verification. Each Nextflow run used the local executor inside Slurm. These are single-input latencies, not batched throughput. The standalone command writes an intermediate BCF before export, whereas Nextflow exchanges compressed VCFs; their ratio reflects the complete paths, not just orchestration.",
  "", "| Annotator | Assay | Direct NF (s) | Cached NF (s) | Standalone cached (s) | NF speedup | Saved (s) |",
  "|---|---|---:|---:|---:|---:|---:|",
  with(tab,sprintf("| %s | %s | %.1f | %.1f | %.1f | %.2f× | %.1f |",tool,assay,direct,cached,standalone,speedup,saved_s)),
  "", "Medians of six observations per cell, calculated after pairing. NF, Nextflow.",
  "", "![Supplementary figure](S_matrix.png)", "",
  "**Supplementary Figure.** A, routing to the annotator and restoration of cached INFO. B, direct divided by cached Nextflow elapsed time; values above one favour caching. C, cached Nextflow divided by cached standalone time; values above one favour standalone. Ratios use logarithmic axes. D, direct minus cached Nextflow time; note the different units. Points denote inputs and symbols distinguish clusters. Dark vertical ticks denote medians, dashed lines no difference. WES and WGS, whole-exome and whole-genome sequencing.",
  "", "The 1% gnomAD blueprint was annotated independently for each full recipe. fastVEP used 65 kb direct sources and 1 kb miss sources for WGS/WES, 65 kb throughout on panels. SnpEff included SnpSift; 93 ClinVar trait labels in the original SnpEff cache were restored from the source VCF to preserve UTF-8 before measurement. Comparisons against direct output, including INFO order, HGNC_ID, CLIN_SIG order and ANN warning exceptions, are recorded per path in paired.tsv."),
  file.path(out,"Supplement.md"))

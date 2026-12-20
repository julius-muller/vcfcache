# Rscript --vanilla supplement.R <collected directory> <standalone pilot paired.tsv>
library(ggplot2)
library(grid)
args <- commandArgs(TRUE)
out <- args[1]
read.both <- function(name) do.call(rbind, lapply(c("dev","prod"), function(site)
  read.delim(file.path(out,site,paste0(name,".tsv")), stringsAsFactors=FALSE)))
x <- read.both("samples")
workflow <- read.both("workflow")
tasks <- read.both("tasks")
resumes <- do.call(rbind, lapply(c("dev","prod"),function(site) {
  path <- file.path(out,site)
  status <- tail(readLines(file.path(path,"status")),1)
  data <- do.call(rbind,lapply(c("direct","cached"),function(arm) {
    trace <- function(mode) read.delim(file.path(path,paste0(arm,".",mode,".trace")))
    a <- trace("first")
    b <- trace("resume")
    stopifnot(!anyDuplicated(a$name),!anyDuplicated(b$name),setequal(a$name,b$name),
              all(a$status=="COMPLETED"),all(b$status %in% c("COMPLETED","CACHED")),
              nrow(a)==if(arm=="direct") 9 else 27)
    reused <- b$status=="CACHED"
    stopifnot(all(b$hash[reused]==a$hash[match(b$name[reused],a$name)]))
    data.frame(cluster=site,arm=arm,reused=sum(reused),total=nrow(a))
  }))
  if (all(data$reused==data$total)) stopifnot(endsWith(status,"PASS")) else
    stopifnot(status=="OUTPUTS_VALIDATED RESUME_FAILED")
  data
}))
resume.ok <- all(resumes$reused==resumes$total)
resume.text <- paste("Unchanged resume (tasks reused):",
  paste(with(resumes,sprintf("%s %s %d/%d",cluster,arm,reused,total)),collapse="; "),
  "— excluded from first-run timings.")
ref <- read.delim(args[2])
ref <- subset(ref, assay %in% c("wes","wgs"))
ref$sample <- paste(ref$assay,ref$sample,sep="_")
ref <- aggregate(standalone ~ cluster + sample, ref, median)
x <- merge(x,ref,all.x=TRUE)
x$overhead <- 100*(x$cached_s/x$standalone-1)
x$cluster <- factor(x$cluster,c("dev","prod"),c("Dev","Prod"))
x$assay <- factor(x$assay,c("wes","wgs"),c("Exome","Genome"))
stopifnot(nrow(x)==18, all(table(x$cluster,x$assay)==matrix(c(6,6,3,3),2)),
  nrow(tasks)==72, nrow(workflow)==4, !anyDuplicated(x[c("sample","cluster")]),
  all(x$records>0),all(x$misses>0),all(x$hit_rate>0),all(x$hit_rate<1),
  all(tasks$status=="COMPLETED"),all(workflow$elapsed_s>0),all(workflow$tasks %in% c(9,27)),
  all(table(x$sample)==2),sum(is.finite(x$overhead))==12,
  all(tapply(is.finite(x$overhead),list(x$cluster,x$assay),sum)==3),
  all(tapply(x$records,x$sample,function(a) length(unique(a))==1)),
  all(tapply(x$misses,x$sample,function(a) length(unique(a))==1)),
  all(x$direct_s>0),all(x$cached_s>0),all(x$speedup>0),
  all(table(workflow$cluster,workflow$arm)==1),
  all(workflow$tasks==ifelse(workflow$arm=="direct",9,27)),
  all(table(tasks$cluster)==36))
write.tab <- function(z, name) write.table(z,file.path(out,name),quote=FALSE,sep="\t",row.names=FALSE)
write.tab(x,"paired.tsv")
tab <- do.call(rbind,lapply(split(x,list(x$assay,x$cluster)),function(z) {
  data.frame(cluster=z$cluster[1],assay=z$assay[1],n=nrow(z),hit_pct=100*median(z$hit_rate),
    direct_min=median(z$direct_s)/60,cached_min=median(z$cached_s)/60,
    speedup=median(z$speedup),saved_min=median(z$saved_s)/60,
    overhead_pct=median(z$overhead,na.rm=TRUE),identical=sum(z$identical),
    records=sum(z$records),HGNC_ID=sum(z$hgnc),CLIN_SIG_order=sum(z$clin_order))
}))
tab$within_targets <- with(tab,ifelse(assay=="Genome",speedup>=8 & overhead_pct<=15,
                                      speedup>=2 & overhead_pct<=20))
write.tab(tab,"summary.tsv")
write.tab(workflow,"workflows.tsv")
write.tab(resumes,"resume.tsv")
ink <- "#243649"
blue <- "#305E89"
green <- "#007C72"
orange <- "#CD7540"
base <- theme_classic(base_size=10) +
  theme(strip.background=element_blank(),strip.text=element_text(face="bold"),
        axis.line=element_line(colour="#637688",linewidth=.3),
        plot.tag=element_text(face="bold",size=13),plot.margin=margin(7,10,7,5),
        legend.position="bottom",legend.title=element_blank(),legend.key.size=unit(11,"pt"))
# A. Logical paths; each coloured box represents one scheduler task per sample.
blocks <- data.frame(x=c(1.33,.43,1.33,2.23),y=c(1,0,0,0),
                     text=c("VEP\nall variants","Lookup","VEP\nmisses only","Merge"),
                     colour=c(blue,green,blue,green))
a <- ggplot(blocks,aes(x,y)) +
  annotate("segment",x=c(.78,1.68),xend=c(.96,1.86),y=0,yend=0,
           arrow=arrow(length=unit(1.4,"mm"),type="closed"),colour=ink) +
  geom_rect(aes(xmin=x-.34,xmax=x+.34,ymin=y-.29,ymax=y+.29,fill=colour)) +
  scale_fill_identity()+geom_text(aes(label=text),colour="white",size=3.1,lineheight=.94) +
  scale_y_continuous(breaks=c(0,1),labels=c("Cached","Direct"),limits=c(-.6,1.6)) +
  labs(tag="A",x=NULL,y=NULL)+base+theme(axis.line=element_blank(),axis.ticks=element_blank(),
    axis.text.x=element_blank(),axis.text.y=element_text(face="bold"))
# B. Each line connects two measurements of the same input on one cluster.
times <- rbind(transform(x,path="Direct",minutes=direct_s/60),transform(x,path="Cached",minutes=cached_s/60))
times$path <- factor(times$path,c("Direct","Cached"))
b <- ggplot(times,aes(path,minutes,group=sample))+
  geom_line(colour="#8B9AA7",linewidth=.5)+geom_point(aes(colour=path),size=2,show.legend=FALSE)+
  scale_colour_manual(values=c(blue,green))+facet_grid(assay~cluster,scales="free_y")+
  expand_limits(y=0)+labs(tag="B",x=NULL,y="Task runtime (min)")+base
cplot <- ggplot(x,aes(100*hit_rate,speedup,colour=cluster,shape=cluster))+
  geom_hline(yintercept=1,linetype=2,colour="#84929B")+
  geom_point(size=2.7)+scale_colour_manual(values=c(blue,orange))+
  facet_wrap(~assay)+expand_limits(y=0)+labs(tag="C",x="Variants retrieved (%)",y="Speedup vs direct (×)")+base
# D. Show non-execution time separately; do not sum overlapping tasks as batch time.
components <- c("lookup_s","miss_s","merge_s","delay_s")
parts <- do.call(rbind,lapply(components,function(k) {
   data.frame(x[c("cluster","assay")],stage=k,minutes=x[[k]]/60)
}))
parts <- aggregate(minutes~cluster+assay+stage,parts,mean)
parts$stage <- factor(parts$stage,components,c("Lookup","VEP","Merge","Delay"))
d <- ggplot(parts,aes(cluster,minutes,fill=stage))+
  geom_col(width=.62,position=position_stack(reverse=TRUE))+
  scale_fill_manual(values=c(green,blue,orange,"#B7C1CA"))+
  facet_wrap(~assay,scales="free_y")+labs(tag="D",x=NULL,y="Mean time per input (min)")+base
plots <- list(A=a,B=b,C=cplot,D=d)
for (fmt in c("png","pdf")) {
  device <- if(fmt=="pdf") cairo_pdf else "png"
  for (p in names(plots)) ggsave(file.path(out,paste0("S_NF_",p,".",fmt)),
     plots[[p]],width=4.2,height=3.3,device=device,dpi=600,bg="white")
  file <- file.path(out,paste0("S_NF.",fmt))
  if (fmt=="pdf") cairo_pdf(file,width=8.4,height=6.6) else
    png(file,width=8.4,height=6.6,units="in",res=600,type="cairo")
  grid.newpage()
  pushViewport(viewport(layout=grid.layout(2,2)))
  for (i in seq_along(plots)) print(plots[[i]],vp=viewport(layout.pos.row=ceiling(i/2),
                                                         layout.pos.col=(i-1)%%2+1))
  dev.off()
}
# Produce text only for a complete, validated campaign.
range.speed <- function(kind) paste(sprintf("%.2f",range(tab$speedup[tab$assay==kind])),collapse="–")
text <- c("# VCFcache v0.7 · Nextflow / Slurm supplement",
  "", "## Proposed main-text sentence","",
  sprintf("In a separate Nextflow experiment on two Slurm clusters, median task-level speedups with Ensembl VEP were %s× for genomes and %s× for exome subsets.",
          range.speed("Genome"),range.speed("Exome")),
  "", "## Methods","",
  paste("On each cluster we ran two independent Nextflow 25.10.2 workflows,",
        "using separate Apptainer images for VCFcache and VEP 116.3, the same full annotation recipe, eight VEP forks and five available workers.",
        "We processed three GRCh38 genomes and six Twist exome subsets from six public genomes (two KPGP, four SGDP).",
        "The three whole genomes were also represented in the exome subsets.",
        "Each input was processed once per path per cluster. The cached arm used a recipe-specific cache built on the gnomAD ≥1% blueprint.",
        "Arm order was reversed between clusters. Input preparation, cache building, validation and resume checks were excluded.",
        "Speedup is direct task time divided by the summed lookup, VEP and merge task times.",
        "Elapsed workflow time includes scheduling and publication; task durations overlap across inputs."),
  "", "## Results","",
  "| Cluster | Assay | Inputs | Direct (min) | Cached (min) | Speedup | Saved (min) |",
  "|---|---|---:|---:|---:|---:|---:|",
  with(tab,sprintf("| %s | %s | %d | %.1f | %.1f | %.2f× | %.1f |",cluster,assay,n,direct_min,cached_min,speedup,saved_min)),
  "", "Values are medians, calculated separately for each metric.",
  "", sapply(c("dev","prod"),function(site) {
    w <- subset(workflow,cluster==site)
    t <- setNames(w$elapsed_s/60,w$arm)
    sprintf("On %s, the nine-input batch took %.1f min direct and %.1f min cached (%.2f×).",site,t["direct"],t["cached"],t["direct"]/t["cached"])
  }),"",
  sapply(levels(x$cluster),function(site) {
    z <- subset(x,cluster==site)
    sprintf("On %s, %s of %s records matched exactly; %s differed in HGNC_ID, %d in CLIN_SIG order and %d in INFO order alone.",
            site,prettyNum(sum(z$identical),big.mark=","),prettyNum(sum(z$records),big.mark=","),
            sum(z$hgnc),sum(z$clin_order),sum(z$info_order))
  }),
  "", "HGNC_ID differences are consistent with the [known Ensembl VEP issue](https://github.com/Ensembl/ensembl-vep/issues/1959). No unexpected differences were detected.",
  "", resume.text,
  "", "![Workflow comparison](S_NF.png)", "",
  "**Supplementary Figure.** A, independent Slurm tasks with or without VCFcache. B, paired task runtimes; each line is one input. C, speedup against the corresponding direct VEP run; dashed line, no gain. D, mean cached task duration per input, including scheduler and task-launch delay (task duration minus execution time), not workflow wall time. WES, whole-exome sequencing subset; WGS, whole-genome sequencing.",
  "")
writeLines(text,file.path(out,"Supplement.md"))
review <- c("# VCFcache 0.7 · Decision pending", "",
  "Original timed output pairs passed concordance checks on both clusters.", "",
  resume.text,"",
  if(resume.ok) "Resume passed." else "Resume failed on the original campaign. Evaluate the separate recovery check before release.",
  "", "| Site | Assay | Task speedup | Change vs prior standalone | Target |",
  "|---|---|---:|---:|---|",
  with(tab,sprintf("| %s | %s | %.2f× | %+.1f%% | %s |",cluster,assay,speedup,overhead_pct,
                   ifelse(within_targets,"Met","Review"))),
  "", "Targets: ≥8× genome, ≥2× exome vs direct; ≤15% and ≤20% excess over prior standalone respectively.", "",
  if(all(tab$within_targets)) "Performance targets met. Review correctness and release checks before approval." else
    "At least one performance target missed. Investigate before recommending release.",
  "Overhead uses matched prior standalone runs only, three inputs per assay and cluster; storage and scheduler conditions differ. See summary.tsv.",
  "", "Check the separate [supplement](Supplement.md) for field exceptions and actual elapsed batch times.",
  "These data cover VEP 116.3 on public GRCh38 genomes and derived subsets. They do not validate VEP 110 or downstream custom ANNOVAR fields.",
  "Keep any DKFZ validation independent. No automated publication.")
writeLines(review,file.path(out,"Release-readiness.md"))

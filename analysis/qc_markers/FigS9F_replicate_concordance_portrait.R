# Export the replicate concordance panel at the revised near-square assembly size.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: Rscript SCRIPT.R ALL_GENE_SCREEN_CSV OUTPUT_DIRECTORY")
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(ggrepel)})
input <- normalizePath(args[1], mustWork=TRUE)
out <- args[2]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
x <- fread(input)
stopifnot(nrow(x)==32057L, sum(x$candidate)==12L, !anyDuplicated(x$gene_id))
checksum <- tools::md5sum(input)
cols <- c("Below expression cutoff"="#E5E7E8", "Other expressed"="#B8C0C4",
          "Left-associated"="#4E8098", "Right-associated"="#B66E76", "Habenula candidate"="#202020")
x[,category:=factor(category, levels=names(cols))]
setorder(x,category)
lab <- x[candidate==TRUE]
theme_set(theme_classic(base_size=7, base_family="Arial") + theme(
  axis.text=element_text(size=6.2, colour="#30383C"),
  axis.title=element_text(size=6.6), axis.title.x=element_text(margin=margin(t=3)),
  axis.title.y=element_text(margin=margin(r=3)),
  axis.line=element_line(linewidth=.3), axis.ticks=element_line(linewidth=.25),
  axis.ticks.length=grid::unit(1,"mm"),
  plot.title=element_text(size=8, face="bold", margin=margin(b=4)),
  plot.margin=margin(3,5,3,3), legend.position="none"))
colour_scale <- scale_colour_manual(values=cols,drop=FALSE)
h <- ggplot(x[expression_pass==TRUE],aes(rep1,rep2)) +
  geom_abline(slope=1,intercept=0,linetype="dotted",colour="#BBC1C5",linewidth=.25) +
  geom_hline(yintercept=0,colour="#778087",linewidth=.25) +
  geom_vline(xintercept=0,colour="#778087",linewidth=.25) +
  geom_point(aes(colour=category),size=.3,alpha=.45,stroke=0) +
  geom_point(data=lab,colour=cols[["Habenula candidate"]],size=.5,alpha=1,stroke=0) +
  geom_text_repel(data=lab,aes(label=symbol),colour="#202020",size=1.95,fontface="italic",
    seed=27,max.overlaps=Inf,max.iter=50000,max.time=Inf,box.padding=.25,point.padding=.12,
    min.segment.length=0,segment.colour="#747C81",segment.size=.2,force=4) +
  colour_scale + scale_x_continuous(breaks=c(-6,-3,0,3,6)) +
  scale_y_continuous(breaks=c(-6,-3,0,3,6)) +
  coord_fixed(ratio=1,xlim=c(-6,6),ylim=c(-6,6),expand=FALSE) +
  labs(title="Replicate concordance",x="Replicate 1: log₂[(R + 0.5)/(L + 0.5)]",
       y="Replicate 2: log₂[(R + 0.5)/(L + 0.5)]")
# Export the shared colour key separately for placement below the panel.
keys <- data.table(label=c("Below expression cutoff","Other expressed","Left-associated",
                          "Right-associated","Habenula candidate"),row=5:1)
legend <- ggplot(keys,aes(x=0,y=row)) + geom_point(aes(colour=label),size=1.5) +
  geom_text(aes(x=.09,label=label),hjust=0,size=2.3,family="Arial") +
  scale_colour_manual(values=cols) + coord_cartesian(xlim=c(-.035,1.1),ylim=c(.4,5.6),expand=FALSE) +
  theme_void() + theme(legend.position="none",plot.margin=margin(1,2,1,2))
save_plot <- function(p,name,w,h) {
  stem <- file.path(out,name)
  svglite::svglite(paste0(stem,".svg"),width=w/25.4,height=h/25.4);print(p);dev.off()
  grDevices::cairo_pdf(paste0(stem,".pdf"),width=w/25.4,height=h/25.4,family="Arial");print(p);dev.off()
  ragg::agg_png(paste0(stem,".png"),width=w,height=h,units="mm",res=350,background="white");print(p);dev.off()
}
save_plot(h,"FigS9F_replicate_concordance_90x86mm",90,86)
save_plot(legend,"FigS9F_legend_90x22mm",90,22)
fwrite(data.table(source=basename(input),md5=unname(checksum),n_genes=nrow(x),n_candidates=sum(x$candidate)),
       file.path(out,"FigS9F_source_manifest.csv"))
stopifnot(identical(checksum,tools::md5sum(input)))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))

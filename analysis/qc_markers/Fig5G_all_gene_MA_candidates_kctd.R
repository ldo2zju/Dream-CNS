# Main-panel MA plot from the validated screen; no gene selection is recalculated.
args <- commandArgs(TRUE)
if(length(args)!=2L) stop("Usage: Rscript SCRIPT.R ALL_GENE_SCREEN_CSV OUTPUT_DIRECTORY")
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(ggrepel)})
input <- normalizePath(args[1],mustWork=TRUE); out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
hash <- tools::md5sum(input)
x <- fread(input)
stopifnot(nrow(x)==32057L,sum(x$candidate)==12L,!anyDuplicated(x$gene_id))
cols <- c("Below expression cutoff"="#E5E7E8","Other expressed"="#B8C0C4",
          "Left-associated"="#4E8098","Right-associated"="#B66E76","Habenula candidate"="#202020")
x[,category:=factor(category,levels=names(cols))];setorder(x,category)
candidates <- x[candidate==TRUE]
refs <- x[symbol %in% c("kctd12.1","kctd12.2")]
stopifnot(nrow(refs)==2,!any(refs$candidate),all(refs$M<1))
# Targets only control text positions; point positions and data remain unchanged.
targets <- data.table(symbol=c("prkg2","iffo1a","hint3","zgc:113452","prkcq","synpr",
 "si:dkey-117i10.1","nsmfb","tac3a","irx5b","si:dkeyp-72h1.1","etv1","kctd12.1","kctd12.2"),
 tx=c(.25,1.5,2.3,3.5,5,6,3.2,6.5,6.6,8,9.5,10.5,8.3,11.4),
 ty=c(3.5,4.6,2.8,4.7,4.8,3.8,-1.9,-2.6,2.6,4.0,1.9,3.1,-1.3,-.65))
labels <- merge(rbind(candidates,refs),targets,by="symbol",sort=FALSE)
labels[,label_role:=ifelse(candidate,"Candidate","Reference comparator")]
# Two labels link to the HCR panels in Fig. 5H and 5I.
labels[,label_colour := fifelse(symbol %in% c("prkg2", "tac3a"), "#B65160",
                                fifelse(candidate, "#202020", "#314F61"))]
theme_set(theme_classic(base_family="Arial",base_size=8)+theme(
 axis.text=element_text(size=7,colour="#30383C"),axis.title=element_text(size=7.3),
 axis.line=element_line(linewidth=.3),axis.ticks=element_line(linewidth=.25),
 axis.title.x=element_text(margin=margin(t=4)),axis.title.y=element_text(margin=margin(r=4)),
 plot.margin=margin(5,5,3,3),legend.position="none"))
p <- ggplot(x,aes(A,M))+
 geom_hline(yintercept=0,colour="#68747B",linewidth=.3)+
 geom_hline(yintercept=c(-1,1),colour="#9CA5AA",linetype="dashed",linewidth=.3)+
 geom_vline(xintercept=log2(1.5),colour="#59636B",linetype="dotted",linewidth=.3)+
 geom_point(aes(colour=category),size=.3,alpha=.4,stroke=0)+
 scale_colour_manual(values=cols,drop=FALSE)+
 geom_point(data=candidates,colour="#202020",size=.65,stroke=0)+
 geom_point(data=refs,shape=23,fill="white",colour="#314F61",size=1.25,stroke=.4)+
 geom_text_repel(data=labels,aes(label=symbol),nudge_x=labels$tx-labels$A,nudge_y=labels$ty-labels$M,
   colour=labels$label_colour,family="Arial",fontface="italic",size=2.3,
   segment.colour="#7F898F",segment.size=.25,min.segment.length=0,seed=20261119,
   box.padding=.3,point.padding=.15,max.overlaps=Inf,max.time=Inf,max.iter=100000,
   force=1,force_pull=.1,xlim=c(-.5,16),ylim=c(-4.5,5.4))+
 scale_x_continuous(breaks=c(0,5,10,15))+
 scale_y_continuous(breaks=c(-4,-2,0,2,4))+
 coord_cartesian(xlim=c(-1.2,16.7),ylim=c(-4.6,5.4),expand=FALSE)+
 labs(x="Mean expression: log₂(mean CPM + 0.5)",y="Pooled LR effect: log₂[(R + 0.5)/(L + 0.5)]")
save_plot <- function(p,name,w,h){
 stem<-file.path(out,name)
 svglite::svglite(paste0(stem,".svg"),width=w/25.4,height=h/25.4);print(p);dev.off()
 grDevices::cairo_pdf(paste0(stem,".pdf"),width=w/25.4,height=h/25.4,family="Arial");print(p);dev.off()
 ragg::agg_png(paste0(stem,".png"),width=w,height=h,units="mm",res=350,background="white");print(p);dev.off()
}
save_plot(p,"Fig5G_all_gene_MA_12candidates_kctd_125x72mm",125,72)
key <- data.table(label=c("Below expression cutoff","Other expressed","Left-associated","Right-associated",
                          "Habenula candidate","Reference comparator"),
                  x=c(0,1,2,0,1,2),y=c(1,1,1,0,0,0),shape=c(16,16,16,16,16,23),
                  colour=c(cols[1:5],"#314F61"))
legend <- ggplot(key,aes(x,y))+
 geom_point(aes(shape=I(shape),colour=I(colour)),fill="white",size=1.6,stroke=.35)+
 geom_text(aes(x=x+.06,label=label),hjust=0,size=2.25,family="Arial")+
 coord_cartesian(xlim=c(-.04,2.85),ylim=c(-.45,1.45),expand=FALSE)+theme_void()+
 theme(legend.position="none",plot.margin=margin(2,2,2,2))
save_plot(legend,"Fig5G_shared_legend_125x14mm",125,14)
fwrite(labels[,.(gene_id,symbol,A,M,rep1,rep2,mean_cpm,reference_marker,right_pass,candidate,label_role,tx,ty)],
 file.path(out,"labelled_gene_source_data.csv"))
fwrite(data.table(source=basename(input),md5=unname(hash),all_genes=nrow(x),candidates=nrow(candidates),comparators=nrow(refs)),
 file.path(out,"source_manifest.csv"))
writeLines(c("72 hpf, S2 inner (L1 versus R1), two biological replicates.",
 "All 32057 genes shown. Mean CPM >= 1; right-associated: pooled log2FC >= 1 and positive effect in both replicates; left-associated uses mirrored criteria.",
 "Black filled points: 12 candidates intersecting unambiguous reference markers. Open diamonds: kctd12.1 and kctd12.2, displayed as comparators rather than selected candidates.",
 "Both kctd genes have positive LR effects but pooled log2FC < 1; they do not pass the right-associated screening threshold.",
 "No P values or significance categories are shown. Axis M pools mean normalized CPM across replicates before taking the log ratio.",
 "Export: 125 x 72 mm; labels repositioned without moving data points. Legend exported separately.",
 capture.output(sessionInfo())),file.path(out,"README_methods.txt"))
stopifnot(identical(hash,tools::md5sum(input)))

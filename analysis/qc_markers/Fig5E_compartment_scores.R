args <- commandArgs(TRUE)
if (length(args) != 2) stop("Expected score-table directory and output directory")
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
src <- args[1]
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
score <- fread(file.path(src, "sample_marker_scores.csv"))
bars <- fread(file.path(src, "inner_section_scores.csv"))
inner <- score[region %in% c("L1", "R1"), .(inner_mean = mean(score70)), by = .(replicate_id, section)]
agreement <- merge(inner, bars, by = c("replicate_id", "section"))
stopifnot(nrow(score) == 64L, nrow(agreement) == 16L,
          max(abs(agreement$inner_mean - agreement$score70)) < 1e-12)
score[,`:=`(column=match(region,c("L2","L1","R1","R2")),replicate=paste("72 hpf | Replicate",replicate_id))]
inner[,replicate:=paste("72 hpf | Replicate",replicate_id)]
lim <- ceiling(max(abs(score$score70))*10)/10
p <- ggplot(score,aes(column,section,fill=score70)) +
 geom_tile(width=.93,height=.93,colour="#BABABA",linewidth=.2) +
 geom_tile(data=inner,aes(x=5.5,y=section,fill=inner_mean),inherit.aes=FALSE,
           width=.93,height=.93,colour="#BABABA",linewidth=.2) +
 geom_text(data=inner,aes(x=5.5,y=section,label=sprintf("%.2f",inner_mean)),inherit.aes=FALSE,size=2.4) +
 geom_tile(data=score[section==2 & region %in% c("L1","R1")],fill=NA,
           colour="#D33682",linewidth=.6,width=.93,height=.93) +
 facet_wrap(~replicate,nrow=1) + coord_fixed() +
 scale_y_reverse(breaks=1:8,labels=paste0("S",1:8),expand=expansion(add=.55)) +
 scale_x_continuous(breaks=c(1:4,5.5),labels=c("L2","L1","R1","R2","Inner\nmean"),expand=expansion(add=.55)) +
 scale_fill_gradient2(low="#4E8098",mid="#F7F5F0",high="#B66E76",limits=c(-lim,lim),
                      name="Habenula-associated\nexpression score") +
 labs(x=NULL,y="AP section") +
 theme_minimal(base_size=8,base_family="Arial") +
 theme(panel.grid=element_blank(),axis.text=element_text(colour="#252525",size=7),
       strip.text=element_text(face="bold",size=8),legend.position="right",
       legend.title=element_text(size=7),legend.text=element_text(size=6.5),
       legend.key.height=grid::unit(12,"mm"),legend.key.width=grid::unit(3,"mm"),
       panel.spacing=grid::unit(5,"mm"),plot.margin=margin(4,4,4,4))
stem <- file.path(out,"Fig5E_spatial_score_70markers")
svglite::svglite(paste0(stem,".svg"),width=140/25.4,height=90/25.4);print(p);dev.off()
grDevices::cairo_pdf(paste0(stem,".pdf"),width=140/25.4,height=90/25.4,family="Arial");print(p);dev.off()
ragg::agg_png(paste0(stem,".png"),width=140,height=90,units="mm",res=300,background="white");print(p);dev.off()

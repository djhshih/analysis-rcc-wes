library(io)
library(patchwork)
library(ggplot2)
library(viridis)
library(devtools) 
load_all("~/local/opt/macni")

#---
# Function for creating log posterior heatmaps, without and with prior side by side
# for given sample
#
# set cutoff value if common colour scale between the two plots is desired
# log posteriors below cutoff become equal to cutoff value
heatmap_compare <- function(sample, cutoff = NULL, threshold = 0.5){
	ediv0 <- qread(paste0("out/", sample, "_macni_ediv0.rds"))
	ediv30 <- qread(paste0("out/", sample, "_macni_ediv30.rds"))
	ediv0.lp <- ediv0$values$lp
	ediv30.lp <- ediv30$values$lp 
	if(!is.null(cutoff)){
		ediv0.lp[which(ediv0.lp < cutoff)] <- cutoff
		ediv30.lp[which(ediv30.lp < cutoff)] <- cutoff
		col_lim <- c(cutoff, max(c(ediv0.lp, ediv30.lp)))
	} else {
		ediv0.lp <- threshold(ediv0.lp, threshold)
		ediv30.lp <- threshold(ediv30.lp, threshold)
		col_lim <- NULL
	}
	p.ediv0 <- ggplot(ediv0$values, aes(x=omega, y=psi, fill=ediv0.lp)) +
	                theme_classic() +
	                geom_tile() +
	                scale_fill_viridis(limits = col_lim) +
	                labs(y = "Ploidy", x = "Purity", fill = "Log posterior",
			     title = "Without prior") +
	                annotate("point", x = ediv0$omega, y = ediv0$psi, colour="red") 
	p.ediv30 <- ggplot(ediv30$values, aes(x=omega, y=psi, fill=ediv30.lp)) +
	                theme_classic() +
	                geom_tile() +
	                scale_fill_viridis(limits = col_lim) +
	                labs(y = "Ploidy", x = "Purity", fill = "Log posterior",
			     title = "With prior") +
	                annotate("point", x = ediv30$omega, y = ediv30$psi, colour="red")
	if(!is.null(cutoff)){
		hm <- p.ediv0 + p.ediv30 + plot_layout(guides = "collect", axes = "collect")	
		width <- 5
		height <- 3
	} else {
		hm <- p.ediv0 + p.ediv30
		width <- 7
		height <- 3
	}
	qdraw(
		hm,
		paste0("plot/", sample, "_macni_ediv0-ediv30_params.pdf"),
		width = width,
		height = height
	)
}
#---

heatmap_compare("EMR_9_KT")
heatmap_compare("EMR_9_BM")

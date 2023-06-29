sigs_decon.v2 <- readRDS("sigs_decon_v2.rds")
sigs_decon.v3 <- readRDS("sigs_decon_v3.rds")
sigs_mutsig.v2 <- readRDS("sigs_mutsignatures_v2.rds")
sigs_mutsig.v3 <- readRDS("sigs_mutsignatures_v3.rds")

# sigs_compare 
#' @description compare signature results of two approaches
#' @param sigs.1, matrix of samples by signatures 
#' @param sigs.2, matrix of samples by signatures
#' @param outfname, output file name
#' @return two PDF files,
#' one is Jensen-Shannon divergence measurement distribution among samples,
#' where lower the value corresponds to more similar results of two approaches; 
#' the other is the specific difference in signature exposures 
#' between two approaches.

sigs_compare <- function(sigs.1, sigs.2, outfname){
  library(ggplot2)
  library(ggpubr)
  library(reshape2)
  library(philentropy)
  
  samples <- rownames(sigs.1)
  
  # normalization
  sigs.1 <- sigs.1/rowSums(sigs.1)
  sigs.2 <- sigs.2/rowSums(sigs.2)
  
  # Jensen–Shannon: compare two distribution.
  # the lower jsd value indicates 
  # the more similar signature exposures produced by two methods. 
  jsd <- sapply(samples, function(this.s){
    unname(JSD(rbind(sigs.1[this.s,], 
                     sigs.2[this.s,])))
  })
  
  df <- data.frame(sample = names(jsd),
                   jsd = jsd)
  
  p1.1 <- ggplot(df, aes(x = sample, y = jsd)) +
    geom_point() + theme_bw() + 
    theme(axis.text.x = element_text(
      angle = 90,hjust = 1)) +
    labs(x = "Sample", y = "Distance") + 
    ggtitle("Jensen-Shannon Divergence")
  
  p1.2 <- ggplot(df, aes(y = jsd)) + 
    geom_boxplot() + theme_bw() + 
    labs(y = "Distance") + 
    ggtitle("Jensen-Shannon Divergence")
  
  p.jsd <- ggarrange(p1.1, p1.2, nrow = 1, widths = c(8,1))
  
  pdf(paste0(outfname,"_1.pdf"), width = 12, height = 5)
  print(p.jsd)
  dev.off()
  
  # ---
  # visualize the specific difference in signature exposures
  # sort samples based on JS distance
  samples_order <- names(sort(jsd))
  cutpoint <- which(sort(jsd)>0.1)[1]
  
  mat.1 <- sigs.1[samples_order,]
  mat.2 <- sigs.2[samples_order,]
  
  df.1 <- melt(mat.1)
  colnames(df.1) <- c("sample_id", "sigs", "expo")
  
  df.1$x <- factor(df.1$sample_id, 
                   levels = unique(df.1$sample_id))
  df.1$x <- as.numeric(df.1$x)
  
  p2.1 <- ggplot(df.1, aes(x = x, y = expo, fill = sigs)) +
    geom_bar(position = "fill", stat = "identity") + 
    theme_bw() + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()) +
    scale_x_continuous(breaks = unique(df.1$x), 
                       labels = samples_order) + 
    geom_vline(aes(xintercept=cutpoint),
               color='gray40',
               linetype='dashed')+
    labs(x = "Sample", y = "Exposure") + 
    ggtitle("deconstructSigs")
  
  #
  df.2 <- melt(mat.2)
  colnames(df.2) <- c("sample_id", "sigs", "expo")
  
  df.2$x <- factor(df.2$sample_id, 
                   levels = unique(df.2$sample_id))
  df.2$x <- as.numeric(df.2$x)
  
  p2.2 <- ggplot(df.2, aes(x = x, y = expo, fill = sigs)) +
    geom_bar(position = "fill", stat = "identity") + 
    theme_bw() + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()) +
    scale_x_continuous(breaks = unique(df.2$x), 
                       labels = samples_order) + 
    geom_vline(aes(xintercept=cutpoint),
               color='gray40',
               linetype='dashed')+
    labs(x = "Sample", y = "Exposure") + 
    ggtitle("mutSignatures")
  
  p.compare <- ggarrange(p2.1, p2.2, ncol = 1)
  
  pdf(paste0(outfname,'_2.pdf'), width = 10, height = 8)
  print(p.compare)
  dev.off()
}

# compare results with cosmic v2
sigs_decon.v2 <- as.matrix(sigs_decon.v2)
sigs_compare(sigs_decon.v2, sigs_mutsig.v2, "compare-approaches_v2")

# compare results with cosmic v3
sigs_decon.v3 <- as.matrix(sigs_decon.v3)
sigs_compare(sigs_decon.v3, sigs_mutsig.v3, "compare-approaches_v3")
load("sigs_decon.RData")
load("sigs_mutsignatures.RData")

# Function: compare signature results of two approaches 
sigs_compare <- function(sigs.1, sigs.2, outfname){
  library(ggplot2)
  library(ggpubr)
  library(reshape2)
  library(philentropy)
  library(corrplot)
  
  samples <- rownames(sigs.1)
  
  # normalization
  sigs.1 <- sigs.1/rowSums(sigs.1)
  sigs.2 <- sigs.2/rowSums(sigs.2)
  
  # correlation of two matrices
  coef.cor <- mapply(cor,
                     as.data.frame(t(sigs.1)),
                     as.data.frame(t(sigs.2)))
  
  df <- data.frame(sample = names(coef.cor),
                   cor = coef.cor)
  
  p1.1 <- ggplot(df, aes(x = sample, y = cor)) +
    geom_point() + theme_bw() + 
    theme(axis.text.x = element_text(
      angle = 90,hjust = 1)) +
    labs(x = "Sample", y = "Coefficient") + 
    ggtitle("Pearson's correlation coefficient")
  
  p1.2 <- ggplot(df, aes(y = cor)) + 
    geom_boxplot() + theme_bw() + 
    labs(y = "Coefficient") + 
    ggtitle("Pearson's correlation coefficient")
  
  p.cor <- ggarrange(p1.1, p1.2, nrow = 1, widths = c(8,1))
  
  pdf(paste0(outfname,"_1.pdf"), width = 12, height = 5)
  print(p.cor)
  dev.off()
  
  # Jensen–Shannon: compare two distribution
  jsd <- sapply(samples, function(this.s){
    unname(JSD(rbind(sigs.1[this.s,], 
                     sigs.2[this.s,])))
  })
  
  df <- data.frame(sample = names(jsd),
                   jsd = jsd)
  
  p2.1 <- ggplot(df, aes(x = sample, y = jsd)) +
    geom_point() + theme_bw() + 
    theme(axis.text.x = element_text(
      angle = 90,hjust = 1)) +
    labs(x = "Sample", y = "Distance") + 
    ggtitle("Jensen-Shannon Divergence")
  
  p2.2 <- ggplot(df, aes(y = jsd)) + 
    geom_boxplot() + theme_bw() + 
    labs(y = "Distance") + 
    ggtitle("Jensen-Shannon Divergence")
  
  p.jsd <- ggarrange(p2.1, p2.2, nrow = 1, widths = c(8,1))
  
  pdf(paste0(outfname,"_2.pdf"), width = 12, height = 5)
  print(p.jsd)
  dev.off()
  
  # ------
  # sort samples based on JS distance
  samples_order <- names(sort(jsd))
  
  mat.1 <- sigs.1[samples_order,]
  mat.2 <- sigs.2[samples_order,]
  
  df.1 <- melt(mat.1)
  colnames(df.1) <- c("sample_id", "sigs", "expo")
  
  p3.1 <- ggplot(df.1, aes(x = sample_id, y = expo, fill = sigs)) +
    geom_bar(position = "fill", stat = "identity") + theme_bw() + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()) +
    labs(x = "Sample", y = "Exposure") + ggtitle("deconstructSigs")
  
  #
  df.2 <- melt(mat.2)
  colnames(df.2) <- c("sample_id", "sigs", "expo")
  
  p3.2 <- ggplot(df.2, aes(x = sample_id, y = expo, fill = sigs)) +
    geom_bar(position = "fill", stat = "identity") + theme_bw() + 
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()) +
    labs(x = "Sample", y = "Exposure") + ggtitle("mutSignatures")
  
  p.compare <- ggarrange(p3.1, p3.2, ncol = 1)
  
  pdf(paste0(outfname,'_3.pdf'), width = 10, height = 8)
  print(p.compare)
  dev.off()
}

# compare results with cosmic v2
sigs.decon.v2 <- as.matrix(sigs.decon.v2)
sigs_compare(sigs.decon.v2, expo.v2, "compare-approaches_v2")

# compare results with cosmic v3
sigs.decon.v3 <- as.matrix(sigs.decon.v3)
sigs_compare(sigs.decon.v3, expo.v3, "compare-approaches_v3")
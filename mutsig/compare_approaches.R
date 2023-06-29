sigs_decon.v2 <- readRDS("sigs_decon_v2.rds")
sigs_decon.v3 <- readRDS("sigs_decon_v3.rds")
sigs_mutsig.v2 <- readRDS("sigs_mutsignatures_v2.rds")
sigs_mutsig.v3 <- readRDS("sigs_mutsignatures_v3.rds")
mut.count <- readRDS("mut_count.rds")

#' run_compare
#' @param sig_mat.1, matrix of samples by signatures 
#' @param sig_mat.2, matrix of samples by signatures
#' note: sig_mat.1 and sig_mat.2 should have same-ordered samples and signatures.
run_comparison <- function(sig_mat.1, sig_mat.2, mut.count, fpath){
  
  # measure the difference between two results and visualize directly
  sigs_compare(sig_mat.1, sig_mat.2, fpath)
  
  # analyze the impact of mutation burden
  mb_impact(sig_mat.1, sig_mat.2, mut.count, fpath)
  
  # find signatures with different exposure levels between approaches
  sig_diff(sig_mat.1, sig_mat.2, fpath)
}

#' getJSD
#' @description calculate the Jensen–Shannon divergence value for each sample.
#' the lower JSD value indicates 
#' the more similar signature exposures produced by two methods. 
getJSD <- function(sig_mat.1, sig_mat.2){

  library(philentropy)
  
  jsd <- sapply(
    rownames(sig_mat.1), function(this.s){
      unname(JSD(rbind(sig_mat.1[this.s,], 
                       sig_mat.2[this.s,])))
    })
  
  return(jsd)
}

#' sigs_compare 
#' @description compare signature results of two approaches.
#' @return two PDF files,
#' one is Jensen-Shannon divergence measurement distribution among samples,
#' where lower the value corresponds to more similar results of two approaches; 
#' the other is the specific difference in signature exposures 
#' between two approaches.
sigs_compare <- function(sig_mat.1, sig_mat.2, fpath){
  library(ggplot2)
  library(ggpubr)
  library(reshape2)
  
  samples <- rownames(sig_mat.1)
  
  jsd <- getJSD(sig_mat.1, sig_mat.2)
  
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
  
  pdf(paste0(fpath,"JSD.pdf"), width = 12, height = 5)
  print(p.jsd)
  dev.off()
  
  # ---
  # visualize the specific difference in signature exposures
  # sort samples based on JS distance
  samples_order <- names(sort(jsd))
  cutpoint <- which(sort(jsd)>0.1)[1]
  
  mat.1 <- sig_mat.1[samples_order,]
  mat.2 <- sig_mat.2[samples_order,]
  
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
  
  pdf(paste0(fpath,'sigs-exposure.pdf'), width = 10, height = 8)
  print(p.compare)
  dev.off()
}

#' mb_impact
#' @description analyze the possible impact of mutation burden.
mb_impact <- function(sig_mat.1, sig_mat.2, mut.count, fpath){
  
  jsd <- getJSD(sig_mat.1, sig_mat.2)
  
  num_mut <- rowSums(mut.count)
  
  df <- data.frame(
    jsd = jsd,
    num_mut = num_mut)
  
  cor_res <- cor.test(jsd, num_mut)
  
  mylabel <- data.frame(
    x = 0.3, y = 1500, label = paste0(
      paste0('p = ',round(cor_res$p.value,3)),'\n',
      paste0('cor = ',round(cor_res$estimate,3))))
  
  p <- ggplot(df, aes(x = jsd, y = num_mut)) +
    geom_point() +
    scale_y_log10() + 
    theme_bw() +
    geom_smooth() +
    labs(x = 'JSD', y = 'Mutation burden') +
    geom_text(aes(x = x, y = y,label = label), mylabel)
  
  pdf(paste0(fpath, "mb_impact.pdf"))
  print(p)
  dev.off()
  
}

#' sig_diff
#' @description examine the difference for individual signatures between approaches  
sig_diff <- function(sig_mat.1, sig_mat.2, fpath){
  
  sigs_all <- colnames(sig_mat.1)
  
  pval.less <- sapply(sigs_all, function(this.sig){
    wilcox.test(sig_mat.1[, this.sig],
                sig_mat.2[, this.sig],
                "less")$p.value
  })
  
  pval.greater <- sapply(sigs_all, function(this.sig){
    wilcox.test(sig_mat.1[, this.sig],
                sig_mat.2[, this.sig],
                "greater")$p.value
  })
  
  qval.less <- p.adjust(pval.less, 'BH')
  qval.greater <- p.adjust(pval.greater, 'BH')
  
  # signatures showing significantly different exposures 
  # estimated by two approaches 
  sigs.less <- names(which(qval.less < 0.05))
  sigs.greater <- names(which(qval.greater < 0.05))
  
  # visualization
  df.less <- do.call(
    rbind,lapply(sigs.less, function(this.sig){
      data.frame(
        expo = c(sig_mat.1[,this.sig],
                 sig_mat.2[,this.sig]),
        sigs = this.sig,
        method = rep(c('deconstructSigs',
                       'mutSignatures'),
                     each = nrow(sig_mat.1))
      )
    }))
  
  df.less$sigs <- factor(
    df.less$sigs,
    levels = unique(df.less$sigs))
  
  p.less <- ggboxplot(
    df.less, x = 'method', y = 'expo', fill = 'method') +
    facet_wrap(~sigs, scale='free') + 
    stat_compare_means(aes(
      label = paste0("p = ", ..p.format..)),
      vjust=1) +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()) +
    labs(x = 'Method', y = 'Exposure')
  
  #
  df.greater <- do.call(
    rbind,lapply(sigs.greater, function(this.sig){
      data.frame(
        expo = c(sig_mat.1[,this.sig],
                 sig_mat.2[,this.sig]),
        sigs = this.sig,
        method = rep(c('deconstructSigs',
                       'mutSignatures'),
                     each = nrow(sig_mat.1))
      )
    }))
  
  df.greater$sigs <- factor(
    df.greater$sigs,
    levels = unique(df.greater$sigs))
  
  p.greater <- ggboxplot(
    df.greater, x = 'method', y = 'expo', fill = 'method') +
    facet_wrap(~sigs, scale='free') + 
    stat_compare_means(aes(
      label = paste0("p = ", ..p.format..)),
      vjust=1) +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank()) +
    labs(x = 'Method', y = 'Exposure')
  
  pdf(paste0(fpath, "sigs_less.pdf"), width = 15)
  print(p.less)
  dev.off()
  
  pdf(paste0(fpath, "sigs_greater.pdf"), width = 15)
  print(p.greater)
  dev.off()
}
  
############
# compare results with cosmic v2
outpath1 <- paste0(getwd(), '/approach_compare_v2/')
if(!dir.exists(outpath1))
  dir.create(outpath1)

run_comparison(sigs_decon.v2, 
               sigs_mutsig.v2, 
               mut.count,
               outpath1)

# compare results with cosmic v3
outpath2 <- paste0(getwd(), '/approach_compare_v3/')
if(!dir.exists(outpath2))
  dir.create(outpath2)

run_comparison(sigs_decon.v3, 
               sigs_mutsig.v3, 
               mut.count,
               outpath2)

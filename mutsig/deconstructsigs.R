library(deconstructSigs)
library(BSgenome.Hsapiens.UCSC.hg38)
library(parallel)

mut.count <- readRDS("mut_count.rds")
sig_cosmic.v2 <- readRDS("cosmic_sig_v2.rds")
sig_cosmic.v3 <- readRDS("cosmic_sig_v3.rds")

options(mc.cores=8);

# determine the signatures contributing each sample 
samples <- rownames(mut.count)

# with cosmic signature v2
sigs.decon.v2 <- do.call(rbind, mclapply(samples, function(s) {
  whichSignatures(
    tumor.ref = mut.count,
    signatures.ref = sig_cosmic.v2,
    sample.id = s,
    contexts.needed = T
  )$weights
}))

# with cosmic signature v3
sigs.decon.v3 <- do.call(rbind, mclapply(samples, function(s) {
  whichSignatures(
    tumor.ref = mut.count,
    signatures.ref = sig_cosmic.v3,
    sample.id = s,
    contexts.needed = T
  )$weights
}))

saveRDS(sigs.decon.v2, file = "sigs_decon_v2.rds")
saveRDS(sigs.decon.v3, file = "sigs_decon_v3.rds")
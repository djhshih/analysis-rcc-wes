library(deconstructSigs)
library(BSgenome.Hsapiens.UCSC.hg38)
library(parallel)

vcfs <- readRDS("vcfs.rds")
sig_cosmic.v2 <- readRDS("cosmic_sig_v2.rds")
sig_cosmic.v3 <- readRDS("cosmic_sig_v3.rds")

# convert to deconstructSigs input
sigs.input <- mut.to.sigs.input(
  vcfs,
  sample.id = "sample",
  bsg = BSgenome.Hsapiens.UCSC.hg38
)

options(mc.cores=8);
# determine the signatures contributing each sample 
vcfs.sample <- unique(vcfs$sample)

# with cosmic signature v2
sigs.decon.v2 <- do.call(rbind, mclapply(vcfs.sample, function(s) {
  whichSignatures(
    tumor.ref = sigs.input,
    signatures.ref = sig_cosmic.v2,
    sample.id = s,
    contexts.needed = T
  )$weights
}))

# with cosmic signature v3
sigs.decon.v3 <- do.call(rbind, mclapply(vcfs.sample, function(s) {
  whichSignatures(
    tumor.ref = sigs.input,
    signatures.ref = sig_cosmic.v3,
    sample.id = s,
    contexts.needed = T
  )$weights
}))

save(sigs.decon.v2,sigs.decon.v3, file = "sigs_decon.RData")
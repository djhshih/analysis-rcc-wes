library(deconstructSigs)
library(BSgenome.Hsapiens.UCSC.hg38)
library(parallel)

vcfs <- readRDS("vcfs.rds")

# convert to deconstructSigs input
sigs.input <- mut.to.sigs.input(
  vcfs,
  sample.id = "sample",
  bsg = BSgenome.Hsapiens.UCSC.hg38
)

options(mc.cores=8);
# Determine the signatures contributing each sample
vcfs.sample <- unique(vcfs$sample)
sigs.decon <- do.call(rbind, mclapply(vcfs.sample, function(s) {
  whichSignatures(
    tumor.ref = sigs.input,
    signatures.ref = signatures.cosmic,
    sample.id = s,
    contexts.needed = T
  )$weights
}))

saveRDS(sigs.decon, file = "sigs_decon.rds")

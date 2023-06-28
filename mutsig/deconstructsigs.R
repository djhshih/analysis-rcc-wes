library(deconstructSigs)
library(BSgenome.Hsapiens.UCSC.hg38)

vcfs <- readRDS('vcfs.rds')

# convert to deconstructSigs input
sigs.input <- mut.to.sigs.input(vcfs,
                                sample.id = "sample",
                                bsg = BSgenome.Hsapiens.UCSC.hg38)

# Determine the signatures contributing each sample
sigs.decon <- do.call(rbind, lapply(vcfs$sample, function(s) {
  whichSignatures(
    tumor.ref = sigs.input,
    signatures.ref = signatures.cosmic,
    sample.id = s,
    contexts.needed = T
  )$weights
}))

saveRDS(sigs.decon, file = "../data/sigs.decon.rds")

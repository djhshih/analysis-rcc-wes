# Identification of mutational signatures by mutSignatures R package

library(mutSignatures)
library(BSgenome.Hsapiens.UCSC.hg38)

mut.count <- readRDS("mut_count.rds")
mut.count <- as.mutation.counts(as.data.frame(t(mut.count)))

sig_cosmic.v2 <- readRDS("cosmic_sig_v2.rds")
sig_cosmic.v3 <- readRDS("cosmic_sig_v3.rds")
cosmixSigs.v2 <- as.mutation.signatures(as.data.frame(t(sig_cosmic.v2)))
cosmixSigs.v3 <- as.mutation.signatures(as.data.frame(t(sig_cosmic.v3)))

# estimate exposures to known mutational signatures
res.v2 <- resolveMutSignatures(
  mutCountData = mut.count, 
  signFreqData = cosmixSigs.v2
)$results$count.result

expo.v2 <- t(res.v2@exposures)
rownames(expo.v2) <- res.v2@sampleId[,1]
colnames(expo.v2) <- res.v2@signatureId[,1]

#
res.v3 <- resolveMutSignatures(
  mutCountData = mut.count, 
  signFreqData = cosmixSigs.v3
)$results$count.result

expo.v3 <- t(res.v3@exposures)
rownames(expo.v3) <- res.v3@sampleId[,1]
colnames(expo.v3) <- res.v3@signatureId[,1]

# normalization
expo.v2 <- expo.v2/rowSums(expo.v2)
expo.v3 <- expo.v3/rowSums(expo.v3)

saveRDS(expo.v2, file = "sigs_mutsignatures_v2.rds")
saveRDS(expo.v3, file = "sigs_mutsignatures_v3.rds")
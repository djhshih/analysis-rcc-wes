library(io)

in.dir <- "../post-mutect2/mobsnvf-ffpe"

dirs <- list.dirs(in.dir)
names(dirs) <- list.dirs(in.dir, full.names = FALSE)

vcf.fns <- unlist(lapply(dirs, function(d)
  list_files(d, pattern = "selected.vcf$", full.names = TRUE)))

sample.ids <- names(vcf.fns)

vcfs <- do.call(rbind, lapply(sample.ids, function(id) {
  vcf <- read.table(
    vcf.fns[id], stringsAsFactors = FALSE)[, c(1, 2, 4, 5)]
  cbind(id, vcf)
}))

colnames(vcfs) <- c('sample', 'chr', 'pos', 'ref', 'alt')

# keep single nucleotide mutations
vcfs <- subset(vcfs, nchar(ref) == 1 & nchar(alt) == 1)

# filter samples with less than 50 mutations
samples.selected <- names(which(table(vcfs$sample) >= 50))

vcfs <- subset(vcfs, sample %in% samples.selected)

saveRDS(vcfs, file = "vcfs.rds")

# --- count mutation type
library(deconstructSigs)
mut.count <- mut.to.sigs.input(
  vcfs,
  sample.id = "sample",
  bsg = BSgenome.Hsapiens.UCSC.hg38
)

saveRDS(mut.count, file = "mut_count.rds")

# --- prepare cosmic signatures
sig_cosmic.v2 <- read.table('cosmic_sig_v2.txt', header = T)
mut.type <- sig_cosmic.v2$Type
sig_cosmic.v2 <- as.data.frame(t(sig_cosmic.v2[,-1]))
colnames(sig_cosmic.v2) <- mut.type
saveRDS(sig_cosmic.v2, file = "cosmic_sig_v2.rds")

sig_cosmic.v3 <- read.table('cosmic_sig_v3.txt', header = T)
mut.type <- sig_cosmic.v3$Type
sig_cosmic.v3 <- as.data.frame(t(sig_cosmic.v3[,-1]))
colnames(sig_cosmic.v3) <- mut.type
saveRDS(sig_cosmic.v3, file = "cosmic_sig_v3.rds")

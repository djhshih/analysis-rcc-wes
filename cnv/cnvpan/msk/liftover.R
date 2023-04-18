library(rtracklayer)
library(io)
library(GenomicRanges)

source.genome <- "hg19";
target.genome <- "hg38"
chain.fn <- "~/data/ucsc/liftover/hg19ToHg38.over.chain";

in.fn <- as.filename("msk-impact-2017_rcc_prim.seg");
out.fn <- insert(in.fn, target.genome);

seg <- qread(in.fn);
colnames(seg)[1:4] <- c("sample", "chromosome", "start", "end");

chain <- import.chain(chain.fn);


# some coordinates may not be lifted over:
# therefore, keep an index to the original segments
seg$idx <- 1:nrow(seg);

chroms <- paste0("chr", seg$chromosome);

gr.s <- GRanges(chroms, IRanges(seg$start), idx=seg$idx);
gr.s.lifted <- unlist(liftOver(gr.s, chain));

gr.e <- GRanges(chroms, IRanges(seg$end), idx=seg$idx);
gr.e.lifted <- unlist(liftOver(gr.e, chain));

print(length(gr))
print(length(gr.s.lifted))
print(length(gr.e.lifted))

# if a coordinate cannot be lifted over, keep the old coordinate
seg.lifted <- seg;
seg.lifted$start[gr.s.lifted$idx] <- start(gr.s.lifted);
seg.lifted$end[gr.e.lifted$idx] <- end(gr.e.lifted);

qwrite(seg.lifted, out.fn);

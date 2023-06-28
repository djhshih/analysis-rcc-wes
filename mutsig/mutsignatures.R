# de-novo signature extraction
# TODO what does this do?

library(mutSignatures)
library(BSgenome.Hsapiens.UCSC.hg38)

vcfs <- readRDS('vcfs.rds')

# function to attach context
attach_context <- function(mutData,
                           BSGenomeDb,
                           chr_colName = "chr",
                           start_colName = "start_position",
                           end_colName = "end_position",
                           nucl_contextN = 3,
                           context_colName = "context")
{
  # retrieve data, check quality, prepare
  output.data <- data.frame(mutData, stringsAsFactors = FALSE, row.names = NULL)
  rws.toExcl <- which(is.na(output.data[,chr_colName]) | 
                        is.na(output.data[,start_colName]) | 
                        is.na(output.data[,end_colName]))
  if (length(rws.toExcl) != 0) {
    output.data <- output.data[-rws.toExcl,]
  }
  chrPatt <- "(^chr([[:digit:]]{1,2})$)|(^chr(X|Y|M)$)|(^(X|Y|M)$)|(^[[:digit:]]{1,2}$)"
  rws.toKeep <- grep(chrPatt, output.data[,chr_colName])
  output.data <- output.data[rws.toKeep,]
  rws.toKeep <- grep("(^[[:digit:]]+$)", output.data[,start_colName])
  output.data <- output.data[rws.toKeep,]
  rws.toKeep <- grep("(^[[:digit:]]+$)", output.data[,end_colName])
  output.data <- output.data[rws.toKeep,]
  message(paste( (nrow(mutData) - nrow(output.data)), "rows were excluded from analysis"))
  
  tmp.ranges <- data.frame(cbind(base::as.character(gsub("^(C|c)hr", "", base::as.character(base::as.vector(output.data[,chr_colName])))),
                                 base::as.character(base::as.vector(output.data[,start_colName])),
                                 base::as.character(base::as.vector(output.data[,end_colName]))), 
                           stringsAsFactors = FALSE)
  colnames(tmp.ranges) <- c("chr", "start", "end")
  tmp.ranges$chr <- paste("chr", tmp.ranges$chr, sep = "")
  tmp.ranges$start <- base::as.numeric(tmp.ranges$start)
  tmp.ranges$end <- base::as.numeric(tmp.ranges$end)
  
  # Now let's check which are not point mutations
  non.point <- which(abs(tmp.ranges$end - tmp.ranges$start) > 1)
  if (length(non.point) > 0 ) {
    message(paste(length(non.point), "rows removed cause those are not point mutations"))
    tmp.ranges <- tmp.ranges[-non.point,]
    output.data <- output.data[-non.point,]
  }
  
  # Adding this line to fix an issue with human chromosomes X and Y, sometimes referred to as
  # chromosome 23 and 24
  tryCatch({
    if (BSGenomeDb@organism == "Homo sapiens"){
      tmp.ranges$chr[tmp.ranges$chr == "chr23"] <- "chrX"
      tmp.ranges$chr[tmp.ranges$chr == "chr24"] <- "chrY"
    } else if (BSGenomeDb@organism == "Mus musculus"){
      tmp.ranges$chr[tmp.ranges$chr == "chr20"] <- "chrX"
      tmp.ranges$chr[tmp.ranges$chr == "chr21"] <- "chrY"
    }
  }, error = function(e) NULL)
  
  # Check match
  genome.seqNms <- unique(names(BSGenomeDb@single_sequences))
  data.seqNms <- unique(output.data[,chr_colName])
  
  if (sum(data.seqNms %in% genome.seqNms) == 0) {
    message("There is a problem with seqNames. Make sure that the seqNames in your dataset match those in the BSgenome object.")
    msg.txt1 <- paste(utils::head(data.seqNms), collapse = "; ")
    msg.txt1 <- paste0("Dataset seqNames: ", msg.txt1, " ...")
    
    msg.txt2 <- paste(utils::head(genome.seqNms), collapse = "; ")
    msg.txt2 <- paste0("BSgenome seqNames: ", msg.txt2, " ...")
    
    message(msg.txt1)
    message(msg.txt2)
    
    error("Consider adjusting seqNames")
  }
  
  # define a GRanges object
  half.context <- round((nucl_contextN[1] - 1) / 2, digits = 0)
  half.context <- ifelse(half.context <1, 1, half.context)
  tmp.granges <- GenomicRanges::GRanges(tmp.ranges$chr,
                                        IRanges::IRanges(start = (tmp.ranges$start - half.context),
                                                         end =  (tmp.ranges$start + half.context)),
                                        strand = "*")
  
  # make sure to remove seqs out-of-bounds
  message("Removing out-of-bounds positions...  ", appendLF = FALSE)
  tmp.seqNm <- seqnames(BSGenomeDb)
  tmp.seqNm <- tmp.seqNm[tmp.seqNm %in% unique(base::as.vector(BSgenome::seqnames(tmp.granges)))]
  chr.lens <- sapply(tmp.seqNm, (function(sqnm){
    length(BSGenomeDb[[sqnm]])
  }))
  keepId <- sapply(1:nrow(tmp.ranges), (function(jj){
    if (! tmp.ranges[jj, "chr"] %in% tmp.seqNm) {
      FALSE
    } else if ((tmp.ranges[jj, "end"] + half.context) > chr.lens[tmp.ranges[jj, "chr"]] |
               (tmp.ranges[jj, "start"] - 1) < 1) {
      FALSE
    } else {
      TRUE
    }
  }))
  message(sum(!keepId), " records were removed.", appendLF = TRUE)
  
  tmp.ranges <- tmp.ranges[keepId,]
  tmp.granges <- tmp.granges[keepId]
  output.data <- output.data[keepId,]
  
  all.contexts <- BSgenome::getSeq(BSGenomeDb, tmp.granges)
  all.contexts.seq <- sapply(1:length(all.contexts), (function(i){toString(all.contexts[[i]])}))
  
  # Attach sequences and wrap-up
  output.data[,context_colName] <- all.contexts.seq
  rownames(output.data) <- NULL
  message("Done!")
  return(output.data)
}

# attach context
vcfs_contexted <- attach_context(
  mutData = vcfs,
  chr_colName = "chr",
  start_colName = "pos",
  end_colName = "pos",
  nucl_contextN = 3,
  BSGenomeDb = BSgenome.Hsapiens.UCSC.hg38)

# remove mismatches
temp <- removeMismatchMut(
  mutData = vcfs_contexted,     # input data.frame
  refMut_colName = "ref",       # column name for ref base
  context_colName = "context",  # column name for context
  refMut_format = "N")    

# compute mutType
vcfs_new <- attachMutType(
  mutData = temp,   # as above
  ref_colName = "ref",              # column name for ref base
  var_colName = "alt",              # column name for mut base
  context_colName = "context") 

# count
counts <- countMutTypes(mutTable = vcfs_new,
                        mutType_colName = "mutType",
                        sample_colName = "sample")

mut.count <- counts@counts
colnames(mut.count) <- counts@sampleId[,1]
rownames(mut.count) <- counts@mutTypes$mutTypes

mut.count <- as.mutation.counts(as.data.frame(mut.count))

# obtain COSMIC signatures
library(deconstructSigs)
cosmixSigs <- as.mutation.signatures(as.data.frame(t(signatures.cosmic)))

# estimate exposures to known mutational signatures
expo <- resolveMutSignatures(mutCountData = mut.count, 
                             signFreqData = cosmixSigs)$results$count.result


sigs <- t(expo@exposures)
rownames(sigs) <- expo@sampleId[,1]
colnames(sigs) <- expo@signatureId[,1]

saveRDS(sigs, file = "sigs.mutsignatures.rds")

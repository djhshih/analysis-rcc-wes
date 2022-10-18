library(io)

x <- qread("Twist_Exome_Core_Covered_Targets_hg38.bed");

# [0, n) intervals
print(with(x, sum(chromEnd - chromStart)))


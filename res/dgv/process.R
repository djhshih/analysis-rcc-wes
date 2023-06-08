library(io)
library(tidyverse)

d <- qread("GRCh38_hg38_variants_2020-02-25.txt", type="tsv");

d.f <- dplyr::filter(d,
	end - start + 1 < 3e5,
	varianttype == "CNV",
	observedgains + observedlosses >= 3,
	chr %in% c(1:22, "X", "Y")
) %>% dplyr::select(variantaccession, chr, start, end, observedgains, observedlosses)

qwrite(d.f, "dgv_cnv_hg38.seg");

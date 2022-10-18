library(io)

pheno <- qread("../../../cbioportal/msk_impact_2017/data_clinical_sample.txt", type="tsv", comment="", skip=4)
seg <- qread("../../../cbioportal/msk_impact_2017/data_cna_hg19.seg");

samples <- pheno$SAMPLE_ID[pheno$SAMPLE_TYPE == "Primary" & pheno$CANCER_TYPE == "Renal Cell Carcinoma"];

seg.sel <- seg[seg$ID %in% samples, ];

qwrite(seg.sel, "msk-impact-2017_rcc_prim.seg");


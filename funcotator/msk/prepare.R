library(io)

pheno <- qread("../../cbioportal/msk_impact_2017/data_clinical_sample.txt", type="tsv", comment="", skip=4);
mut <- qread("../../cbioportal/msk_impact_2017/data_mutations.txt", type="tsv");

samples <- pheno$SAMPLE_ID[pheno$SAMPLE_TYPE == "Primary" & pheno$CANCER_TYPE == "Renal Cell Carcinoma"];

mut.sel <- mut[mut$Tumor_Sample_Barcode %in% samples, ];

qwrite(mut.sel, "msk-impact-2017_rcc_prim.maf.pq");


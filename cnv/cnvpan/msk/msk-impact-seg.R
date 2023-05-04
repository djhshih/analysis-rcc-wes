library(io)

pheno <- qread("../../../cbioportal/msk_impact_2017/data_clinical_sample.txt", type="tsv", comment="", skip=4)
seg <- qread("msk-impact-2017_hg38.seg");

samples.prim <- pheno$SAMPLE_ID[pheno$SAMPLE_TYPE == "Primary" & pheno$CANCER_TYPE == "Renal Cell Carcinoma"];
seg.prim <- seg[seg$sample %in% samples.prim, ];
print(length(samples.prim))
qwrite(seg.prim, "msk-impact-2017_rcc_prim.seg");

idx.met <- pheno$SAMPLE_TYPE == "Metastasis" &
	! pheno$METASTATIC_SITE %in% c("Brain", "Not available") & 
	pheno$CANCER_TYPE == "Renal Cell Carcinoma";
samples.met <- pheno$SAMPLE_ID[idx.met];
print(length(samples.met))
seg.met <- seg[seg$sample %in% samples.met, ];
qwrite(seg.met, "msk-impact-2017_rcc_ecmet.seg");

idx.bmet <- pheno$SAMPLE_TYPE == "Metastasis" &
	pheno$METASTATIC_SITE == "Brain" & 
	pheno$CANCER_TYPE == "Renal Cell Carcinoma";
samples.bmet <- pheno$SAMPLE_ID[idx.bmet];
print(length(samples.bmet))
seg.bmet <- seg[seg$sample %in% samples.bmet, ];
qwrite(seg.bmet, "msk-impact-2017_rcc_bmet.seg");


# Prepare seg files for subsets of the merged MSK cohort

library(io)

pheno <- qread("../../../cbioportal/msk_all_2021/data_clinical_sample.tsv")
in.fn <- as.filename("msk-all-2021_hg38.seg");
out.fn <- filename(in.fn, date=NA);
out.fn$tag <- NULL;

seg <- qread(in.fn);

# ---

samples.prim <- pheno$sample_id[pheno$sample_type == "Primary" & pheno$cancer_type == "Renal Cell Carcinoma"];
idx.prim <- seg$sample %in% samples.prim;
seg.prim <- seg[idx.prim, ];
print(length(samples.prim))
with(pheno[idx.prim, ], table(cancer_type, study))
qwrite(seg.prim, insert(out.fn, c("rcc", "prim")));

idx.met <- pheno$sample_type == "Metastasis" &
	! pheno$metastatic_site %in% c("CNS", "Not available") & 
	pheno$cancer_type == "Renal Cell Carcinoma";

with(pheno[idx.met, ], table(cancer_type, study))

samples.met <- pheno$sample_id[idx.met];
print(length(samples.met))
seg.met <- seg[seg$sample %in% samples.met, ];
qwrite(seg.met, insert(out.fn, c("rcc", "ecmet")));

samples.met <- pheno$sample_id[idx.met & pheno$study == "msk_met_2021"];
samples.met.discovery <- samples.met;
print(length(samples.met))
seg.met <- seg[seg$sample %in% samples.met, ];
qwrite(seg.met, insert(out.fn, c("rcc", "ecmet", "msk-met-2021")));
qwrite(samples.met.discovery,
	insert(insert(out.fn, c("samples", "discovery")), ext="vtr", replace=TRUE));

samples.met <- pheno$sample_id[idx.met & pheno$study != "msk_met_2021"];
print(length(samples.met))
seg.met <- seg[seg$sample %in% samples.met, ];
qwrite(seg.met, insert(out.fn, c("rcc", "ecmet", "not", "msk-met-2021")));

idx.bmet <- pheno$sample_type == "Metastasis" &
	pheno$metastatic_site == "CNS" & 
	pheno$cancer_type == "Renal Cell Carcinoma";
samples.bmet <- pheno$sample_id[idx.bmet];
print(length(samples.bmet))
# too few samples
seg.bmet <- seg[seg$sample %in% samples.bmet, ];
qwrite(seg.bmet, insert(out.fn, c("rcc", "bmet")));

# ---

samples.prim <- pheno$sample_id[pheno$sample_type == "Primary" & pheno$cancer_type != "Renal Cell Carcinoma"];
seg.prim <- seg[seg$sample %in% samples.prim, ];
print(length(samples.prim))
qwrite(seg.prim, insert(out.fn, c("non-rcc", "prim")));

idx.met <- pheno$sample_type == "Metastasis" &
	! pheno$metastatic_site %in% c("CNS", "Not available") & 
	pheno$cancer_type != "Renal Cell Carcinoma";
samples.met <- pheno$sample_id[idx.met];
print(length(samples.met))
seg.met <- seg[seg$sample %in% samples.met, ];
qwrite(seg.met, insert(out.fn, c("non-rcc", "ecmet")));

idx.bmet <- pheno$sample_type == "Metastasis" &
	pheno$metastatic_site == "CNS" & 
	pheno$cancer_type != "Renal Cell Carcinoma";
samples.bmet <- pheno$sample_id[idx.bmet];
print(length(samples.bmet))
seg.bmet <- seg[seg$sample %in% samples.bmet, ];
qwrite(seg.bmet, insert(out.fn, c("non-rcc", "bmet")));

# ---

samples.prim <- pheno$sample_id[pheno$sample_type == "Primary"];
seg.prim <- seg[seg$sample %in% samples.prim, ];
print(length(samples.prim))
qwrite(seg.prim, insert(out.fn, c("prim")));

idx.met <- pheno$sample_type == "Metastasis" &
	! pheno$metastatic_site %in% c("CNS", "Not available");
samples.met <- pheno$sample_id[idx.met];
print(length(samples.met))
seg.met <- seg[seg$sample %in% samples.met, ];
qwrite(seg.met, insert(out.fn, c("ecmet")));

seg.met.validation <- seg[seg$sample %in% setdiff(samples.met, samples.met.discovery), ];
qwrite(seg.met.validation, insert(out.fn, c("ecmet", "not", "rcc", "msk-met-2021")));

idx.bmet <- pheno$sample_type == "Metastasis" &
	pheno$metastatic_site == "CNS";
samples.bmet <- pheno$sample_id[idx.bmet];
print(length(samples.bmet))
seg.bmet <- seg[seg$sample %in% samples.bmet, ];
qwrite(seg.bmet, insert(out.fn, c("bmet")));


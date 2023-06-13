library(io)
library(ggplot2)
library(ggsci)

options(plot.device = NULL);

pheno <- qread("../../annot/rcc-wes_sample-info_stage1.tsv");
d <- qread("counts_mut-types.tsv");

unstranded_mut <- function(x) {
	ifelse(x == "A>C", "T>G",
		ifelse(x == "A>G", "T>C",
			ifelse(x == "A>T", "T>A",
				ifelse(x == "G>C", "C>G",
					ifelse(x == "G>T", "C>A",
						ifelse(x == "G>A", "C>T",
							x
						)
					)
				)
			)
		)
	)
}

qdraw(
	ggplot(d, aes(x=sample_id, y=n_kept + n_removed, fill=unstranded_mut(mut_type))) +
		theme_classic() + scale_fill_npg() +
		geom_col(position="stack") +
		theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
		ylab("# mutations")
	,
	width = 15,
	file = "n-mut-types_before.pdf"
)

qdraw(
	ggplot(d, aes(x=sample_id, y=n_kept + n_removed, fill=unstranded_mut(mut_type))) +
		theme_classic() + scale_fill_npg() +
		geom_col(position="fill") +
		theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
		ylab("prop. mutations")
	,
	width = 15,
	file = "prop-mut-types_before.pdf"
)	

qdraw(
	ggplot(d, aes(x=sample_id, y=n_kept, fill=unstranded_mut(mut_type))) +
		theme_classic() + scale_fill_npg() +
		geom_col(position="stack") +
		theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
		ylab("# mutations")
	,
	width = 15,
	file = "n-mut-types_after.pdf"
)

qdraw(
	ggplot(d, aes(x=sample_id, y=n_kept, fill=unstranded_mut(mut_type))) +
		theme_classic() + scale_fill_npg() +
		geom_col(position="fill") +
		theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
		ylab("prop. mutations")
	,
	width = 15,
	file = "prop-mut-types_after.pdf"
)	


task bam_phi_estimation {
	File bam
	File ref
	
	String sample_id
	String damage_type

	Int? memory_gb = 2
	Int? cpu = 1

	command <<<
		hts-mobsnvf quantify -M freq -t ${damage_type} \
		-f ${ref} -b ${bam} -J ${damage_type}_obquant.json 
	>>>

	output {
		File phi_json = "${damage_type}_obquant.json"
	}
	
	runtime {
	 	memory: "${memory_gb} GB"
		cpu: "${cpu}"
	}
}

task snv_mobsnvf_filter {
	File snv
	File bam
	File bai
	File phi_json
	String sample_id 
	
	String damage_type

	Int? memory_gb = 2
	Int? cpu = 1

	command <<<
		phi_n=$(grep -v 'bam_file' ${phi_json} | grep "phi" | sed -E 's/.*"phi":.([0-9.e+-]+),?/\1/')
		if [[ "$phi_n" =~ 0\.0+([eE]00)? ]]; then
			echo "Estimated phi is $phi_n$."
			echo "Performing variant identification with unknown phi."
			phi_opts=""
		else
			phi_opts="--phi $phi_n --fixed-phi"
		fi
		
		# set g=0 so that we keel all SNVs 
		hts-mobsnvf identify -M freq -t ${damage_type} \
			-b ${bam} -V ${snv} -g 0 \
			$phi_opts \
			-o ${sample_id}_${damage_type}.snv > ${sample_id}_snv_${damage_type}_mobsnvf.tsv
	>>>

	output {
		File annotated_snv = "${sample_id}_${damage_type}.snv"
	}
	
	runtime {
		memory: "${memory_gb} GB"
		cpu: "${cpu}"
	}

}

task snv_fdr_filter {
	File snv
	File rscript
	String sample_id
	Float fp_cut
	
	Int? memory_gb = 2
	Int? cpu = 1

	command <<<
		Rscript ${rscript} ${snv} -o ${sample_id}_failed.snv --fp-cut ${fp_cut}
	>>>

	output {
		File failed_snv = "${sample_id}_failed.snv"
	}

	runtime {
		memory: "${memory_gb} GB"
		cpu: "${cpu}"
	}
}

task vcf_to_header {
	File vcf
	String sample_id

	command <<<
		# extract header lines but remove all columns after INFO
		grep '^#' ${vcf} | sed 's/INFO\t.*/INFO/' > ${sample_id}.vcf.header
	>>>

	output {
		File header = "${sample_id}.vcf.header" 
	}
}

task snv_to_vcf {
	File snv
	File vcf_header
	
	String out_name
	
	Int? memory_gb = 2
	Int? cpu = 1

	command <<<
		cat ${vcf_header} > ${out_name}.vcf
		paste -d'\t' <(cut -f 1-2 ${snv} | sed 's/$/\t./') \
			<(cut -f 3-4 ${snv} | sed 's/$/\t.\tartifact\t./') >> ${out_name}.vcf
		gatk IndexFeatureFile -I ${out_name}.vcf -O ${out_name}.vcf.idx
	>>>

	output {
		File vcf = "${out_name}.vcf"
		File vcf_idx = "${out_name}.vcf.idx"
	}

	runtime {
		docker: "broadinstitute/gatk:4.2.2.0"
		memory: "${memory_gb} GB"
		cpu: "${cpu}"
	}

}

task vcf_mask_variants {
	File vcf
	File mask_vcf
	File mask_vcf_index
	String sample_id
	String? mask_name = "artifact"

	Int? memory_gb = 2
	Int? cpu = 1

	command <<<
		gatk VariantFiltration \
		-V ${vcf} \
		--invalidate-previous-filters false \
		--mask ${mask_vcf} \
		--mask-name ${mask_name} \
		-O ${sample_id}_masked.vcf
	>>>
	
	output {
		File masked_vcf = "${sample_id}_masked.vcf"
		File masked_vcf_index = "${sample_id}_masked.vcf.idx"
	}
	
	runtime {
		docker: "broadinstitute/gatk:4.2.2.0"
		memory: "${memory_gb} GB"
		cpu: "${cpu}"
	}

}

task vcf_select_variants {
	File vcf
	File vcf_index    # implicitly required
	String sample_id

	Int? memory_gb = 2
	Int? cpu = 1

	command <<<
		gatk SelectVariants \
		-V ${vcf} \
		--exclude-filtered \
		-O ${sample_id}_selected.vcf
	>>>
	
	output {
		File selected_vcf = "${sample_id}_selected.vcf"
		File selected_vcf_index = "${sample_id}_selected.vcf.idx"
	}
	
	runtime {
		docker: "broadinstitute/gatk:4.2.2.0"
		memory: "${memory_gb} GB"
		cpu: "${cpu}"
	}

}


workflow vcf_filter_mobsnvf {
	String sample_id
	String damage_type
	File vcf
	File bam
	File bai

	call bam_phi_estimation {
		input:
			sample_id = sample_id,
			bam = bam,
			damage_type = damage_type
	}
	
	call snv_mobsnvf_filter {
		input: 
			sample_id = sample_id,
			bam = bam,
			bai = bai,
			snv = vcf,
			damage_type = damage_type,
			phi_json = bam_phi_estimation.phi_json
	}

	call snv_fdr_filter {
		input:
			sample_id = sample_id,
			snv = snv_mobsnvf_filter.annotated_snv
	}

	call vcf_to_header {
		input:
			vcf = vcf,
			sample_id = sample_id
	}

	call snv_to_vcf {
		input:
			out_name = "${sample_id}_removed",
			snv = snv_fdr_filter.failed_snv,
			vcf_header = vcf_to_header.header
	}

	call vcf_mask_variants {
		input:
			sample_id = sample_id,
			vcf = vcf,
			mask_name = damage_type,
			mask_vcf = snv_to_vcf.vcf,
			mask_vcf_index = snv_to_vcf.vcf_idx
	}

	call vcf_select_variants {
		input:
			sample_id = sample_id,
			vcf = vcf_mask_variants.masked_vcf, 
			vcf_index = vcf_mask_variants.masked_vcf_index 
	}

	output {
		File phi_json = bam_phi_estimation.phi_json
		File annoated_snv = snv_mobsnvf_filter.annotated_snv
		File removed_vcf = snv_to_vcf.vcf
		File removed_vcf_index = snv_to_vcf.vcf_idx
		File selected_vcf = vcf_select_variants.selected_vcf 
		File selected_vcf_index = vcf_select_variants.selected_vcf_index
	}

}

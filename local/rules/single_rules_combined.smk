##################
# M_H_Genome_combined
##################


rule relable_hsapiens_genome:
	input:
		config["BIT_PRJ_ROOT"]+"/dataset/hsapiens/"+config["HSAPIENS_VERSION"]+"/"+config["GENOME_HSAPIENS_VERSION"]+".primary_assembly.genome.fa"
	output:
		"relabeled_hsapiens_genome.fa"
	shell:"""
		cat {input} | perl -pe 's/^>(\S+).*/>H$1/' > {output}
	"""

rule relable_mmusculus_genome:
	input:
		config["BIT_PRJ_ROOT"]+"/dataset/mmusculus/"+config["MMUSCULUS_VERSION"]+"/"+config["GENOME_MMUSCULUS_VERSION"]+".primary_assembly.genome.fa"
	output:
		"relabeled_mmusculus_genome.fa"
	shell:"""
		cat {input} | perl -pe 's/^>([^\s]+).*/>M$1/' > {output}
	"""

rule combine_genome:
	input:
		h="relabeled_hsapiens_genome.fa",
		m="relabeled_mmusculus_genome.fa"
	output:
		config["GENOME_HSAPIENS_VERSION"]+"_"+config["GENOME_MMUSCULUS_VERSION"]+".primary_assembly.genome.fa"
	shell:"""
		cat {input.h} {input.m} > {output}
	"""

ruleorder: combine_gtf > annotation

rule combine_gtf:
	input:
		h=config["BIT_PRJ_ROOT"]+"/dataset/hsapiens/"+config["HSAPIENS_VERSION"]+"/primary_assembly.annotation.gtf",
		m=config["BIT_PRJ_ROOT"]+"/dataset/mmusculus/"+config["MMUSCULUS_VERSION"]+"/primary_assembly.annotation.gtf"
	output:
		"combined_annotation_H_M.gtf.gz"
	shell:"""
		( cat {input.h} | perl -pe 'if(!m/^#/){{$_="H".$_; s/gene_name "/gene_name "H_/}}' ;\
	  	  cat {input.m} | perl -pe 'if(!m/^#/){{$_="M".$_; s/gene_name "/gene_name "M_/}}' ;\
		) | gzip > {output}
	"""


rule combine_HouseKeepingGenes:
	input:
		h=config["BIT_PRJ_ROOT"]+"/dataset/hsapiens/"+config["HSAPIENS_VERSION"]+"/rseqc.HouseKeepingGenes.bed.gz",
		m=config["BIT_PRJ_ROOT"]+"/dataset/mmusculus/"+config["MMUSCULUS_VERSION"]+"/rseqc.HouseKeepingGenes.bed.gz"
	output:
		"rseqc.HouseKeepingGenes.bed.gz"
	shell:"""
		( zcat {input.h} | perl -pe '$_="H".$_ if !m/^#/';\
		  zcat {input.m} | perl -pe '$_="M".$_ if !m/^#/'; )  | gzip > {output}
	"""


rule combine_annotation_rRNA_complete:
	input:
		h=config["BIT_PRJ_ROOT"]+"/dataset/hsapiens/" +config["HSAPIENS_VERSION"]+"{annotation}.rRNA_complete.bed",
		m=config["BIT_PRJ_ROOT"]+"/dataset/mmusculus/"+config["MMUSCULUS_VERSION"]+"{annotation}.rRNA_complete.bed"
	output:
		"{annotation}.rRNA_complete.bed"
	shell:"""
		( cat {input.h} | perl -pe '$_="H".$_ if !m/^#/';\
		  cat {input.m} | perl -pe '$_="M".$_ if !m/^#/'; ) > $@
	"""

rule combine_repat:
	input:
		h=config["BIT_PRJ_ROOT"]+"/dataset/hsapiens/"+config["HSAPIENS_VERSION"]+"/repeat_rmsk.bed.gz",
		m=config["BIT_PRJ_ROOT"]+"/dataset/mmusculus/"+config["MMUSCULUS_VERSION"]+"/repeat_rmsk.bed.gz"
	output:
		"repeat_rmsk.bed.gz"
	shell:"""
		( zcat {input.h} | perl -pe '$_="H".$_ if !m/^#/';\
	 	  zcat {input.m} | perl -pe '$_="M".$_ if !m/^#/'; \
		) | bsort -k1,1 -k2,2n -S5% | gzip > {output}
	"""

rule annotation_gtf_combined_unzip: 
    input:
        "combined_annotation_H_M.gtf.gz"
    output:
        "combined_annotation_H_M.gtf"
    shell:
        "gunzip < {input} > {output}"


rule rRNA_bed_combined_from_gtf:
    input:
        gtf="combined_annotation_H_M.gtf"
    output:
        bed="primary_assembly.annotation.rRNA_complete_combined.bed"
    shell:
        """
        awk '$3=="transcript" && $0 ~ /rRNA/' {input.gtf} \
        | awk 'match($0,/gene_id "([^"]+)"/,a) {{
            chrom = $1
            start = $4-1
            end   = $5
            name  = a[1]
            score = 0
            strand = $7
            thickStart = start
            thickEnd   = end
            itemRgb    = 0
            blockCount = 1
            blockSizes = end-start ","
            blockStarts= 0 ","
            printf("%s\t%d\t%d\t%s\t%d\t%s\t%d\t%d\t%d\t%d\t%s\t%s\\n",
                chrom, start, end, name, score, strand, thickStart, thickEnd, itemRgb, blockCount, blockSizes, blockStarts)
        }}' \
        | sort -k1,1 -k2,2n \
        > {output.bed}
        """


rule star_index_combined:
	input:
		genome=config["GENOME_ASSEMBLY"]+".primary_assembly.genome.fa",
		annot="combined_annotation_H_M.gtf"
	output:
		config["GENOME_ASSEMBLY"]+".primary_assembly.star_index_combined/"+config["STAR_VERSION"]+"/SA"
	threads: 6
	shell:"""
		mkdir -p $(dirname {output});\
		STAR --runThreadN {threads} --runMode genomeGenerate --genomeDir $(dirname {output}) --genomeFastaFiles {input.genome} --sjdbGTFfile {input.annot} --sjdbOverhang {config[STAR_sjdbOverhang]}
	"""
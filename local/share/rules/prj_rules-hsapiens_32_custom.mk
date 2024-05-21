UTIL_BAM?=/sto1/epigen/Martello_Polo_HumanEmbryo/test_align/BAM/SRR10040051.bam
 
hisat2_index/GRCh38.primary_assembly.genome_tran.1.ht2: GRCh38.primary_assembly.genome.fa primary_assembly.annotation.gtf
	mkdir hisat2_index
	cd hisat2_index;\
	conda activate epigengs_0.2;\
	hisat2_extract_splice_sites.py ../$(word 2, $^) > primary_assembly.annotation.ss;\
	hisat2_extract_exons.py ../$(word 2, $^) > primary_assembly.annotation.exons;\
	hisat2-build -p $(CORES) ../$< --ss primary_assembly.annotation.ss --exon primary_assembly.annotation.exons GRCh38.primary_assembly.genome_tran

%.gene_length.tsv: %.gtf
	conda activate epigengs_0.1;\
	featureCounts -T 8 -t exon -g gene_name -a $< -o tmp_util_bam.featureCounts $(UTIL_BAM)
	tail -n+2 tmp_util_bam.featureCounts | cut -f1,6 > $@
	rm tmp_util_bam.featureCounts*

# Gene-level exons
%.exons.bed: %.gtf
	# Gene-level exons (isoforms collapsed by ensemble gene_id)
	conda activate epigengs_0.1;\
	/home/reference_data/software/biomisc/features-from-gtf.pl $<
# Gene-level introns
%.introns.bed: %.exons.bed
	# Gene-level introns (isoforms collapsed by ensemble gene_id)
	@echo "from $<"

# ------------------- #
# Repetitive elements #
# ------------------- #
# Generate TE reference library
#
# References:
# https://github.com/Hoffmann-Lab/TEdetectionEvaluation
# https://doi.org/10.1093/bib/bbab417
#
RepeatMasker-rm405-db20140131-hg38.fa.align.gz:
	wget -O $@ "https://repeatmasker.org/genomes/hg38/RepeatMasker-rm405-db20140131/hg38.fa.align.gz"
primary_assembly.annotation.exon.symbol_count: primary_assembly.annotation.exon.bed
	cut -f 8 $< | symbol_count > $^2
primary_assembly.annotation.exon.longest_transcript.lncRNAs.bed: primary_assembly.annotation.exon.longest_transcript.bed
	grep lncRNA $< > $^2
primary_assembly.annotation.exon.longest_transcript.protein_coding..bed: primary_assembly.annotation.exon.longest_transcript.bed
	grep protein_coding $< > $^2

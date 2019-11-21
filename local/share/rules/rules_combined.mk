extern $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/basic.annotation.gtf.gz
extern $(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/basic.annotation.gtf.gz

.INTERMEDIATE:	relabeled_human_genome.fa relabeled_mouse_genome.fa
relabeled_human_genome.fa:	$(BIOINFO_REFERENCE_ROOT)/gencode/dataset/hsapiens/$(HSAPIENS_VERSION)/GRCh38.primary_assembly.genome.fa 
	cat $<  | perl -pe 's/^>([^\s]+).*/>H\1/' >  $@
	
relabeled_mouse_genome.fa:	$(BIOINFO_REFERENCE_ROOT)/gencode/dataset/mmusculus/$(MMUSCULUS_VERSION)/GRCm38.primary_assembly.genome.fa
	cat $<  | perl -pe 's/^>([^\s]+).*/>M\1/' >  $@

GRCh38_GRCm38.primary_assembly.genome.fa: relabeled_human_genome.fa relabeled_mouse_genome.fa
	cat $^ > $@

basic.annotation.gtf:	$(BIOINFO_REFERENCE_ROOT)/gencode/dataset/hsapiens/$(HSAPIENS_VERSION)/basic.annotation.gtf.gz $(BIOINFO_REFERENCE_ROOT)/gencode/dataset/mmusculus/$(MMUSCULUS_VERSION)/basic.annotation.gtf.gz
	( zcat $<  | perl -pe 'if(!m/^#/){$$_="H".$$_; s/gene_name "/gene_name "H_/}' ;\
	zcat $^2 | perl -pe 'if(!m/^#/){$$_="M".$$_; s/gene_name "/gene_name "M_/}' ;\
	) > $@

primary_assembly.annotation.gtf: $(BIOINFO_REFERENCE_ROOT)/gencode/dataset/hsapiens/$(HSAPIENS_VERSION)/primary_assembly.annotation.gtf.gz $(BIOINFO_REFERENCE_ROOT)/gencode/dataset/mmusculus/$(MMUSCULUS_VERSION)/primary_assembly.annotation.gtf.gz
	( zcat $<  | perl -pe 'if(!m/^#/){$$_="H".$$_; s/gene_name "/gene_name "H_/}' ;\
	zcat $^2 | perl -pe 'if(!m/^#/){$$_="M".$$_; s/gene_name "/gene_name "M_/}' ;\
	) > $@

rseqc.HouseKeepingGenes.bed.gz: $(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/rseqc.HouseKeepingGenes.bed.gz $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/rseqc.HouseKeepingGenes.bed.gz
	( zcat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	  zcat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; )  | gzip > $@

primary_assembly.annotation.rRNA_complete.bed:	$(BIOINFO_REFERENCE_ROOT)/gencode/dataset/hsapiens/$(HSAPIENS_VERSION)/primary_assembly.annotation.rRNA_complete.bed $(BIOINFO_REFERENCE_ROOT)/gencode/dataset/mmusculus/$(MMUSCULUS_VERSION)/primary_assembly.annotation.rRNA_complete.bed
	( cat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	cat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; ) > $@

primary_assembly.annotation.rRNA_complete.bed:	$(BIOINFO_REFERENCE_ROOT)/gencode/dataset/hsapiens/$(HSAPIENS_VERSION)/primary_assembly.annotation.rRNA_complete.bed $(BIOINFO_REFERENCE_ROOT)/gencode/dataset/mmusculus/$(MMUSCULUS_VERSION)/primary_assembly.annotation.rRNA_complete.bed
	( cat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	cat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; ) > $@

genome_chr: $(BIOINFO_REFERENCE_ROOT)/ucsc/hsapiens/hg38_20180212/genome_chr $(BIOINFO_REFERENCE_ROOT)/ucsc/mmusculus/mm10_20180212/genome_chr
	( cat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	cat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; ) > $@

repeat_rmsk.bed.gz: $(BIOINFO_REFERENCE_ROOT)/ucsc/hsapiens/hg38_20180212/repeat_rmsk.bed.gz $(BIOINFO_REFERENCE_ROOT)/ucsc/mmusculus/mm10_20180212/repeat_rmsk.bed.gz GRCh38_GRCm38.primary_assembly.genome.fa.polyAT_extended
	( zcat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	zcat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; \
	cat $^3; \
	) | bsort -k1,1 -k2,2n -S5% | gzip > $@

GRCh38_GRCm38.primary_assembly.star_index/$(STAR_VERSION)/SA:	GRCh38_GRCm38.primary_assembly.genome.fa primary_assembly.annotation.gtf
	mkdir -p $$(dirname $@);\
	STAR --runThreadN $(CORES) --runMode genomeGenerate --genomeDir $$(dirname $@) --genomeFastaFiles $< --sjdbGTFfile $^2 --sjdbOverhang 100


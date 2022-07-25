extern $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/basic.annotation.gtf.gz
extern $(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/basic.annotation.gtf.gz

GENOME_VERSION_MOUSE?=GRCm38
GENOME_VERSION_HUMAN?=GRCh38

.INTERMEDIATE:	relabeled_human_genome.fa relabeled_mouse_genome.fa
relabeled_human_genome.fa: $(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/$(GENOME_VERSION_HUMAN).primary_assembly.genome.fa 
	cat $<  | perl -pe 's/^>([^\s]+).*/>H\1/' >  $@
	
relabeled_mouse_genome.fa: $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/$(GENOME_VERSION_MOUSE).primary_assembly.genome.fa
	cat $<  | perl -pe 's/^>([^\s]+).*/>M\1/' >  $@

$(GENOME_VERSION_HUMAN)_$(GENOME_VERSION_MOUSE).primary_assembly.genome.fa: relabeled_human_genome.fa relabeled_mouse_genome.fa
	cat $^ > $@

basic.annotation.gtf: $(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/basic.annotation.gtf.gz $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/basic.annotation.gtf.gz
	( zcat $<  | perl -pe 'if(!m/^#/){$$_="H".$$_; s/gene_name "/gene_name "H_/}' ;\
	zcat $^2 | perl -pe 'if(!m/^#/){$$_="M".$$_; s/gene_name "/gene_name "M_/}' ;\
	) > $@

primary_assembly.annotation.gtf: $(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/primary_assembly.annotation.gtf.gz $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/primary_assembly.annotation.gtf.gz
	( zcat $<  | perl -pe 'if(!m/^#/){$$_="H".$$_; s/gene_name "/gene_name "H_/}' ;\
	zcat $^2 | perl -pe 'if(!m/^#/){$$_="M".$$_; s/gene_name "/gene_name "M_/}' ;\
	) > $@

rseqc.HouseKeepingGenes.bed.gz: $(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/rseqc.HouseKeepingGenes.bed.gz $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/rseqc.HouseKeepingGenes.bed.gz
	( zcat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	  zcat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; )  | gzip > $@

primary_assembly.annotation.rRNA_complete.bed:	$(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/primary_assembly.annotation.rRNA_complete.bed $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/primary_assembly.annotation.rRNA_complete.bed
	( cat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	cat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; ) > $@

primary_assembly.annotation.rRNA_complete.bed:	$(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/primary_assembly.annotation.rRNA_complete.bed $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/primary_assembly.annotation.rRNA_complete.bed
	( cat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	cat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; ) > $@

genome_chr: $(BIOINFO_REFERENCE_ROOT)/ucsc/hsapiens/hg38_20180212/genome_chr $(BIOINFO_REFERENCE_ROOT)/ucsc/mmusculus/mm10_20180212/genome_chr
	( cat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	cat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; ) > $@

repeat_rmsk.bed.gz: $(PRJ_ROOT)/dataset/hsapiens/$(HSAPIENS_VERSION)/repeat_rmsk.bed.gz $(PRJ_ROOT)/dataset/mmusculus/$(MMUSCULUS_VERSION)/repeat_rmsk.bed.gz
	( zcat $<  | perl -pe '$$_="H".$$_ if !m/^#/';\
	zcat $^2 | perl -pe '$$_="M".$$_ if !m/^#/'; \
	) | bsort -k1,1 -k2,2n -S5% | gzip > $@

$(GENOME_VERSION_HUMAN)_$(GENOME_VERSION_MOUSE).primary_assembly.star_index/$(STAR_VERSION)/SA: $(GENOME_VERSION_HUMAN)_$(GENOME_VERSION_MOUSE).primary_assembly.genome.fa primary_assembly.annotation.gtf
	mkdir -p $$(dirname $@);\
	STAR --runThreadN $(CORES) --runMode genomeGenerate --genomeDir $$(dirname $@) --genomeFastaFiles $< --sjdbGTFfile $^2 --sjdbOverhang 100


SPECIES?=human
SPECIES2?=hsapiens
SPECIES_1L?=h
UCSC_VERSION?=hg38
ENSEMBL_ARCHIVE?=aug2020

SLIDING_WINDOW_W?=100000
SLIDING_WINDOW_STEP?=50

STAR_VERSION?=$(shell STAR --version)
VERSION ?= $(shell basename `pwd`)
FTP_PREFIX=ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_$(SPECIES)/release_$(VERSION)
MARTSERVICE_URL:=http://$(ENSEMBL_ARCHIVE).ensembl.org/biomart/martservice
CORES?=32

ALL+=basic.annotation.ensg2gene_symbol2biotype.map tRNAs.gtf.gz 2wayconspseudos.gtf.gz polyAs.gtf.gz long_noncoding_RNAs.gtf.gz chr_patch_hapl_scaff.basic.annotation.gtf.gz basic.annotation.gtf.gz primary_assembly.annotation.gtf.gz chr_patch_hapl_scaff.annotation.gtf.gz annotation.gtf.gz GRC$(SPECIES_1L)38.primary_assembly.star_index/$(STAR_VERSION)/SA primary_assembly.annotation.rRNA_complete.bed


# If you don't agree we should preserve the original .gz, remove the .PRECIOUS line
.PRECIOUS: %.genome.fa.gz %.gtf.gz

%.gtf: %.gtf.gz
	zcat $< > $@

%.gtf.bed12: %.gtf
	gtf2bed12 -i < $< > $@

%.2bit: %.fa
	faToTwoBit $< $@

%.nochr.bed: %.bed
	sed -e 's/chr//g' $< > $@

tRNAs.gtf.gz 2wayconspseudos.gtf.gz polyAs.gtf.gz long_noncoding_RNAs.gtf.gz chr_patch_hapl_scaff.basic.annotation.gtf.gz basic.annotation.gtf.gz primary_assembly.annotation.gtf.gz chr_patch_hapl_scaff.annotation.gtf.gz annotation.gtf.gz: %.gtf.gz:
	wget -O $@ $(FTP_PREFIX)/gencode.v$(VERSION).$@
tRNAs.gff3.gz 2wayconspseudos.gff3.gz polyAs.gff3.gz long_noncoding_RNAs.gff3.gz chr_patch_hapl_scaff.basic.annotation.gff3.gz basic.annotation.gff3.gz primary_assembly.annotation.gff3.gz chr_patch_hapl_scaff.annotation.gff3.gz annotation.gff3.gz: %.gff3.gz:
	wget -O $@ $(FTP_PREFIX)/gencode.v$(VERSION).$@

gencode.v$(VERSION)lift37.basic.annotation.gtf.gz:
	wget -O $@ $(FTP_PREFIX)/GRCh37_mapping/$@

%.transcritp_len: %.gtf.gz
	bawk '$$0!~/^#/ && $$3=="exon"' $< | gtf2tab transcript_id | bawk '{print $$9,$$5-$$4}' | bsort -k1,1 -S10% | stat_base -g -t > $@

%.ERCC.genome.fa: ../../../../local/share/data/ERCC.fa %.genome.fa
	cat $^ > $@

%.ERCC.gtf.gz: %.gtf.gz $(TASK_ROOT)/local/share/data/ERCC.gtf
	(cat $^2; zgrep -v '^#' $<) | gzip > $@

#transcripts.fa.gz pc_transcripts.fa.gz pc_translations.fa.gz lncRNA_transcripts.fa.gz: %.fa.gz:
#	wget -O $@ $(FTP_PREFIX)/gencode.v$(VERSION).$@
%.transcripts.fa.gz:
	curl -OJ "ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_$(SPECIES)/release_$(VERSION)/$*.transcripts.fa.gz"
	
%.genome.fa.gz:
	wget -O $@ -c "$(FTP_PREFIX)/$@"

%.genome.fold.fa.gz: %.genome.fa.gz
	zcat $< | fold -w 80 | gzip > $@


#customed in makefile:
#.DOC: %.genome.fa.gz
#	GRCm38.p4.genome.fa.gz
#	GRCm38.primary_assembly.genome.fa.gz

%: %.gz
	gunzip $<

%.splitted: %.fa
	mkdir -p $@
	split_fasta -p -o -e -f .fa $< 0 $@

%.clean_id.fa: %.fa
	perl -pe 's/^(>[^\s]+).*/\1/' $< > $@ 


### Genome indices -- in HSAPIENS
#could be improved to be more general #since the genome can be the same or not, and name syntax differs form file to file, I just created the rules I needed

# NB: basic.annotation.gtf.gz.bak is kept as proof, since it's not basic.annotation somehow
# Since:
# 'diff <(less basic.annotation.gtf.gz.bak) <(zcat basic.annotation.gtf.gz)' gives plenty of differences
# 'diff <(less basic.annotation.gtf.gz.bak) less primary_assembly.annotation.gtf' gives no result (=no difference),
# so somehow primary_assembly gtf was used instead of the basic annotation

# NB: previously, in all 3 map *rules, we used cut -f [field nums] to select the fields instead of grep_columns, but from version to version, the order of fields changes so grepping is safer. still TODO, the final bawk should contain a check, maybe postponing the sed that removes "gene_[a-z]"

primary_assembly.annotation.ensg2biotype.map basic.annotation.ensg2biotype.map: %.annotation.ensg2biotype.map: %.annotation.gtf
	grep -v '#' $<  | awk '($$3=="gene"){print}' | cut -f9 | sed 's/;\s/\t/g' | grep_columns gene_id gene_type | sed -e 's/gene_[a-z]\+\s//g' | tr -d "\"" > $@

primary_assembly.annotation.ensg2gene_symbol2biotype.map basic.annotation.ensg2gene_symbol2biotype.map: %.annotation.ensg2gene_symbol2biotype.map: %.annotation.gtf
	grep -v '#' $< | awk '($$3=="gene"){print}' | cut -f9 | sed 's/;\s/\t/g' | grep_columns gene_id gene_type gene_name | sed -e 's/gene_[a-z]\+\s//g' | tr -d "\"" | bawk '{print $$1,$$3,$$2}' > $@

.META: primary_assembly.annotation.ensg2gene_symbol2biotype.map basic.annotation.ensg2gene_symbol2biotype.map
	1	gene_id		ENSG
	2	gene_name	HOTAIR
	3	gene_type	lncRNA

%.annotation.mt: %.annotation.gtf
	grep '^chrM' $< | awk '($$3=="gene"){print}' | cut -f9 | sed 's/;\s/\t/g' | grep_columns gene_id gene_type gene_name | sed -e 's/gene_[a-z]\+\s//g' | tr -d "\"" \
	| bawk '$$2=="protein_coding" {$$2="Mt_protein_coding"; print $$1,$$3,$$2} '> $@


primary_assembly.annotation.enst2transcript_name2biotype.map basic.annotation.enst2transcript_name2biotype.map: %.annotation.enst2transcript_name2biotype.map: %.annotation.gtf
	grep -v '#' $< | awk '($$3=="transcript"){print}' | cut -f9 | sed 's/;\s/\t/g' | grep_columns transcript_id transcript_type transcript_name | sed -e 's/transcript_[a-z]\+\s//g' | tr -d "\"" | bawk '{print $$1,$$3,$$2}' > $@

basic.annotation.ensg2gene_symbol2biotype.mt.map: primary_assembly.annotation.mt basic.annotation.ensg2gene_symbol2biotype.map
	translate -a -v -e NA -r <(cut -f 2- $<) 2 < $^2 | bawk '{if($$4!="NA"){$$3=$$4} print $$1,$$2,$$3}' > $@

#bowtie2_index/GRCh38.primary_assembly.genome.1.bt2 bowtie2_index/GRCm38.primary_assembly.genome.1.bt2i
bowtie2_index/%.1.bt2: %.fa
	mkdir -p bowtie2_index
	cd bowtie2_index; bowtie2-build --threads $(CORES) ../$< $*

#bowtie1_index/GRCh38.primary_assembly.genome.1.ebwt bowtie1_index/GRCm38.primary_assembly.genome.1.ebwt
bowtie1_index/%.1.ebwt: %.clean_id.fa
	mkdir -p bowtie1_index
	docker run -u `id -u`:`id -g` --rm -v $(BIOINFO_ROOT):$(BIOINFO_ROOT)  quay.io/biocontainers/bowtie:1.2.3--py37hc9558a2_0  bash -c "cd $(PWD)/bowtie1_index; bowtie-build --threads=$(CORES) ../$< $*"

#GRCh38.primary_assembly.star_index/STAR_2.5.3a

%.star_index/$(STAR_VERSION)/SA: %.genome.fa primary_assembly.annotation.gtf
	mkdir -p $$(dirname $@);
	STAR --runThreadN $(CORES) --runMode genomeGenerate --genomeDir $$(dirname $@) --genomeFastaFiles $< --sjdbGTFfile $^2 --sjdbOverhang 100 

star.primary-assembly_GTF_FA.done: GRC$(SPECIES_1L)38.primary_assembly.star_index/$(STAR_VERSION)/SA
	touch $@

%.appris_principal.gtf: %.gtf
	bawk '$$3=="transcript"' $< | grep "appris_principal" > $@

## bwa index
bwa/GRCm38.primary_assembly.genome.fa.sa: GRCm38.primary_assembly.genome.fa
	mkdir -p $$(dirname $@);\
	condactivate; \
	cd $@;\
	bwa index $<; \
	link_install ../$< $<

%.bed: %.gtf
	gtf2bed_Aronesty $< | bsort -k1,1 -k2,2n > $@

%.annotation.rRNA.bed: %.annotation.gtf
	perl -lne 'print if m/gene_type "rRNA"/ or m/gene_type "Mt_rRNA"/ or m/gene_type "Mt_tRNA"/' $< | gtf2bed_Aronesty - > $@

############################
#
#	Entrez
#

#for entrez.gene_info.gz see makefile

entrez.gene_info.ensg.map: entrez.gene_info.gz
	bawk '{print $$GeneID,$$Symbol,$$dbXrefs}' $< | perl -lane 'BEGIN{$$,="\t"} while($$F[2]=~m/Ensembl:(ENSG\d+)/g){print $$F[0],$$F[1],$$1}' > $@

%.annotation.ensg2gene_symbol2entrez2biotype.map: %.annotation.ensg2gene_symbol2biotype.map entrez.gene_info.ensg.map
	perl -lane 'BEGIN{$$,="\t"} $$F[0]=~s/\.\d+//; print @F' $< | translate -a -v -e NA -f 3 -d -j $^2 1 > $^3

.META: *.annotation.ensg2gene_symbol2entrez2biotype.map
	1	ensg		ENSG00000223972
	2	entrez		100287102
	3	entrez_name	DDX11L1
	4	gencode_name	DDX11L1
	5	biotype		transcribed_unprocessed_pseudogene

############################


repeat_rmsk.txt.gz:
	wget -O $@ http://hgdownload.soe.ucsc.edu/goldenPath/$(UCSC_VERSION)/database/rmsk.txt.gz

.META: repeat_rmsk.txt.gz
	1	bin
	2	swScore
	3	milliDiv
	4	milliDel
	5	milliIns
	6	genoName
	7	genoStart
	8	genoEnd
	9	genoLeft
	10	strand
	11	repName
	12	repClass
	13	repFamily
	14	repStart
	15	repEnd
	16	repLeft
	17	id

repeat_rmsk.bed.gz: repeat_rmsk.txt.gz
	bawk '{print $$genoName,$$genoStart,$$genoEnd,$$repName ";" $$repFamily ";" $$repClass,$$swScore,$$strand}' $< | gzip > $@
repeat_rmsk.ribosomal.bed: repeat_rmsk.txt.gz
	bawk '$$13=="rRNA" {print $$6,$$7,$$8,$$11,$$2,$$10}' $< \
	| perl -lane 'if($$F[0]=~m/_/){$$chr=shift(@F); $$chr=~m/chr[^_]+_([^_]+)_?/; $$chr=$$1; $$chr=~s/v(\d+)$$/.\1/; $$_=$$chr."\t".join("\t",@F);} print ' \
	| bawk '{print $$0,$$2,$$3,0,1,$$3-$$2",",0","}' > $@                  * to bed12*

%.annotation.rRNA_complete.bed: %.annotation.rRNA.bed repeat_rmsk.ribosomal.bed
	bsort -k1,1 -k2,2n $^ >$@

%.gtf.most_3P_exon: %.gtf
	 grep -v '^#' $< | gtf2tab gene_name | bawk '$$3=="UTR" || $$3=="exon" {if($$7=="+"){b=$$4}else{b=-$$5} print $$9, b, $$0}' | find_best 1 2 | cut -f 3- | bsort -k1,1V -k4,4n -S5% > $@

%.fa.polyA: %.fa
	repeat_fasta_pipe 'tr -d "\n" | perl -lne "BEGIN{\$$,="\""\t"\""} while(m/(?:A+.A{4,}.A+)/g){\$$l=length(\$$&); print pos()-\$$l,pos(),\$$&}" | append_each_row  -B $$HEADER' < $<\
	| union --allow-duplicates -s | bawk '$$3-$$2>12' > $@
%.fa.polyT: %.fa
	repeat_fasta_pipe 'tr -d "\n" | perl -lne "BEGIN{\$$,="\""\t"\""} while(m/(?:T+.T{4,}.T+)/g){\$$l=length(\$$&); print pos()-\$$l,pos(),\$$&}" | append_each_row  -B $$HEADER' < $<\
	| union --allow-duplicates -s | bawk '$$3-$$2>12' > $@

%.fa.polyAT_extended: %.fa.polyA %.fa.polyT
	cat $^ | bsort -k 1,1 -k2,2n | bawk '{b=$$2-100; if(b<0){b=0} print $$1,b,$$3+100,"polyAT"}' > $@

%.fa.fai: %.fa
	samtools faidx $<

%.sorted.gtf: %.gtf
	gff3sort.pl $< > $@

%.sorted.gtf.gz: %.sorted.gtf
	bgzip $<

%.sorted.gtf.gz.tbi: %.sorted.gtf.gz
	tabix $<

basic.annotation.gene_positions: basic.annotation.gtf.gz
	bawk '$$0!~/^#/ && $$3=="gene"' $< | gtf2tab gene_name | bawk '{print $$1,$$4,$$5,$$9}' > $@

rseqc.HouseKeepingGenes.bed.gz:
	wget -O $@ https://sourceforge.net/projects/rseqc/files/BED/$(SPECIES_RSEQC).HouseKeepingGenes.bed.gz/download

primary_assembly.annotation.exon.tab: primary_assembly.annotation.gtf
	grep -v '#' $< | awk '($$3=="exon"){print}' | gtf2tab exon gene_id transcript_id gene_type gene_name transcript_type transcript_name exon_number exon_id level transcript_support_level tag havana_gene havana_transcript > $@

.META: primary_assembly.annotation.exon.tab
	1	chr
	2	source
	3	type
	4	b
	5	e
	6	NA1
	7	strand
	8	NA2
	9	NA3
	10	exon
	11	gene_id
	12	transcript_id
	13	gene_type
	14	gene_name
	15	transcript_type
	16	transcript_name
	17	exon_number
	18	exon_id
	19	level
	20	transcript_support_level
	21	tag
	22	havana_gene
	23	havana_transcript


%.header_added.gz: %.gz
	(bawk -M $< | cut -f 2 | transpose; zcat $< ) | gzip > $@

%.header_added: %
	(bawk -M $< | cut -f 2 | transpose; cat $< ) > $@

ucsc_$(UCSC_VERSION).chrom.sizes: 
	wget -O $@ http://hgdownload.cse.ucsc.edu/goldenPath/$(UCSC_VERSION)/bigZips/$(UCSC_VERSION).chrom.sizes

%.tss.bed: %.gtf
	python3 ../../../local/src/gtf2tss.py $< transcript > $@
%.tss.avg.bed: basic.annotation.tss.bed
	bawk '{print $$1";"$$4";"$$5";"$$6,$$2}' $< | bsort -k1,1 | stat_base -g -a | perl -pe 's/\.\d+$$//' | tr ";" "\t" | bawk '{print $$1,$$5,$$5+1,$$2,$$3,$$4}' > $@

%.biotype: % primary_assembly.annotation.ensg2gene_symbol2biotype.map
	cat $< | translate -f 2 -d -a -r  $^2 4 | bawk '{print $$1~4,$$8}' > $@

%.annotation.entrez2gene_name.map: %.annotation.enst2transcript_name2biotype2entrez.map
	bawk '{print $$entrez,$$transcript_name}' $< | perl -pe 's/-\d+$$//' > $@

.META: *.annotation.entrez2gene_name.map
	1	entrez	NA
	2	gene_name	DDX11L1-202

%.exon.bed: %.gtf
	bawk '$$3=="exon"' $< | gff2tab gene_name transcript_type | bawk '{print $$1,$$4,$$5,$$9,"0",$$7,$$10}' | bsort | uniq | bedtools sort > $@
%.merged.bed: %.bed
	bedtools merge -i $< > $@

chrom.info:
	mysql --user=genome --host=genome-mysql.cse.ucsc.edu -A -e \
        "select chrom, size from $(UCSC_VERSION).chromInfo"  > $@

%.genome.windows.fa.gz: chrom.info %.genome.fa
	bedtools makewindows -g $< -w $(SLIDING_WINDOW_W) -s $$(bawk 'BEGIN{print $(SLIDING_WINDOW_W)-$(SLIDING_WINDOW_STEP)}') | bedtools getfasta -fi $^2 -bed - | gzip > $@


#########################################
#
#	homology
#

mmusculus.ensembl_mart.homolog.gz:
	sed 's/__SPECIES__/hsapiens/g; s/__HOMOLOG_SPECIES__/mmusculus/g' < $(PRJ_ROOT)/local/src/ensembl_mart_hortologous.xml > $@.tmp
	wget -q -O - --post-file $@.tmp $(MARTSERVICE_URL) | gzip > $@
	rm $@.tmp

.META: *.mart.homolog.gz *.mart.homolog.one2one_through_gene_name.gz *.mart.homolog.one2one_through_gene_name.missing_with_description.gz
	1	ensembl_gene                 
	2	homolog_gene
	3	orthology_type              
	4	subtype                      
	5	orthology_confidence         
	6	perc_id                      
	7	canonical_transcript_protein 
	8	ensembl_peptide              
	9	chromosome                 
	10	chrom_start                  
	11	chrom_end                    
	12	perc_id_r1                   
	13	gene_name
	14	homolog_gene_name

%.mart.homolog.one2one_through_gene_name.gz: %.mart.homolog.gz gene-name.map.gz ../../%/$(VERSION)/gene-name.map.gz
	(\
		bawk '$$homolog_gene && $$orthology_type=="ortholog_one2one"' $<;\
		bawk '$$homolog_gene && $$orthology_type!="ortholog_one2one"' $<\
		| translate -a <(zcat $^2) 1 \
		| translate -a -k <(	bawk '{print $$2,$$1}' $^3 \
					| collapsesets 2 | grep -v ';'\            *take only names associated to only one homolog_gene*
					| bawk '{print $$2,$$1}'\
			 	  ) 3 \
		| bawk 'BEGIN{IGNORECASE = 1} $$2==$$4 {print $$1,$$3,$$5"_uniq_through_gene_name",$$6~14}' \
	) \
	| translate -a -r <(zcat $^2) 1 \
	| translate -a -r <(zcat $^3) 2 \
	| gzip > $@


%.mart.homolog.one2one_through_gene_name.missing_with_description.pre.gz: %.mart.homolog.gz gene-readable.map.gz ../../%/$(VERSION)/gene-readable.map.gz 
	bawk '!$$homolog_gene' $<\
	| translate -k -a <(bawk '$$description {print $$gene_id,$$gene_name,$$description}' $^2 | perl -pe 's/\s+\[.*//' | sort | uniq \
				| translate -a -f 3 -d -k  <(bawk '{print $$gene_id,$$gene_name,$$description}' $^3 | perl -pe 's/\s+\[.*//' | sort | uniq) 3 \
		) 1 \
	| grep -v ';' \         *take only description associated to only one gene*
	| gzip > $@

%.mart.homolog.one2one_through_gene_name.missing_with_description.gz: %.mart.homolog.one2one_through_gene_name.gz %.mart.homolog.one2one_through_gene_name.missing_with_description.pre.gz
	(zcat $<;\
	 bawk '{print $$1,$$4,"ortholog_through_description","NA","NA","NA","NA","NA","NA","NA","NA","NA",$$2,$$5}' $^2;\
	) | gzip > $@



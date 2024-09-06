SPECIES?=human
SPECIES2?=hsapiens
GENOME_VERSION?=GRCh38
UCSC_VERSION?=hg38
ENSEMBL_ARCHIVE?=aug2020

SLIDING_WINDOW_W?=100000
SLIDING_WINDOW_STEP?=50

STAR_VERSION?=$(shell STAR --version)
VERSION ?= $(shell basename `pwd`)
FTP_PREFIX=http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_$(SPECIES)/release_$(VERSION)
MARTSERVICE_URL:=http://$(ENSEMBL_ARCHIVE).archive.ensembl.org/biomart/martservice
CORES?=32

ALL+=basic.annotation.ensg2gene_symbol2biotype.map tRNAs.gtf.gz 2wayconspseudos.gtf.gz polyAs.gtf.gz long_noncoding_RNAs.gtf.gz chr_patch_hapl_scaff.basic.annotation.gtf.gz basic.annotation.gtf.gz primary_assembly.annotation.gtf.gz chr_patch_hapl_scaff.annotation.gtf.gz annotation.gtf.gz $(GENOME_VERSION).primary_assembly.star_index/$(STAR_VERSION)/SA primary_assembly.annotation.rRNA_complete.bed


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

%.fa: $(GENOME_VERSION).primary_assembly.genome.fa %.bed
	bedtools getfasta -fi $< -bed $^2 -fo $@ -name+

%.clean_chr.bed: %.bed
	bawk '$$1!~/_/' $< > $@
%.clean_chr.bed.gz: %.bed.gz
	bawk '$$1!~/_/' $< | gzip > $@

EntrezGene.map.gz:
	wget -O $@ $(FTP_PREFIX)/gencode.v$(VERSION).metadata.EntrezGene.gz
EntrezGene.ensg.map.gz: EntrezGene.map.gz chr_patch_hapl_scaff.annotation.ensg2enst.map
	zcat $< | translate -a -f 2 $^2 1 | gzip > $@
RefSeq.map.gz:
	wget -O $@ $(FTP_PREFIX)/gencode.$(VERSION).metadata.RefSeq.gz

tRNAs.gtf.gz 2wayconspseudos.gtf.gz polyAs.gtf.gz long_noncoding_RNAs.gtf.gz chr_patch_hapl_scaff.basic.annotation.gtf.gz basic.annotation.gtf.gz primary_assembly.annotation.gtf.gz chr_patch_hapl_scaff.annotation.gtf.gz annotation.gtf.gz: %.gtf.gz:
	wget -O $@ $(FTP_PREFIX)/gencode.v$(VERSION).$@
tRNAs.gff3.gz 2wayconspseudos.gff3.gz polyAs.gff3.gz long_noncoding_RNAs.gff3.gz chr_patch_hapl_scaff.basic.annotation.gff3.gz basic.annotation.gff3.gz primary_assembly.annotation.gff3.gz chr_patch_hapl_scaff.annotation.gff3.gz annotation.gff3.gz: %.gff3.gz:
	wget -O $@ $(FTP_PREFIX)/gencode.v$(VERSION).$@

gencode.v$(VERSION)lift37.basic.annotation.gtf.gz:
	wget -O $@ $(FTP_PREFIX)/GRCh37_mapping/$@

%.transcript_len: %.gtf.gz
	bawk '$$0!~/^#/ && $$3=="exon"' $< | gtf2tab transcript_id | bawk '{print $$9,$$5-$$4}' | bsort -k1,1 -S10% | stat_base -g -t > $@

%.ERCC.genome.fa: ../../../../local/share/data/ERCC.fa %.genome.fa
	cat $^ > $@

%.ERCC.gtf.gz: %.gtf.gz $(TASK_ROOT)/local/share/data/ERCC.gtf
	(cat $^2; zgrep -v '^#' $<) | gzip > $@

#%.transcripts.fa.gz:
#	wget -O $@ $(FTP_PREFIX)/gencode.$(VERSION).$*.fa.gz
transcripts.fa.gz pc_transcripts.fa.gz pc_translations.fa.gz lncRNA_transcripts.fa.gz: %.fa.gz:
	wget -O $@ $(FTP_PREFIX)/gencode.v$(VERSION).$@
#transcripts.longest.fa.gz
%.longest.fa.gz: %.fa.gz
	zcat $< | fasta2oneline | tr "|" "\t" | sed 's/\t\t/\t/' | find_best 6 7 | awk -F"\t" '{print ">"$$1 "\t" $$6; print $$NF}' | fold -w 60 | gzip > $@

transcripts_fasta_dir: transcripts.fa.gz
	rm -rf $@
	mkdir -p $@
	zcat $< | tr "|" "\t" | perl -pe 's/\.\d+\t/\t/ if m/^>/' | split_fasta -p -o -e -f .fa /dev/stdin 0 $@
	cd $@; ls | grep 'fa$$' | parallel -j $(CORES) gzip
	
%.genome.fa.gz:
	wget -O $@ -c "$(FTP_PREFIX)/$@"

%.genome.fold.fa.gz: %.genome.fa.gz
	zcat $< | fold -w 80 | gzip > $@

%.fa: %.fa.gz
	zcat $< > $@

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

%.no_pseudogene.annotation.gtf: %.annotation.gtf
	perl -lne '@F=split(/\t/); print if $$F[8]!~/gene_type "[^"]*pseudogene[^"]*"/' $< > $@

%.protein_coding.annotation.gtf: %.annotation.gtf
	perl -lne '@F=split(/\t/); print if $$F[8]=~/gene_type "protein_coding"/' $< > $@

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
%.annotation.ensg2enst.map: %.annotation.gtf
	grep -v '#' $< | awk '($$3=="transcript"){print}' | cut -f9 | sed 's/;\s/\t/g' | grep_columns transcript_id gene_id | sed -e 's/transcript_id\+\s//g; s/gene_id\+\s//g; s/"//g' > $@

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

star.primary-assembly_GTF_FA.done: $(GENOME_VERSION).primary_assembly.star_index/$(STAR_VERSION)/SA
	touch $@

%.appris_principal.gtf: %.gtf
	bawk '$$3=="transcript"' $< | grep "appris_principal" > $@

## bwa index
bwa/%.primary_assembly.genome.fa.sa: %.primary_assembly.genome.fa
	mkdir -p $$(dirname $@);\
	condactivate; \
	cd $$(dirname $@);\
	bwa index -a bwtsw $<; \
	link_install ../$< $<

%.bed: %.gtf
	gtf2bed_Aronesty $< | bsort -k1,1 -k2,2n > $@

%.annotation.rRNA.bed: %.annotation.gtf
	perl -lne 'print if m/gene_type "rRNA"/ or m/gene_type "Mt_rRNA"/ or m/gene_type "Mt_tRNA"/' $< | gtf2bed_Aronesty - > $@
%.annotation.gtf.rRNA_genes: %.annotation.gtf.gz
	zcat $< | perl -lne 'if(m/gene_type "rRNA"/ or m/gene_type "Mt_rRNA"/ or m/gene_type "Mt_tRNA"/){ m/gene_id "(ENSG\d+)/; print $$1 }' | sort -u > $@

############################
#
#	Entrez
#

#for entrez.gene_info.gz see makefile
# wget -O Mus_musculus.gene_info.gz http://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz

entrez.gene_info.ensg.map: entrez.gene_info.gz
	bawk '{print $$GeneID,$$Symbol,$$dbXrefs}' $< | perl -lane 'BEGIN{$$,="\t"} while($$F[2]=~m/Ensembl:(ENS(MUS)?G\d+)/g){print $$F[0],$$F[1],$$1}' > $@

%.annotation.ensg2gene_symbol2entrez2biotype.map: %.annotation.ensg2gene_symbol2biotype.map entrez.gene_info.ensg.map
	perl -lane 'BEGIN{$$,="\t"} $$F[0]=~s/\.\d+//; print @F' $< | translate -a -v -e NA -f 3 -d -j $^2 1 > $@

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
	bawk '{print $$genoName,$$genoStart,$$genoEnd,$$repName ";" $$repFamily ";" $$repClass,$$swScore,$$strand}' $< | tr -d '?' | gzip > $@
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

rseqc.HouseKeepingGenes.bed.gz: $(PRJ_ROOT)/local/share/data/rseqc.HouseKeepingGenes.$(GENOME_VERSION).bed.gz
	cp $< $@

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
	bawk '$$3=="exon"' $< \
	| gff2tab transcript_id transcript_type gene_name\
	| bawk '{print $$1,$$4-1,$$5,$$9,"0",$$7,$$10,$$11}' | bsort | uniq | bedtools sort > $@


.META: *.exon.bed
	1	chr	chr1
	2	start	11868
	3	end	12227
	4	transcriot_id	ENST00000456328.2
	5	score	0
	6	strand	+
	7	transcript_type	lncRNA
	8	gene_name	DDX11L2	

%.exon_number.bed: %.gtf
	bawk '$$3=="exon"' $< \
	| gff2tab transcript_id transcript_type gene_name exon_number\
       	| bawk '{if($$12==1) exon="first"; else exon="other"; print $$1,$$4-1,$$5,$$9,"0",$$7,$$10,$$11,exon}' | bsort | uniq | bedtools sort > $@

%.transcript.bed: %.gtf
	bawk '$$3=="transcript"' $< \
	| gff2tab transcript_id transcript_type gene_name\
	| bawk '{print $$1,$$4-1,$$5,$$9,"0",$$7,$$10,$$11}' | bsort | uniq | bedtools sort > $@

%.no_exons.bed: %.exon.merged.bed chrom.info
	bedtools sort < $< | bedtools complement -i - -g $^2 > $@

%.merged.bed: %.bed
	bedtools merge -i $< -c 4 -o distinct > $@

%.exon.longest_transcript.bed: transcripts.longest.fa.gz %.exon.bed
	filter_1col 4 <(zgrep '^>' $< | sed 's/^>//' | cut -f 1) < $^2 > $@
%.tss.longest_transcript.bed: transcripts.longest.fa.gz %.tss.bed
	filter_1col 7 <(zgrep '^>' $< | sed 's/^>//' | cut -f 1) < $^2 | cut -f 1,2,3,4,5,6 > $@

retained_intron_genes: basic.annotation.gtf
	grep -v '#' $< | awk '($$3=="transcript"){print}' | cut -f9 | sed 's/;\s/\t/g' | grep_columns gene_id transcript_type | sed -e 's/gene_[a-z]\+\s//g; s/transcript_[a-z]\+\s//g' | tr -d "\"" | collapsesets 2 | bawk '$$2=="retained_intron"' > $@

.DOC: retained_intron_genes
	genes that have all transcripts marked as retained_intron

basic.annotation.ensg2gene_symbol2biotype.retained_intron.map: retained_intron_genes basic.annotation.ensg2gene_symbol2biotype.map
	translate -a -r -v -e "no_retained_intron" $< 1 < $^2 | bawk '{if($$4=="retained_intron")$$3="retained_intron"; print $$1~3}' > $@

#chrom.info.alt: chrom.info
#	perl -lne 'print; print if s/chr\w_([^_\s]+)\w*/\1\t/' $< > $@
chrom.info.alt: chrom.info
	perl -lne 'print; print if s/chr[^_]+_([^_\s]+)v(\d+)\w*/\1.\2/' $< > $@
annotation.ensg2gene_symbol2biotype.map2: annotation.ensg2gene_symbol2biotype.map
	bawk '{split($$1,a,"."); print a[1],$$2,$$3}' $< > $^2



# genomic regions that are intronic, excluding the exonic portions inside introns
%.annotation.non_redundant_introns.bed: %.annotation.transcript.merged.bed %.annotation.no_exons.bed
	bedtools intersect -a $< -b $^2 > $@

primary_assembly.annotation.ensg2enst2gene_symbol.map: primary_assembly.annotation.ensg2enst.map primary_assembly.annotation.ensg2gene_symbol2biotype.map
	cat $< | translate -a -d -j $^2 1 | bawk '{print $$4,$$1,$$2,$$3}' > $@

primary_assembly.ensg2gene_symbol2biotype2enst2transcript_name.map.gz: primary_assembly.annotation.gtf
	grep -v '#' $< | awk '($$3=="transcript"){print}' | cut -f9 | sed 's/;\s/\t/g' | grep_columns transcript_id transcript_type transcript_name gene_id gene_type gene_name | sed -e 's/transcript_[a-z]\+\s//g' -e 's/gene_[a-z]\+\s//g' | tr -d "\"" | gzip > $^2

primary_assembly.annotation.biotype_%.bed: primary_assembly.annotation.bed primary_assembly.annotation.ensg2enst2gene_symbol.map
	cat $< | translate -a $^2 4 | bawk '$$7=="$*"{print $$1~4,$$8~15}' > $@

basic.annotation.enst2gene_biotype2gene_name2transcript_biotype.map: primary_assembly.annotation.gtf
	grep -v '#' $< | awk '($$3=="transcript"){print}' | cut -f9 | sed 's/;\s/\t/g' | grep_columns transcript_id gene_name transcript_type gene_type | sed -e 's/transcript_[a-z]\+\s//g' -e 's/gene_[a-z]\+\s//g' | tr -d "\"" > $@

transcripts.txid.fa: transcripts.fa.gz
	zcat $< | perl -pe 's/\|ENS.*// if m/^>/' > $@

basic.annotation.exon.longest_or_not.bed: transcripts.longest.fa.gz basic.annotation.exon.bed
	translate -a -v -e 0 -r <(zgrep '^>' $< | sed 's/^>//' | bawk '{print $$1,1}') 4 < $^2 > $@

basic.annotation.exon.longest_or_not.ensg.bed: primary_assembly.annotation.ensg2enst.map basic.annotation.exon.longest_or_not.bed
	translate -a -f 2 -r $< 4 < $^2 > $@
primary_assembly.annotation.exon.longest_transcript.bed: transcripts.longest.fa.gz primary_assembly.annotation.exon.bed
	filter_1col 4 <(zgrep '^>' $< | sed 's/^>//' | cut -f 1) < $^2 > $^3

basic.annotation.longest_transcript.bed: basic.annotation.exon.longest_transcript.bed
	bawk '{print $$8";"$$1";"$$6,$$2; print $$8";"$$1";"$$6,$$3}' $< | bsort -k1,1 | stat_base -g -l -b | tr ";" "\t" | bawk '{print $$2,$$4,$$5,$$1,$$3}' > $@

basic.annotation.gene.bed: basic.annotation.gtf
	bawk '$$3=="gene"' $< | gtf2tab gene_name | bawk '{print $$1,$$4,$$5,$$9,$$7}' | find_best 4 2 > $@


basic.annotation.exon.longest_transcript.db: basic.annotation.exon.longest_transcript.bed
	rm -f $@
	conda activate /sto1/ref/miniconda2/envs/bit_rnaseq_2.8/envs/sqlite;\
	sqlite3 $@ <<<'create table exons (chr text, b int, e int, transcript_id text, score int, strand text, transcript_type text, gene_name text);'
	@echo -e "\n\n\n\tDO BY HAND\nsqlite3 $@\nsqlite> .separator "\""\t"\""\nsqlite>.import $< exons\n"

chrom.info:
	wget -O >(zcat | bawk '{print $$1,1,$$2}' | bedtools sort | cut -f 1,3 > $@) http://hgdownload.cse.ucsc.edu/goldenpath/$(UCSC_VERSION)/database/chromInfo.txt.gz

chrom.info.no_alt: chrom.info
	grep -v "_" $< > $@

%.chrom.info: %.fa.fai
	cut -f1,2 $< | awk 'BEGIN{print "chrom\tsize"};{print}' > $@

%.genome.windows.fa.gz: chrom.info %.genome.fa
	bedtools makewindows -g $< -w $(SLIDING_WINDOW_W) -s $$(bawk 'BEGIN{print $(SLIDING_WINDOW_W)-$(SLIDING_WINDOW_STEP)}') | bedtools getfasta -fi $^2 -bed - | gzip > $@

#https://genome.ucsc.edu/cgi-bin/hgTables?db=hg19&hgta_table=knownToEnsembl
hg19.knownToEnsembl:
	mysql --user=genome --host=genome-euro-mysql.soe.ucsc.edu -A -e "select * from hg19.knownToEnsembl" > $@


#########################################
#
#	homology and conservation
#

ensembl_mart.$(SPECIES_HOMOLOG).homolog.gz:
	wget -O - 'http://feb2021.archive.ensembl.org/biomart/martservice?query=$(shell sed 's/__SPECIES__/$(SPECIES2)/g; s/__SPECIES_HOMOLOG__/$(SPECIES_HOMOLOG)/g;' < $(PRJ_ROOT)/local/src/ensembl_mart_hortologous2.xml | tr -d "\n")' \
	| gzip > $@

.META: ensembl_mart.*.homolog.gz ensembl_mart.*.homolog.one2one_through_gene_name.gz
	1	ensembl_gene_id
	2	external_gene_name
	3	homolog_ensembl_gene
	4	homolog_associated_gene_name
	5	homolog_orthology_type
	6	homolog_orthology_confidence
	7	homolog_perc_id
	8	homolog_perc_id_r1
	9	homolog_subtype
	10	homolog_wga_coverage
	11	homolog_goc_score

ensembl_mart.%.homolog.one2one_through_gene_name.gz: ensembl_mart.%.homolog.gz
	bawk 'BEGIN{IGNORECASE = 1} $$homolog_orthology_type=="ortholog_one2one" || $$external_gene_name==$$homolog_associated_gene_name' $< \
	| find_best 2 6 | gzip > $@

ensembl_mart.hsapiens.homolog.one2one_through_gene_name.gencode_name.gz: ensembl_mart.hsapiens.homolog.one2one_through_gene_name.gz basic.annotation.ensg2gene_symbol2biotype.map
	zcat $< | translate -a -v -e NA <(bawk '{print $$gene_id,$$gene_name}' $^2 | perl -pe 's/\.\d+\t/\t/') 1 | gzip > $@

cpgIslandtxt.gz:
	wget -O $@ https://hgdownload.soe.ucsc.edu/goldenPath/$(UCSC_VERSION)/database/cpgIslandExt.txt.gz

hg19ToHg38.over.chain.gz:
	wget -O $@ https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/$@

hg18ToHg38.over.chain.gz:
	wget -O $@ https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz 

mm9ToMm10.over.chain.gz:
	wget -O $@ 'https://hgdownload.soe.ucsc.edu/goldenPath/mm9/liftOver/$@'

phastCons30way.bw:
	wget -O $@ http://hgdownload.soe.ucsc.edu/goldenPath/$(UCSC_VERSION)/phastCons30way/$(UCSC_VERSION).phastCons30way.bw


############################################
#
# Gap and blacklist
#

gap.txt.gz:
	wget -O $@ https://hgdownload.cse.ucsc.edu/goldenPath/$(UCSC_VERSION)/database/gap.txt.gz
gap.bed: gap.txt.gz
	zcat $< | cut -f 2-4,8 > $@

%.tss.1500_500.bed: %.tss.bed chrom.info.alt
	bedtools slop -l 1500 -r 500 -s -i $< -g $^2 > $@

encode_blacklisted_regions.mm10.bed:
	curl -OJ https://encode-public.s3.amazonaws.com/2016/10/16/4210cb5e-8d51-4766-8659-268953630e39/ENCFF547MET.bed.gz
	gzip -d ENCFF547MET.bed.gz
	ln -s ENCFF547MET.bed $@

encode_blacklisted_regions.hg38.bed:
	curl -OJ https://encode-public.s3.amazonaws.com/2020/05/05/bc5dcc02-eafb-4471-aba0-4ebc7ee8c3e6/ENCFF356LFX.bed.gz
	gzip -d ENCFF356LFX.bed.gz
	ln -s ENCFF356LFX.bed $@

mm9-blacklist.bed.gz:
	curl -OJ https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/Blacklist_v1/mm9-blacklist.bed.gz

mm10-blacklist.v2.bed.gz:
	curl -OJ https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/mm10-blacklist.v2.bed.gz

shuffle_blacklist.bed: gap.bed encode_blacklisted_regions.$(UCSC_VERSION).bed
	cut -f -3 $^ | bedtools sort | bedtools merge > $@ 

chrom.info.no_alt.%.shuffle_blacklist.bed: chrom.info.no_alt %.shuffle_blacklist.bed
	bedtools subtract -a <(bawk 'NR>1{print $$1,0,$$2}' $<) -b $^2 > $@


# ------------------- #
#  RefSeq annotation  #
# ------------------- #

# https://genome.ucsc.edu/cgi-bin/hgTables
ncbiRefSeq.bed:
	mysql --user=genome -N --host=genome-mysql.cse.ucsc.edu -A -D $(UCSC_VERSION) -e "select chrom,txStart,txEnd,strand,name,name2 from refGene" > $@

Refseq2Gene.txt: ncbiRefSeq.bed
	cut -f5,6 $< | sort -u > $@

#primary_assembly.annotation.ensg2gene_symbol2biotype2RefSeq.map
%.annotation.ensg2gene_symbol2biotype2RefSeq.map: %.annotation.ensg2gene_symbol2biotype.map Refseq2Gene.txt
	cat $< | translate -a -d -j -v -e "." -f 2 $^2 2 > $@

.META: *.annotation.ensg2gene_symbol2biotype2RefSeq.map
	1	Gene_ID	ENSG00000223972.5
	2	Gene_name	DDX11L1
	3	Gene_RefSeq	NR_046018
	4	biotype	transcribed_unprocessed_pseudogene

%.annotation.exon.refseq: %.annotation.exon.bed %.annotation.ensg2gene_symbol2biotype2RefSeq.map
	cat $< | translate -a -d -j -v -e "." -f 2 <(cut -f 1,2,3 $^2) 8 > $@

ncbiRefSeq.tss.bed: ncbiRefSeq.bed
	( bawk '$$1!~/alt/ && $$1!~/fix/ && $$1!~/Un/ && $$1!~/random/ && 	        $$4 == "+" ' $< | bsort -k6,6 -k1,1 -k2,2n | groupBy -i - -g 1,4,6 -c 2 -o min | bawk '{print $$1,$$4,$$4+1,$$3,".",$$2}'; \
	  bawk '$$1!~/alt/ && $$1!~/fix/ && $$1!~/Un/ && $$1!~/random/ &&               $$4 == "-" ' $< | bsort -k6,6 -k1,1 -k2,2n | groupBy -i - -g 1,4,6 -c 3 -o max | bawk '{print $$1,$$4,$$4+1,$$3,".",$$2}'; \
	) | bedtools sort > $@

ncbiRefSeq.tss.protein_coding.bed: ncbiRefSeq.bed
	( bawk '$$1!~/alt/ && $$1!~/fix/ && $$1!~/Un/ && $$1!~/random/ && $$5~/^NM_/ && $$4 == "+" ' $< | bsort -k6,6 -k1,1 -k2,2n | groupBy -i - -g 1,4,6 -c 2 -o min | bawk '{print $$1,$$4,$$4+1,$$3,".",$$2}'; \
	  bawk '$$1!~/alt/ && $$1!~/fix/ && $$1!~/Un/ && $$1!~/random/ && $$5~/^NM_/ && $$4 == "-" ' $< | bsort -k6,6 -k1,1 -k2,2n | groupBy -i - -g 1,4,6 -c 3 -o max | bawk '{print $$1,$$4,$$4+1,$$3,".",$$2}'; \
	) | bedtools sort > $@

ncbiRefSeq.tss.uniq.bed: ncbiRefSeq.tss.bed
	filter_1col -v 4 <(cut -f4 $< | sort | uniq -d) < $< > $@

ncbiRefSeq.tss.%1500_500.bed: ncbiRefSeq.tss.%bed chrom.info.alt
	bedtools slop -l 1500 -r 500 -s -i $< -g $^2 > $@


# ------------------ #
#  Salmon reference  #
# ------------------ #

# https://combine-lab.github.io/alevin-tutorial/2019/selective-alignment/

%.decoys.txt: %.primary_assembly.genome.fa.gz
	zcat $< | grep "^>" | cut -d " " -f 1 > $@; \
	sed -i -e 's/>//g' $@
%.gentrome.fa.gz: transcripts.fa.gz %.primary_assembly.genome.fa.gz
	cat $< $^2 > $@
%_salmon_index/pos.bin: %.gentrome.fa.gz %.decoys.txt
	conda activate salmon; \
	salmon index -t $< -d $^2 -p $(CORES) -i `dirname $@` --gencode

salmon_index_no_decoy/pos.bin: transcripts.fa.gz
	salmon index -p $(CORES) -t $< -i `dirname $@`

%.fa.nsq: %.fa
	makeblastdb -in $< -dbtype nucl



# ---------------- #
#  RSEM reference  #
# ---------------- #

#STAR_PATH=$(shell which STAR)
STAR_PATH=/sto1/ref/miniconda2/envs/bit_rnaseq_3/bin/

# https://deweylab.github.io/RSEM/README.html
RSEM/$(GENOME_VERSION).primary_assembly.star_index.rsem_ref: primary_assembly.annotation.gtf $(GENOME_VERSION).primary_assembly.genome.fa
	conda activate isoFarm_Env; \
	mkdir -p `dirname $@`; \
	rsem-prepare-reference \
		--gtf $< \
		--star --star-path $(STAR_PATH) \
		-p $(CORES) \
		$^2 $@


# ------------------ #
#  DEXSeq reference  #
# ------------------ #

DAXSEQ_PATH=/sto1/ref/miniconda2/envs/isoFarm_Env/lib/R/library/DEXSeq/python_scripts

Homo_sapiens.GRCh38.$(ENSEMBL_RELEASE).gtf.gz:
	wget 'https://ftp.ensembl.org/pub/release-$(ENSEMBL_RELEASE)/gtf/homo_sapiens/Homo_sapiens.GRCh38.$(ENSEMBL_RELEASE).gtf.gz' 

Homo_sapiens.GRCh38.$(ENSEMBL_RELEASE).gff: Homo_sapiens.GRCh38.$(ENSEMBL_RELEASE).gtf.gz
	conda activate isoFarm_Env; \
	python $(DAXSEQ_PATH)/dexseq_prepare_annotation.py --aggregate no <(zcat $<) $@.tmp; \
	bawk '{print "chr"$$0}' $@.tmp > $@


# -------------- #
#  MANE Project  #
# -------------- #

MANE.GRCh38.v$(MANE_VERSION).ensembl_genomic.gtf.gz:
	wget 'https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_$(MANE_VERSION)/MANE.GRCh38.v$(MANE_VERSION).ensembl_genomic.gtf.gz' 

MANE.GRCh38.v$(MANE_VERSION).refseq_genomic.gtf.gz:
	wget 'https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_$(MANE_VERSION)/MANE.GRCh38.v$(MANE_VERSION).refseq_genomic.gtf.gz'

MANE.GRCh38.v1.1.refseq_genomic.Symbol.tss.bed: MANE.GRCh38.v1.1.refseq_genomic.tss.bed entrez.gene_info.gz
	sed "s/GeneID://" < $< | translate <(bawk '{print $$GeneID,$$Symbol}' $^2 ) 4 | cut -f -6 | bedtools sort | uniq > $@


# ----------- #
# Metadensity #
# ----------- #

hg38.knownToEnsembl.gz:
	@echo 'GENCODE Version specific'
	@echo 'Downloaded from: http://genome.ucsc.edu/cgi-bin/hgTables?db=hg38&hgta_track=wgEncodeGencodeV32'

metadensity/hg38.knownToEnsembl.custom: hg38.knownToEnsembl.gz
	bawk '{print $$3~6,$$2}' $< > $@

metadensity/primary_assembly.transcript.gff3: metadensity/hg38.knownToEnsembl.custom metadensity/primary_assembly.annotation.gff3
	/home/reference_data/software/Metadensity/scripts/gencode_canon_filtering.sh $^2 $<

metadensity/hg38/gencode:
	@echo 'Downloaded from https://www.dropbox.com/sh/hoya37n9pmuqd4l/AABBSpcpjFYIUFWMdIRuJtU4a?dl=0&preview=hg38.tar.gz'
	@echo 'See reference: https://github.com/algaebrown/Metadensity#step-1-download-data-and-setup-paths-to-annotations-in-config'

%.dict: %.fa
	gatk CreateSequenceDictionary -R $<

basic.annotation.tss.longest_transcript.1500_500.bed: basic.annotation.tss.longest_transcript.bed chrom.info.no_alt
	bedtools slop -l 1500 -r 500 -s -i $< -g $^2 > $@

basic.annotation.gene.bed: basic.annotation.gtf
	bawk '$$3=="gene"' $< | sed 's/;\s/\t/g' | cut -f1,4,5,11 | sed 's/gene_name "//' | tr -d '"' > $@

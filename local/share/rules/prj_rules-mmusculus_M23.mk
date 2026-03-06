%.annotation.genes.bed: %.annotation.gtf
	awk 'BEGIN{OFS="\t"};$$3=="gene"{gsub("\"|\;","");print $$1,$$4-1,$$5,$$10,0,$$7}' $< > $@

%.tss.gene.bed: %.gtf
	# n.b.: it takes duplicated gene_name only once (first occurrence)
	python3 ../../../local/src/gtf2tss.py $< gene | \
	awk '!seen[$$4]++' > $@


#
# Regulatory domains - GREAT 
#
# http://great.stanford.edu/public/html/index.php
BASAL_UPSTREAM?=5000
BASAL_DOWNSTREAM?=1000
DISTAL_MAX?=1000000

%.regulatory_domain.basal.bed: %.tss.gene.bed chrom.info
	bedtools slop -s \
	-l $(BASAL_UPSTREAM) \
	-r $(BASAL_DOWNSTREAM) \
	-i $< \
	-g $(word 2,$^) | \
	bedtools sort -i - > $@

%.regulatory_domain.extended.pre.upstream: %.regulatory_domain.basal.bed
	bedtools closest \
	-a $< \
	-b $< \
	-D "a" -id -k 2 -t first | \
	awk '$$4!=$$10 && $$13 < 0' > $@_tmp
	awk 'BEGIN{OFS="\t"};{if(sqrt($$13*$$13)>$(DISTAL_MAX)){$$13="1000000"; print}else{print}}' $@_tmp > $@
	rm $@_tmp

%.regulatory_domain.extended.pre.downstream: %.regulatory_domain.basal.bed
	bedtools closest \
	-a $< \
	-b $< \
	-D "a" -iu -k 2 -t first | \
	awk '$$4!=$$10 && $$13 > 0' > $@_tmp
	awk 'BEGIN{OFS="\t"};{if(sqrt($$13*$$13)>$(DISTAL_MAX)){$$13="1000000"; print}else{print}}' $@_tmp > $@
	rm $@_tmp

%.regulatory_domain.extended.upstream.bed: %.regulatory_domain.extended.pre.upstream
	awk 'BEGIN{OFS="\t"};{if($$6=="+"){print $$1,$$2+$$13,$$3,$$4,$$5,$$6,$$13}else{print $$1,$$2,$$3-$$13,$$4,$$5,$$6,$$13}}' $< > $@

%.regulatory_domain.extended.downstream.bed: %.regulatory_domain.extended.pre.downstream
	awk 'BEGIN{OFS="\t"};{if($$6=="+"){print $$1,$$2,$$3+$$13,$$4,$$5,$$6,$$13}else{print $$1,$$2-$$13,$$3,$$4,$$5,$$6,$$13}}' $< > $@

%.regulatory_domain.extended.cat.bed: %.regulatory_domain.extended.upstream.bed %.regulatory_domain.extended.downstream.bed
	cat $^ | sort -k4,4 -k7,7n > $@

#
# tests 
#
test.regulatory_domain.bed: basic.annotation.regulatory_domain.extended.cat.bed
	awk '(NR<=11 || NR>12) && NR<=20' $< > $@
%.regulatory_domain.extended.merged.py.bed: %.regulatory_domain.extended.cat.bed
	time ./merge-regulatory-domains.py $< $@

%.regulatory_domain.extended.merged.r.bed: %.regulatory_domain.extended.cat.bed
	conda activate epigengs_0.2;\
	time Rscript --vanilla merge-regulatory-domains.r $< $@

%.regulatory_domain.extended.merged.py.srt.bed: %.regulatory_domain.extended.merged.py.bed
	bedtools sort -i $< > $@
%.regulatory_domain.extended.merged.r.srt.bed: %.regulatory_domain.extended.merged.r.bed
	bedtools sort -i $< > $@


# Gene-level exons
%.exons.bed: %.gtf
	# Gene-level exons (isoforms collapsed by ensemble gene_id)
	conda activate epigengs_0.1;\
	/home/reference_data/software/biomisc/features-from-gtf.pl $<
# Gene-level introns
%.introns.bed: %.exons.bed
	# Gene-level introns (isoforms collapsed by ensemble gene_id)
	@echo "from $<"

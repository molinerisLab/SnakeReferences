lncSmad7.psl: /sto1/epigen/Maldotti_lncSMAD7/lncSMAD7_target/local/share/data/mouse_lncRNASmad7.fa
	manually downloaded from ucsc blat on mm10 starting from lncsmad7_full
	UPDATE: lncSmad7-check.psl checked by MMaldotti

lncSmad7.bed: lncSmad7.psl
	pslToBed $< $@
	sed -i -e 's/YourSeq/lncSmad7/g' $@

lncSmad7.gtf: lncSmad7.bed
	bedToGenePred $< /dev/stdout | genePredToGtf file /dev/stdin $@_tmp_x
	awk '($$3!~"CDS|start_codon" ){gsub("/dev/stdin","OLILAB");gsub("gene_id \"lncSmad7\";","gene_id \"ENSMUSG00000092569.1\";");\
	print $$0"transcript_type \"lincRNA\"; gene_name \"lncSmad7\"; transcript_name \"lncSmad7\";"}' $@_tmp_x > $@_tmp
	# longest isoform for gene field
	cat <(head -n1 $@_tmp | sed -e 's/75367075/75367088/' \
	-e 's/transcript/gene/' \
	-e 's/transcript_id "lncSmad7"; //' \
	-e 's/transcript_name "lncSmad7";//' \
	-e 's/transcript_type/gene_type/') $@_tmp > $@
	rm $@_tmp $@_tmp_x

primary_assembly.annotation.gtf.gz: ../M25/primary_assembly.annotation.gtf.gz lncSmad7.gtf
	gzip -cd  $< | awk '($$3 == "gene" && $$0 ~ "Gm20544"){next}{gsub("gene_name \"Gm20544\"","gene_name \"lncSmad7\"",$$9);print}' > $*.annotation.gtf
	cat $^2 >> $*.annotation.gtf
	gzip -c $*.annotation.gtf > $@
	rm $*.annotation.gtf

basic.annotation.gtf.gz: ../M25/basic.annotation.gtf.gz lncSmad7.gtf
	gzip -cd  $< | awk '($$3 == "gene" && $$0 ~ "Gm20544"){next}{gsub("gene_name \"Gm20544\"","gene_name \"lncSmad7\"",$$9);print}' > $*.annotation.gtf
	cat $^2 >> $*.annotation.gtf
	gzip -c $*.annotation.gtf > $@
	rm $*.annotation.gtf

%.genes.bed: %.gtf
	awk 'BEGIN{OFS="\t"};$$3=="gene"{gsub("\"|;","");print $$1,$$4,$$5,$$10"_"$$14,$$6,$$7}' $< > $@

primary_assembly.annotation.igv.gtf: primary_assembly.annotation.gtf
	awk '($$0 !~ "^#" && $$3 !~ "gene" )' $< | sort -k1,1 -k4,4n > $@
	conda activate igv;igvtools index $@

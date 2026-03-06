annotation.ensg2enst2gene_symbol2biotype.map2.RefSeq: gencode.annotation.ensg2enst.map annotation.ensg2gene_symbol2biotype.map2.RefSeq
	translate -a -d -j <(perl -pe 's/\.\d+//' $<) 1 < $^2 > $@

annotation.tss.1500_500.names.bed: annotation.ensg2enst2gene_symbol2biotype.map2.RefSeq annotation.tss.1500_500.bed
	translate -f 2 -r -a <(cut -f 1,2,3,5 $< | sort | uniq) 7 < $^2 > $@

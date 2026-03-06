assembly.genome.fa.gz:
	wget -c -O $@ https://hgdownload.soe.ucsc.edu/goldenPath/rn6/bigZips/rn6.fa.gz
primary_assembly.annotation.gtf.gz: ncbiRefSeq.gtf.gz
	cp -a $< $@	

ncbiRefSeq.gtf.gz:
	wget -c -O $@ https://hgdownload.soe.ucsc.edu/goldenPath/rn6/bigZips/genes/rn6.ncbiRefSeq.gtf.gz: 

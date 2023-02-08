GCF_000317415.1_Csi_valencia_1.0.genome.fa.gz:
	wget -O $@ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/317/415/GCF_000317415.1_Csi_valencia_1.0/GCF_000317415.1_Csi_valencia_1.0_genomic.fna.gz: GCF_000317415.1_Csi_valencia_1.0_genome.fa.gz

primary_assembly.annotation.gtf.gz:
	wget -O $@ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/317/415/GCF_000317415.1_Csi_valencia_1.0/GCF_000317415.1_Csi_valencia_1.0_genomic.gtf.gz: primary_assembly.annotation.gtf.gz

primary_assembly.annotation.rRNA.bed: primary_assembly.annotation.gtf
	grep -w rRNA $< | $(PRJ_ROOT)/local/bin/gtf2bed_Aronesty - > $@

primary_assembly.annotation.ensg2biotype.map: primary_assembly.annotation.gtf
	grep -v '#' $< | awk '($$3=="gene"){print}' | cut -f9 | perl -lne 'm/gene "([^"]+)".*gene_biotype "([^"]+)"/; print "$$1\t$$2"' > $@

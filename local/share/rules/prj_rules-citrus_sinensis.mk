#GCF_000317415.1_Csi_valencia_1.0.genome.fa.gz:
#	wget -O $@ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/317/415/GCF_000317415.1_Csi_valencia_1.0/GCF_000317415.1_Csi_valencia_1.0_genomic.fna.gz: GCF_000317415.1_Csi_valencia_1.0_genome.fa.gz

CP015278_1.fa:
	wget -O CP015278_1.fa 'https://www.ncbi.nlm.nih.gov/sviewer/viewer.cgi?tool=portal&save=file&log$=seqview&db=nuccore&report=fasta&id=1215807418&extrafeat=null&conwithfeat=on&hide-cdd=on&ncbi_phid=CE8D9073663219110000000006F305FC'

primary_assembly.annotation.gtf.gz:
	wget -O $@ https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/317/415/GCF_000317415.1_Csi_valencia_1.0/GCF_000317415.1_Csi_valencia_1.0_genomic.gtf.gz: primary_assembly.annotation.gtf.gz

primary_assembly.annotation.rRNA.bed: primary_assembly.annotation.gtf
	grep -w rRNA $< | $(PRJ_ROOT)/local/bin/gtf2bed_Aronesty - > $@

primary_assembly.annotation.ensg2biotype.map: primary_assembly.annotation.gtf
	grep -v '#' $< | awk '($$3=="gene"){print}' | cut -f9 | perl -lne 'm/gene_id "([^"]+)".*gene_biotype "([^"]+)"/; print "$$1\t$$2"' | sort | uniq > $@

repeat_rmsk.bb:
	wget -O $< https://hgdownload.soe.ucsc.edu/hubs/GCF/000/317/415/GCF_000317415.1/bbi/GCF_000317415.1_Csi_valencia_1.0.rmsk.RNA.bb 

repeat_rmsk.txt.gz: repeat_rmsk.bb
	singularity exec --bind $$PWD:$$PWD --pwd $$PWD $$SINGULARITY_IMAGES/bigbedtobed.sif  bigBedToBed $< $@.tmp
	gzip < $@.tmp > $@
	rm $@.tmp

repeat_rmsk.ribosomal.bed: repeat_rmsk.txt.gz
	bawk '$$13="rRNA" {print $$1~6,$$2,$$3,0,1,$$3-$$2",","0,"}' $< > $@

rRNA.fa: ncbi_dataset/data/GCF_000317415.1/rna.fna
	get_fasta -r 'rRNA$$' < $< > $@

ENV_PATH?=/sto1/ref/miniconda2/envs/gencode_0.1

environment.yml:
	conda env export --no-builds > $@
environment_from_history.yml:
	conda env export --from-history > $@

conda_env_created: environment_from_history.yml
	conda env create -f $<
	touch conda_env_created

conda_env_setup: conda_env_created
	ln -s libssl.so.1.1 $(ENV_PATH)/lib/libssl.so.1.0.0
	ln -s libcrypto.so.1.1 $(ENV_PATH)/lib/libcrypto.so.1.0.0 
	
lncSmad7.psl: /sto1/epigen/Maldotti_lncSMAD7/lncSMAD7_target/local/share/data/mouse_lncRNASmad7.fa
        manually downloaded from ucsc blat on mm10 starting from lncsmad7_full
        UPDATE: lncSmad7-check.psl checked by MMaldotti

rseqc.HouseKeepingGenes.GRCh38.bed.gz:
	wget -O $@ https://sourceforge.net/projects/rseqc/files/BED/Human_Homo_sapiens/hg38.HouseKeepingGenes.bed.gz/download
rseqc.HouseKeepingGenes.GRCm38.bed.gz:
	wget -O $@ https://sourceforge.net/projects/rseqc/files/BED/Mouse_Mus_musculus/mm10.HouseKeepingGenes.bed.gz/download
rseqc.HouseKeepingGenes.GRCm39.bed.gz: rseqc.HouseKeepingGenes.GRCm38.bed.gz
	manual liftover from rseqc.HouseKeepingGenes.GRCm38.bed.gz


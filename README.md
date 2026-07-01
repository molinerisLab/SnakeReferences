# 🐍📒 SnakeReferences 
A Snakemake pipeline for downloading genomic references and generating indices for [[SnakeRNASeq](https://github.com/molinerisLab/snakeRnaSeq/tree/develop)].

## 📖 Overview
SnakeReferences is a utility repository designed to decouple the "setup" phase from the "analysis" phase of RNA-Seq workflows.

Processing RNA-Seq data requires heavy computational resources to build aligner indices (STAR, BWA, Kallisto) and download large reference files (FASTA, GTF). Instead of running these steps every time you analyze a new sample, SnakeReferences runs once to build a stable, versioned reference database.

--- 
## 🛠️ Prepare your working directory:

a) git clone the following repository:
```bash
git clone -b develop --single-branch [https://github.com/molinerisLab/SnakeReferences.git](https://github.com/molinerisLab/SnakeReferences.git)
```
b) 🌐 Create the conda environment:
```
cd SnakeReferences
```
```
conda env create   -f local/env/environment.yaml   --prefix SnakeReferences/local/env/conda
```
---

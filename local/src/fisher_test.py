#!/usr/bin/env python
import sys

import numpy as np
import pandas as pd
import scipy.stats as stats

#cammand line:  python3 fisher_test0.py H3K27ac_WT-KO-R.logFC.witH_tpx.cutoffs.regulated_genes.RNAinduced.acetil_tpx.expressed.header_added.venn_pre

f1 = sys.argv[1]


def fisher_test(f1=f1):

    x = pd.read_csv(f1, sep='\t')

    acetil_tpx = x[x.columns[1]]

    RNA_induced = x[x.columns[2]]

    acetil_tpx_neg = np.sum(acetil_tpx==0)
    #print(acetil_tpx_neg)
    acetil_tpx_pos = np.sum(acetil_tpx==1)
    #print(acetil_tpx_pos)
    RNA_induced_neg = np.sum(RNA_induced==0)
    #print(RNA_induced_neg)
    RNA_induced_pos = np.sum(RNA_induced==1)
    #print(RNA_induced_pos)
    tab = pd.crosstab(acetil_tpx, RNA_induced)
    print(tab)
    ddsratio, pvalue = stats.fisher_exact(tab)
    print(pvalue)

    return()

if __name__ == "__main__":
    fisher_test()

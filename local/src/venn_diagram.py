#!/usr/bin/env python
import sys

import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
from matplotlib_venn import venn2
import matplotlib

f = sys.argv[1]
outp = sys.argv[2]


#command line: python3 venn001.py H3K27ac_WT-KO-R.logFC.witH_tpx.cutoffs.regulated_genes.RNAinduced.acetil_tpx.expressed.header_added.venn_pre venn.png

#f = 'H3K27ac_WT-KO-R.logFC.witH_tpx.cutoffs.regulated_genes.RNAinduced.acetil_tpx.expressed.header_added.venn_pre'

def venn_diagramm(f=f, outp=outp):

    df = pd.read_csv(f, sep='\t')

    act_tpx = df.loc[df.acetil_tpx == 1].gene

    RNA_ind = df.loc[df.RNAinduced == 1].gene

    L1 =  [set(act_tpx),set(RNA_ind)]

    venn2(L1, set_labels=['act_tpx','RNA_induced'],set_colors=('lightblue', 'red'), alpha = 0.5)

    #plt.show()

    matplotlib.pyplot.savefig(outp)

if __name__ == "__main__":
    venn_diagramm()

#!/usr/bin/env python3.4
import sys

#example from command line : python3 gtf2tss.py name_file.gtf info_type
#at the moment info_type could only be 'transcript' or 'gene'

#I used : python3 gtf2tss.py primary_assembly.annotation.gtf transcript | awk 'NF>0' > primary_assembly.annotation.gtf.tss

GTF = sys.argv[1]
info_type = sys.argv[2]


def GTFtoTSS(GTF=GTF, info_type=info_type):

    n = 0

    if info_type == 'gene':
        n = 2
    elif info_type == 'transcript':
        n = 3


    f1 = open(GTF).read().split("\n")

    output = ""

    for line in f1[:-1]: #c'è uno \n nell'ultimo rigo

        if line[0] != '#':

            data1 = line.split(";")[0].split("\t")
            #rint(data1)

            strand = data1[6]
            #print(strand)

            if data1[2] == info_type:

                if strand == "+":

                        chr = data1[0]
                        start = int(data1[3])-1 #GTF conta da 1, il BED da O
                        end = start+1 #reducing length to the first base
                        name = line.split(";")[n].split(" ")[2][1:-1]
                        transcript = line.split(";")[1].split(" ")[2][1:-1]
                        score = data1[5]

                        output += chr+"\t"+str(start)+"\t"+str(end)+"\t"+name+"\t"+score+"\t"+strand+"\t"+transcript+"\n"

                elif strand == "-":

                        chr = data1[0]
                        start = int(data1[4])-1 #GTF conta da 1
                        end = start+1 #reducing length to the first base
                        name = line.split(";")[n].split(" ")[2][1:-1]
                        transcript = line.split(";")[1].split(" ")[2][1:-1]
                        score = data1[5]

                        output += chr+"\t"+str(start)+"\t"+str(end)+"\t"+name+"\t"+score+"\t"+strand+"\t"+transcript+"\n"
    print(output,end='')

if __name__ == "__main__":
    GTFtoTSS()

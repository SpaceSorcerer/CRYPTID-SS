#!/usr/bin/env python3

import os 
import sys
#sys.path.append("/pi/athma.pai-umw/software/pandas/pandas-1.5.3")
#sys.path.append("/pi/athma.pai-umw/software/numpy/numpy-1.24.1")
#sys.path.append("/pi/athma.pai-umw/software/pysam/pysam-0.20.0")

sample=sys.argv[1]
bam_path=sys.argv[2]
splicejunx_path=sys.argv[3]
output_path=sys.argv[4]
print("sample name: ",sample)
print("input bam file: ",bam_path)
print("input splicejunxchx file: ",splicejunx_path)

#import pdb; pdb.set_trace()
#os.chdir("/nl/umw_athma_pai/eraj/012221_noisy_novogene/analysis/strand_issue/")

import pysam 
import pandas as pd
import datetime
import numpy as np

print("loading bam file...")
samfile = pysam.AlignmentFile(bam_path, "rb")
bam_it = samfile.fetch()

### make dataframe and get all the relevant information in dataframe by parsing the bam file
#df = pd.DataFrame(columns = ['read_name','flag','chr', 'jmbc', 'jibi'])
cur_time = datetime.datetime.now()  
#print(datetime.datetime.now())     
x = 1
read_list = []
# for read in bam_it:read_list.append({'read_name' : read.query_name, 'flag' : read.flag, 'chr' : read.reference_name, 'jmbc':read.get_tag('jM'), 'jibi' :read.get_tag('jI') })

for read in bam_it:
        if read.flag in (256, 272):
            continue
        if not read.has_tag('jM') or not read.has_tag('jI'):
            continue
        jm = read.get_tag('jM')
        if len(jm) == 0 or jm[0] == -1:
            continue
        read_list.append({'read_name': read.query_name, 'flag': read.flag, 'chr': read.reference_name, 'jmbc': list(jm), 'jibi': list(read.get_tag('jI'))})

df = pd.DataFrame.from_dict(read_list)
if df.empty:
    raise RuntimeError(f"No spliced reads with jM/jI tags found in {bam_path}")


## assign read mate orientation to each read 
name=df["read_name"].str.rsplit("_", n=1, expand = True)
df['read_mate']=name.iloc[:,1]
df['read']="NA"
df.loc[df.read_mate.str.startswith('1:N:'), 'read'] = "read1"
df.loc[df.read_mate.str.startswith('2:N:'), 'read'] = "read2"

print("extracting intron information...")
#print(datetime.datetime.now())     
#cur_time = datetime.datetime.now()  
from functools import reduce
motifs=np.concatenate([np.array(i) for i in df["jmbc"]])
coords=np.concatenate([np.array(i) for i in df["jibi"]])
#print("done")
coords_start=list(range(0,len(coords),2))
coords_end=list(range(1,len(coords),2))
#print("done2")
from operator import itemgetter
coords_start2=(list(itemgetter(*coords_start)(coords)))
coords_end2=(list(itemgetter(*coords_end)(coords)))
#print("done3")
jmbc_count=[len(x) for x in df["jmbc"]]

flags=np.repeat(list(df["flag"]),jmbc_count)

chrs=np.repeat(list(df["chr"]),jmbc_count)
read_mate=np.repeat(list(df["read"]),jmbc_count)
#print("done4")
introns = pd.DataFrame(data={'chr':chrs,'intron_start':coords_start2,'intron_end':coords_end2,'flag':flags, 'motif':motifs, 'read_mate':read_mate})
#print (datetime.datetime.now() - cur_time)    
#print("done5")
#import pickle
#introns.to_pickle("introns_102922_unique_junc.pkl")

introns['id']= introns['chr'].astype(str)+ "_" + introns['intron_start'].astype(str) + "_" + introns['intron_end'].astype(str)+ "_" + introns['motif'].astype(str)
introns['strand']="NA"
# NOTE (Run801 / PEAR v0.9.11 empirical verification, 2026-12-07):
# PEAR v0.9.11 writes .unassembled.reverse.fastq ALREADY reverse-complemented into R1
# orientation, matching .assembled.fastq and .unassembled.forward.fastq (empirically
# verified at 99.85%-99.91% concordance on 200k WT-chr-1 unique junction reads across
# all 3 read classes). Therefore, for PEAR-pooled fr-firststrand libraries, both read1
# and read2 map flag==0 -> '-' and flag==16 -> '+'.
introns.loc[(introns.flag == 0) & (introns.read_mate.isin(["read1", "read2"])), 'strand'] = "-"
introns.loc[(introns.flag == 16) & (introns.read_mate.isin(["read1", "read2"])), 'strand'] = "+"


### collapse the reads by id
introns_final_collapsed=introns.groupby(['id'], as_index = False).agg(tuple)
introns_final_collapsed['plus_reads']=[x.count('+') for x in introns_final_collapsed['strand']]
introns_final_collapsed['minus_reads']=[x.count('-') for x in introns_final_collapsed['strand']]

introns_final_collapsed['strand_sum']="NA"
introns_final_collapsed.loc[((introns_final_collapsed.plus_reads > 0) & (introns_final_collapsed.minus_reads==0)), 'strand_sum'] = "+"
introns_final_collapsed.loc[((introns_final_collapsed.plus_reads == 0) & (introns_final_collapsed.minus_reads>0)), 'strand_sum'] = "-"
introns_final_collapsed.loc[((introns_final_collapsed.plus_reads == introns_final_collapsed.minus_reads)), 'strand_sum'] = "undefined"

introns_final_collapsed.loc[((introns_final_collapsed.plus_reads > introns_final_collapsed.minus_reads)), 'strand_sum'] = "+"
introns_final_collapsed.loc[((introns_final_collapsed.plus_reads < introns_final_collapsed.minus_reads)), 'strand_sum'] = "-"



# ### read in the splicejunchx output file
print("loading splicejunxchx output file...")
juncs=pd.read_csv(splicejunx_path, sep=',', low_memory=False)
juncs.loc[(juncs.motif ==1) & (juncs.STAR_annotation ==0), 'motif_sj'] = "1"
juncs.loc[(juncs.motif ==2) & (juncs.STAR_annotation ==0), 'motif_sj'] = "2"
juncs.loc[(juncs.motif ==3) & (juncs.STAR_annotation ==0), 'motif_sj'] = "3"
juncs.loc[(juncs.motif ==4) & (juncs.STAR_annotation ==0), 'motif_sj'] = "4"
juncs.loc[(juncs.motif ==5) & (juncs.STAR_annotation ==0), 'motif_sj'] = "5"
juncs.loc[(juncs.motif ==6) & (juncs.STAR_annotation ==0), 'motif_sj'] = "6"
juncs.loc[(juncs.motif ==1) & (juncs.STAR_annotation ==1), 'motif_sj'] = "21"
juncs.loc[(juncs.motif ==2) & (juncs.STAR_annotation ==1), 'motif_sj'] = "22"
juncs.loc[(juncs.motif ==3) & (juncs.STAR_annotation ==1), 'motif_sj'] = "23"
juncs.loc[(juncs.motif ==4) & (juncs.STAR_annotation ==1), 'motif_sj'] = "24"
juncs.loc[(juncs.motif ==5) & (juncs.STAR_annotation ==1), 'motif_sj'] = "25"
juncs.loc[(juncs.motif ==6) & (juncs.STAR_annotation ==1), 'motif_sj'] = "26"
juncs.loc[(juncs.motif ==0) & (juncs.STAR_annotation ==1), 'motif_sj'] = "20"
juncs.loc[(juncs.motif ==0) & (juncs.STAR_annotation ==0), 'motif_sj'] = "0"
juncs.loc[(juncs.strand_label == '+'), 'start'] = juncs.loc[(juncs.strand_label == '+'), '5_splice_site'].astype(str)
juncs.loc[(juncs.strand_label == '+'), 'end'] = juncs.loc[(juncs.strand_label == '+'), '3_splice_site'].astype(str)
juncs.loc[(juncs.strand_label == '-'), 'start'] = juncs.loc[(juncs.strand_label == '-'), '3_splice_site'].astype(str)
juncs.loc[(juncs.strand_label == '-'), 'end'] = juncs.loc[(juncs.strand_label == '-'), '5_splice_site'].astype(str)
juncs['id']= juncs['chr'].astype(str)+ "_" + juncs['start'].astype(str) + "_" + juncs['end'].astype(str)+ "_" + juncs['motif_sj'].astype(str)

#### find flags for each junction in sj.out.tab file from the bam file
juncs_final = pd.merge(juncs, introns_final_collapsed[['id','strand_sum']], on = ['id'], how = 'left')

juncs_final['strand_sum'] = juncs_final['strand_sum'].fillna('0')

# QC assertion: strand concordance on annotated canonical junctions (STAR_annotation == 1)
annot_sub = juncs_final[(juncs_final['STAR_annotation'] == 1) & (juncs_final['strand_sum'].isin(['+', '-']))]
if len(annot_sub) > 0:
    concord = (annot_sub['strand_sum'] == annot_sub['strand_label']).mean() * 100.0
    print(f"QC_CANONICAL_STRAND_CONCORDANCE: {concord:.2f}% (n={len(annot_sub)})")
    if concord < 90.0:
        raise RuntimeError(f"Canonical strand concordance {concord:.2f}% < 90% — check library strandedness or read header mate parsing!")

print("writing output here: ",output_path)
outfile=sample+'_splicejunchx_strand_assign.csv'
print("output file name: ", outfile)
juncs_final.to_csv(output_path+'/'+outfile, index=False, header= True, sep=',')


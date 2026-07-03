import pandas as pd
import numpy as np
from itertools import compress
import re
import pyranges as pr
import sys

## assigning input arguments to relevant information
print(sys.argv[1])
print(sys.argv[2])
print(sys.argv[3])
print(sys.argv[4])
print(sys.argv[5])


# import raw splicejunxchx file
splicejunx_path=sys.argv[1]
juncs=pd.read_csv(splicejunx_path, sep=',', low_memory=False)

# import repeat regions 
# repeat file
repeats_path = sys.argv[2]
repeats = pd.read_csv(repeats_path, sep = '\t', low_memory=False, header=None)
repeats.columns = ["Chromosome", "Start", "End", "type", "4", "Strand"]
# import variant files
snp_path=sys.argv[3]
snp = pd.read_csv(snp_path, sep='\t', low_memory=False)
snp['cells'] = "cells"
snp.columns = ["CHROM", "POS", "TYPE", "REF", "ALT", "GT", "AD", "GQ", "PL", "cells"]
snp['id'] = snp['CHROM'].astype(str) + "_" + snp['POS'].astype(str)

# removing splice junctions not in gene or with NAs in gene 
juncs2 = juncs.loc[(juncs['5_in_gene'] == juncs['3_in_gene']) & \
               (juncs['5_in_gene'].isnull() == False) & \
               (juncs['3_in_gene'].isnull() == False) & \
               (juncs['5_in_gene'] != "0") ]
# removing splice junctions with smaller than 25 intron size
juncs2 = juncs2.loc[(abs(juncs2['5_splice_site'] - juncs2['3_splice_site']) >= 25 )]
# removing splice junctions annotated in multiple genes
juncs2 = juncs2.loc[~juncs2['5_in_gene'].str.contains(";")]


# removing splice junctions annotated in contigs
#juncs2 = juncs2.loc[~juncs2['chr'].str.contains("\\.")]
juncs2 = juncs2.loc[~juncs2['chr'].astype(str).str.contains(r"\.")]

unambig = juncs2.loc[juncs2['unidentified_strand'] == 0].copy()
ambig = juncs2.loc[juncs2['unidentified_strand'] == 1].copy()
# creating junction ID
#import pdb; pdb.set_trace()
positive = ambig.index[ambig['strand_label'] == "+"].tolist()
negative = ambig.index[ambig['strand_label'] == "-"].tolist()
ambig.loc[:,'junc_id'] = "empty"

ambig.loc[positive,'junc_id'] = ambig.loc[positive,'chr'].astype(str) + "_" + \
                                ambig.loc[positive,'5_splice_site'].astype(str) + "_" + \
                                ambig.loc[positive,'3_splice_site'].astype(str) 

ambig.loc[negative,'junc_id'] = ambig.loc[negative,'chr'].astype(str) + "_" + \
                                ambig.loc[negative,'3_splice_site'].astype(str) + "_" + \
                                ambig.loc[negative,'5_splice_site'].astype(str) 
ambig_defined = ambig.loc[ambig['strand_sum'] == ambig['strand_label']]
# make a final dataframe
final_df = pd.concat([unambig, ambig_defined[unambig.columns.tolist()]])
print("check5")
# define function for index correction
def index_correct(string):
    sort_string = delim.join(sorted(string.split(';')))
    return sort_string

delim = ";"
final_df['5_in_gene'] = final_df['5_in_gene'].apply(index_correct)
final_df['3_in_gene'] = final_df['3_in_gene'].apply(index_correct)
final_df['5_in_exon'] = final_df['5_in_exon'].apply(index_correct)
final_df['3_in_exon'] = final_df['3_in_exon'].apply(index_correct)
final_df['5_in_intron'] = final_df['5_in_intron'].apply(index_correct)
final_df['3_in_intron'] = final_df['3_in_intron'].apply(index_correct)
final_df['5_in_constitutiveexon'] = final_df['5_in_constitutiveexon'].astype(str).apply(index_correct)
final_df['3_in_constitutiveexon'] = final_df['3_in_constitutiveexon'].astype(str).apply(index_correct)
final_df['5_in_constitutiveintron'] = final_df['5_in_constitutiveintron'].astype(str).apply(index_correct)
final_df['3_in_constitutiveintron'] = final_df['3_in_constitutiveintron'].astype(str).apply(index_correct)


import re
def get_longest(x):
    ranges=re.split(';|:', x)
    ranges2=list(compress(ranges, (pd.Series(ranges).str.contains('-')).tolist() ))
    longest = ranges2[np.argmin(list(map(eval, ranges2)))]
    return longest

# find longest exon and intron on 5' and 3' 
final_df.loc[:,'5_intron_longest'] = final_df['5_in_intron']
final_df.loc[final_df['5_in_intron'] != "0", '5_intron_longest'] = final_df.loc[final_df['5_in_intron'] != "0"]['5_in_intron'].apply(get_longest)
final_df.loc[:,'3_intron_longest'] = final_df['3_in_intron']
final_df.loc[final_df['3_in_intron'] != "0", '3_intron_longest'] = final_df.loc[final_df['3_in_intron'] != "0"]['3_in_intron'].apply(get_longest)
final_df.loc[:,'5_exon_longest'] = final_df['5_in_exon']
final_df.loc[final_df['5_in_exon'] != "0", '5_exon_longest'] = final_df.loc[final_df['5_in_exon'] != "0"]['5_in_exon'].apply(get_longest)
final_df.loc[:,'3_exon_longest'] = final_df['3_in_exon']
final_df.loc[final_df['3_in_exon'] != "0", '3_exon_longest'] = final_df.loc[final_df['3_in_exon'] != "0"]['3_in_exon'].apply(get_longest)

# work on find the repeat regions 
# assign start, end and strand to junction data for creating ranges 
positive = final_df.index[final_df['strand_label'] == "+"].tolist()
negative = final_df.index[final_df['strand_label'] == "-"].tolist()
final_df.loc[:,'Start'] = "empty"
final_df.loc[:,'End'] = "empty"
final_df.loc[positive,'Start'] = final_df.loc[positive,'5_splice_site']
final_df.loc[positive,'End'] = final_df.loc[positive,'3_splice_site'] + 1
final_df.loc[negative,'Start'] = final_df.loc[negative,'3_splice_site']
final_df.loc[negative,'End'] = final_df.loc[negative,'5_splice_site'] + 1
final_df.loc[:,'Strand'] = final_df.loc[:,'strand_label']
final_df.loc[:,'Chromosome'] = final_df.loc[:,'chr']
# only retaining chromosomes which are found in junction data
repeats = repeats[repeats['Chromosome'].isin(final_df['chr'].unique().tolist())]


repeat_ranges = pr.PyRanges(repeats)
junc_ranges = pr.PyRanges(final_df)


overlaps = repeat_ranges.join(junc_ranges, strandedness = "same", report_overlap = True, preserve_order=True)

## find complete overlaps 
overlaps.junc_size =  overlaps.End_b  -  overlaps.Start_b
junc_in_repeats = overlaps[overlaps.Overlap == overlaps.junc_size]
## find repeats within junctions with maxgap of 10
overlaps.repeat_size =  overlaps.End  -  overlaps.Start
repeats_in_juncs = overlaps[overlaps.Overlap == overlaps.repeat_size]
repeats_in_juncs = repeats_in_juncs[(repeats_in_juncs.junc_size - repeats_in_juncs.repeat_size) < 10]
# find junctions within the same type of repeats

repeats['repeats_id'] = repeats['Chromosome'].astype(str) +"_"+ repeats['Start'].astype(str) + "_"+repeats['End'].astype(str)

if junc_in_repeats.length > 0 and repeats_in_juncs.length > 0:
    final_df_fil = final_df.loc[~(final_df['id'].isin(junc_in_repeats.id) | final_df['id'].isin(repeats_in_juncs.id)) ]
elif junc_in_repeats.length > 0 and repeats_in_juncs.length ==0:
    final_df_fil = final_df.loc[~(final_df['id'].isin(junc_in_repeats.id))]
elif junc_in_repeats.length == 0 and repeats_in_juncs.length > 0:
    final_df_fil = final_df.loc[~(final_df['id'].isin(repeats_in_juncs.id)) ]
elif junc_in_repeats.length == 0 and repeats_in_juncs.length == 0:
    final_df_fil = final_df.copy()

# make small ranges
final_df2 = final_df_fil.copy()
final_df2['End'] = final_df2['Start'] + 2
final_df3 = final_df_fil.copy()
final_df3['Start'] = final_df3['End'] - 2

junc_ranges2 = pr.PyRanges(final_df2)
overlaps_start = repeat_ranges.join(junc_ranges2, strandedness = "same", report_overlap = True,preserve_order=True)
junc_ranges3 = pr.PyRanges(final_df3)
overlaps_end = repeat_ranges.join(junc_ranges3, strandedness = "same", report_overlap = True, preserve_order=True)

overlaps_start_pd = pd.DataFrame()
overlaps_start_pd['id'] = overlaps_start.id
overlaps_start_pd['start_start'] = overlaps_start.Start
overlaps_start_pd['end_start'] = overlaps_start.End
overlaps_start_pd['start_type'] = overlaps_start.type
overlaps_end_pd = pd.DataFrame()
overlaps_end_pd['id'] = overlaps_end.id
overlaps_end_pd['start_end'] = overlaps_end.Start
overlaps_end_pd['end_end'] = overlaps_end.End
overlaps_end_pd['start_type'] = overlaps_end.type

type_df = overlaps_start_pd.merge(overlaps_end_pd, how ="left", on = "id")

type_df2 = type_df.loc[(type_df['start_end'].isnull() == False)]


# junctions without all repeats. 
final_df_noReps = final_df_fil.loc[~final_df_fil['id'].isin(type_df2['id'])]

# make ids for first and second positions of 
final_df_noReps.loc[:,'snp5_id1'] = final_df_noReps['chr'].astype(str) + "_" + final_df_noReps['Start'].astype(str)
final_df_noReps.loc[:,'snp5_id2'] = final_df_noReps['chr'].astype(str) + "_" + (final_df_noReps['Start'] + 1).astype(str)
final_df_noReps.loc[:,'snp3_id1'] = final_df_noReps['chr'].astype(str) + "_" + final_df_noReps['End'].astype(str)
final_df_noReps.loc[:,'snp3_id2'] = final_df_noReps['chr'].astype(str) + "_" + (final_df_noReps['End'] - 1).astype(str)

final_df_filtered = final_df_noReps.loc[~(final_df_noReps['snp5_id1'].isin(snp['id']) | \
                                          final_df_noReps['snp5_id2'].isin(snp['id']) | \
                                          final_df_noReps['snp3_id1'].isin(snp['id']) | \
                                          final_df_noReps['snp3_id2'].isin(snp['id']) ) ]


### write output 
outpath=sys.argv[4]
filename=sys.argv[5]
final_df_filtered.to_csv(outpath+'/'+ filename, index=False, header= True, sep=',')





































































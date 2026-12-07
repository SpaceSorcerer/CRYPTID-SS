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
funnel = [('01_raw_splicejunxchx_rows', len(juncs))]

# import repeat regions 
# repeat file
repeats_path = sys.argv[2]
repeats = pd.read_csv(repeats_path, sep = '\t', low_memory=False, header=None)
repeats.columns = ["Chromosome", "Start", "End", "type", "4", "Strand"]
repeats["Start"] = pd.to_numeric(repeats["Start"], errors="coerce").astype("int64")
repeats["End"] = pd.to_numeric(repeats["End"], errors="coerce").astype("int64")
# import variant files
snp_path=sys.argv[3]
snp = pd.read_csv(snp_path, sep='\t', low_memory=False)
if len(snp) > 0:
    if 'CHROM' not in snp.columns:
        snp['cells'] = "cells"
        snp.columns = ["CHROM", "POS", "TYPE", "REF", "ALT", "GT", "AD", "GQ", "PL", "cells"][:len(snp.columns)]
    snp['id'] = snp['CHROM'].astype(str) + "_" + snp['POS'].astype(str)
else:
    snp['id'] = pd.Series(dtype=str)
snp_id_set = set(snp['id'].tolist())

# removing splice junctions not in gene or with NAs in gene 
juncs2 = juncs.loc[(juncs['5_in_gene'] == juncs['3_in_gene']) & \
               (juncs['5_in_gene'].isnull() == False) & \
               (juncs['3_in_gene'].isnull() == False) & \
               (juncs['5_in_gene'].astype(str) != "0") ].copy()
funnel.append(('02_same_gene_annotated', len(juncs2)))
# removing splice junctions with smaller than 25 intron size
juncs2 = juncs2.loc[(abs(juncs2['5_splice_site'] - juncs2['3_splice_site']) >= 25 )].copy()
funnel.append(('03_intron_ge_25nt', len(juncs2)))
# removing splice junctions annotated in multiple genes
juncs2 = juncs2.loc[~juncs2['5_in_gene'].astype(str).str.contains(";")].copy()
funnel.append(('04_single_gene', len(juncs2)))
# removing splice junctions with 0 uniquely mapped reads
if 'uniq_reads' in juncs2.columns:
    juncs2 = juncs2.loc[pd.to_numeric(juncs2['uniq_reads'], errors='coerce').fillna(0) >= 1].copy()
funnel.append(('05_uniq_reads_ge_1', len(juncs2)))

# removing splice junctions annotated in contigs
juncs2 = juncs2.loc[~juncs2['chr'].astype(str).str.contains(r"\.")].copy()
funnel.append(('06_canonical_chroms', len(juncs2)))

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
final_df = pd.concat([unambig, ambig_defined[unambig.columns.tolist()]], ignore_index=True)
funnel.append(('07_strand_resolved', len(final_df)))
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
positive = final_df['strand_label'] == "+"
negative = final_df['strand_label'] == "-"
final_df['Start'] = np.where(positive, final_df['5_splice_site'], final_df['3_splice_site']).astype('int64')
final_df['End'] = (np.where(positive, final_df['3_splice_site'], final_df['5_splice_site']) + 1).astype('int64')
final_df['Strand'] = final_df['strand_label'].astype(str)
final_df['Chromosome'] = final_df['chr'].astype(str)
# only retaining chromosomes which are found in junction data
repeats = repeats[repeats['Chromosome'].isin(final_df['chr'].unique().tolist())].copy()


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
    final_df_fil = final_df.loc[~(final_df['id'].isin(junc_in_repeats.id) | final_df['id'].isin(repeats_in_juncs.id)) ].copy()
elif junc_in_repeats.length > 0 and repeats_in_juncs.length ==0:
    final_df_fil = final_df.loc[~(final_df['id'].isin(junc_in_repeats.id))].copy()
elif junc_in_repeats.length == 0 and repeats_in_juncs.length > 0:
    final_df_fil = final_df.loc[~(final_df['id'].isin(repeats_in_juncs.id)) ].copy()
elif junc_in_repeats.length == 0 and repeats_in_juncs.length == 0:
    final_df_fil = final_df.copy()
funnel.append(('08_not_within_or_10nt_repeat', len(final_df_fil)))

# make small ranges
final_df2 = final_df_fil.copy()
final_df2['End'] = final_df2['Start'] + 2
final_df3 = final_df_fil.copy()
final_df3['Start'] = final_df3['End'] - 2

junc_ranges2 = pr.PyRanges(final_df2)
overlaps_start = repeat_ranges.join(junc_ranges2, strandedness = "same", report_overlap = True, preserve_order=True)
junc_ranges3 = pr.PyRanges(final_df3)
overlaps_end = repeat_ranges.join(junc_ranges3, strandedness = "same", report_overlap = True, preserve_order=True)

if overlaps_start.length > 0 and overlaps_end.length > 0:
    overlaps_start_pd = pd.DataFrame({
        'id': overlaps_start.id,
        'start_start': overlaps_start.Start,
        'end_start': overlaps_start.End,
        'start_type': overlaps_start.type,
    })
    overlaps_end_pd = pd.DataFrame({
        'id': overlaps_end.id,
        'start_end': overlaps_end.Start,
        'end_end': overlaps_end.End,
        'end_type': overlaps_end.type,
    })
    type_df = overlaps_start_pd.merge(overlaps_end_pd, how="inner", on="id")
    same_rep_ids = set(type_df.loc[type_df['start_type'] == type_df['end_type'], 'id'].tolist())
    any_rep_ids = set(type_df['id'].tolist())
else:
    same_rep_ids = set()
    any_rep_ids = set()

# junctions without both ends in same repeat type (per STAR Methods p. e4)
final_df_noReps = final_df_fil.loc[~final_df_fil['id'].isin(same_rep_ids)].copy()
funnel.append(('09_not_both_ends_same_repeat_type', len(final_df_noReps)))
funnel.append(('09b_audit_if_any_repeat_both_ends', int((~final_df_fil['id'].isin(any_rep_ids)).sum())))

# make ids for first and second positions of intron
final_df_noReps['snp5_id1'] = final_df_noReps['chr'].astype(str) + "_" + final_df_noReps['Start'].astype(str)
final_df_noReps['snp5_id2'] = final_df_noReps['chr'].astype(str) + "_" + (final_df_noReps['Start'] + 1).astype(str)
final_df_noReps['snp3_id1'] = final_df_noReps['chr'].astype(str) + "_" + (final_df_noReps['End'] - 1).astype(str)
final_df_noReps['snp3_id2'] = final_df_noReps['chr'].astype(str) + "_" + (final_df_noReps['End'] - 2).astype(str)

final_df_filtered = final_df_noReps.loc[~(final_df_noReps['snp5_id1'].isin(snp_id_set) | \
                                          final_df_noReps['snp5_id2'].isin(snp_id_set) | \
                                          final_df_noReps['snp3_id1'].isin(snp_id_set) | \
                                          final_df_noReps['snp3_id2'].isin(snp_id_set) ) ].copy()
funnel.append(('10_after_gatk_snp_filter', len(final_df_filtered)))

### write output 
outpath=sys.argv[4]
filename=sys.argv[5]
final_df_filtered.to_csv(outpath+'/'+ filename, index=False, header= True, sep=',')
funnel_df = pd.DataFrame(funnel, columns=['step', 'n_junctions'])
funnel_df.to_csv(outpath + '/' + filename.replace('.csv', '_filter_funnel.tsv'), sep='\t', index=False)





































































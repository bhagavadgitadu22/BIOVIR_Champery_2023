import pandas as pd
import sys
import os
coverage_df = pd.read_csv(sys.argv[1], sep='\t')
coverage_df.set_index("Contig", inplace=True)
coverage_df.rename(columns=lambda x: x.replace("_filtered_mapping_for_coverage_HQ_viruses Read Count", ""), inplace=True)
print(coverage_df.columns)
dir_presence = os.path.dirname(sys.argv[2])
completeness = sys.argv[3]
for sample in coverage_df.columns:
    depth_df = pd.read_csv(dir_presence+"/bedtools_for_"+sample+"_from_"+completeness+"_viruses.tsv", sep='\t', header=None, 
                        names=['sample', 'virus', 'presence', '#bases_covered', '#bases_total', 'percentage_coverage'])
    viruses_present = []
    for index, row in depth_df.iterrows():
        if row['percentage_coverage'] >= 0.9:
            viruses_present.append(row['virus'])
    for virus, coverage in coverage_df[sample].items():
        if virus not in viruses_present:
            coverage_df.at[virus, sample] = 0
coverage_df.to_csv(sys.argv[4], index=True, sep ='\t')

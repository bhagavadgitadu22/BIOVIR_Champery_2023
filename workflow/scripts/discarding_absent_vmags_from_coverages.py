import pandas as pd
import sys
import os

coverage_df = pd.read_csv(sys.argv[1], sep='\t')
coverage_df.set_index("Contig", inplace=True)
coverage_df.rename(columns=lambda x: x.replace("_filtered_mapping_on_HQ_viruses_for_coverage Trimmed Mean", ""), inplace=True)

dir_presence = os.path.dirname(sys.argv[2])
completeness = sys.argv[3]

for sample in coverage_df.columns:
    depth_df = pd.read_csv(dir_presence+"/"+sample+"_coverage_lengths_on_"+completeness+"_viruses.txt", sep='\t', header=None, 
                        names=['sample', 'virus', 'presence', '#bases_covered', '#bases_total', 'percentage_coverage'])

    viruses_present = []
    for index, row in depth_df.iterrows():
        if int(row['#bases_total'])*0.5 < 5000 and row['percentage_coverage'] >= 0.5:
            viruses_present.append(row['virus'])
        elif int(row['#bases_covered']) >= 5000:
            viruses_present.append(row['virus'])

    for virus, coverage in coverage_df[sample].items():
        if virus not in viruses_present:
            coverage_df.at[virus, sample] = 0

coverage_df.to_csv(sys.argv[4], index=True, sep ='\t')

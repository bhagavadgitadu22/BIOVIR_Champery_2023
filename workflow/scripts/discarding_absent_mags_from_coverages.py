import pandas as pd
import sys
import os

coverage_df = pd.read_csv(sys.argv[1], sep='\t')
coverage_df.set_index("Contig", inplace=True)
coverage_df.rename(columns=lambda x: x.replace("_sorted_mapping_for_coverage_mags Trimmed Mean", ""), inplace=True)

dir_presence = os.path.dirname(sys.argv[2])

for sample in coverage_df.columns[1:]:
    depth_df = pd.read_csv(dir_presence+"/"+sample+"_coverage_lengths_mags.txt", sep='\t', header=None,
                        names=['sample', 'mag', 'presence', '#bases_covered', '#bases_total', 'percentage_coverage'])

    mags_present = []
    for index, row in depth_df.iterrows():
        if int(row['percentage_coverage']) >= 0.2:
            mags_present.append(row['mag'])

    for mag, coverage in coverage_df[sample].items():
        if mag not in mags_present:
            coverage_df.at[mag, sample] = 0

coverage_df.to_csv(sys.argv[3], index=True, sep ='\t')

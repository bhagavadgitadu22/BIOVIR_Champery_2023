import pandas as pd
import sys
import os

coverage_df = pd.read_csv(sys.argv[1], sep='\t')
coverage_df.set_index("Contig", inplace=True)
coverage_df.rename(columns=lambda x: x.replace("_filtered_mapping_for_coverage_mags Trimmed Mean", ""), inplace=True)
coverage_df.rename(columns=lambda x: x.replace("_filtered_mapping_for_coverage_mags Count", ""), inplace=True)

dir_presence = os.path.dirname(sys.argv[2])
completeness = os.path.dirname(sys.argv[3])
kingdom = os.path.dirname(sys.argv[4])

for sample in coverage_df.columns:
    depth_df = pd.read_csv(dir_presence+"/metapresence_for_"+sample+"_from_"+completeness+"_"+kingdom, sep='\t')
    for mag, coverage in coverage_df[sample].items():
        if mag not in depth_df['genome'].values:
            coverage_df.at[mag, sample] = 0

coverage_df.to_csv(sys.argv[5], index=True, sep ='\t')

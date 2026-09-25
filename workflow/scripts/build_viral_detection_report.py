#!/usr/bin/env python3
"""Union of geNomad hits and DeepMicroClass viral-score candidates, by parent contig."""
import argparse
import csv
from pathlib import Path
import re
from build_viral_statistics import deepmicroclass_tables, deepmicroclass_scores, DMC_COLUMNS, keyed_table, value, taxonomy_markers

COLUMNS = ['Contig', 'DeepMicroClass_detected', 'DeepMicroClass_viral_score', 'geNomad_detected',
           'geNomad provirus', 'geNomad_sequence_names', 'geNomad taxonomy', 'geNomad taxonomic markers'] + DMC_COLUMNS


def build(prediction_paths, summary_path, taxonomy_path, output):
    predictions = deepmicroclass_tables(prediction_paths)
    summary = keyed_table(summary_path, 'seq_name')
    taxonomy = keyed_table(taxonomy_path, 'seq_name')
    calls = {}
    for name, row in summary.items():
        parent = re.sub(r'\|provirus_\d+_\d+$', '', name)
        calls.setdefault(parent, []).append(name)
    scores = {name: float(row['EukaryoteVirus']) + float(row['ProkaryoteVirus'])
              for name, row in predictions.items()}
    selected = set(calls) | {name for name, score in scores.items() if score >= .5}
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for name in sorted(selected):
            hits = sorted(calls.get(name, []))
            # A parent-contig row uses parent-contig taxonomy and marker count,
            # never a sum of overlapping provirus-region marker counts.
            tax = taxonomy.get(name, {})
            writer.writerow({
                'Contig': name, 'DeepMicroClass_detected': scores.get(name, -1) >= .5,
                'DeepMicroClass_viral_score': scores.get(name, 'NA'), 'geNomad_detected': bool(hits),
                'geNomad provirus': 'Yes' if any(re.search(r'\|provirus_\d+_\d+$', h) for h in hits) else 'No',
                'geNomad_sequence_names': ','.join(hits) or 'NA',
                'geNomad taxonomy': value(tax, 'lineage', 'taxonomy'),
                'geNomad taxonomic markers': taxonomy_markers(tax),
                **deepmicroclass_scores(name, predictions),
            })


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--deepmicroclass', nargs='*', default=[])
    for key in ('summary', 'taxonomy', 'output'):
        parser.add_argument('--' + key, required=True)
    args = parser.parse_args()
    build(args.deepmicroclass, args.summary, args.taxonomy, args.output)


if __name__ == '__main__':
    main()

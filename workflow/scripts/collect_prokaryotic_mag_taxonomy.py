#!/usr/bin/env python3
"""Join GTDB-Tk classify_wf summaries for final prokaryotic representatives."""
import argparse
import csv
from pathlib import Path


def collect(gtdbtk, inventory, output):
    with open(inventory) as handle:
        names = [row['MAG'] for row in csv.DictReader(handle, delimiter='\t')]
    representatives = set(names)
    assignments = {}
    fields = ['Name', 'Taxonomy', 'Marker_set', 'Taxonomy_status']
    for marker in ('bac120', 'ar53'):
        path = Path(gtdbtk) / f'gtdbtk.{marker}.summary.tsv'
        # GTDB-Tk can omit a domain's summary when no genomes belong to it.
        if not path.is_file():
            continue
        with path.open() as handle:
            reader = csv.DictReader(handle, delimiter='\t')
            if not {'user_genome', 'classification'} <= set(reader.fieldnames or []):
                raise ValueError(f'Missing GTDB-Tk summary columns in {path}')
            fields.extend(key for key in reader.fieldnames
                          if key not in fields and key not in {'user_genome', 'classification'})
            for row in reader:
                name = row.pop('user_genome')
                if name not in representatives:
                    continue
                if name in assignments:
                    raise ValueError(f'Duplicate GTDB-Tk classification for {name}')
                taxonomy = row.pop('classification')
                assignments[name] = dict(row, Name=name, Taxonomy=taxonomy or 'Unclassified',
                                         Marker_set=marker, Taxonomy_status='In_summary')
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for name in names:
            writer.writerow(assignments.get(name, dict(Name=name, Taxonomy='Unclassified',
                                                       Marker_set='', Taxonomy_status='Not_in_summary')))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('gtdbtk', 'inventory', 'output'):
        parser.add_argument('--' + name, required=True)
    collect(**vars(parser.parse_args()))

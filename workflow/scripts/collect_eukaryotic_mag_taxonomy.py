#!/usr/bin/env python3
"""Collect EUKulele's rank-wise MAG assignments, retaining their native support."""
import argparse
import csv
from pathlib import Path

RANKS = ['domain', 'supergroup', 'kingdom', 'division', 'phylum', 'class',
         'order', 'family', 'genus', 'species']


def read_max_levels(path):
    with path.open(newline='') as handle:
        sample = handle.read(8192)
        handle.seek(0)
        delimiter = '\t' if '\t' in sample.splitlines()[0] else ','
        reader = csv.DictReader(handle, delimiter=delimiter)
        if not {'max_taxa', 'proportion_id'} <= set(reader.fieldnames or []):
            raise ValueError(f'Missing EUKulele max_taxa/proportion_id columns in {path}')
        rank_column = reader.fieldnames[0]  # EUKulele writes the rank as its DataFrame index.
        return {row[rank_column].lower(): (row['max_taxa'], row['proportion_id']) for row in reader}


def collect(eukulele, inventory, quality, output):
    with open(inventory) as handle:
        names = [row['MAG'] for row in csv.DictReader(handle, delimiter='\t')]
    with open(quality) as handle:
        lineages = {row['Name']: row.get('EukCC_lineage', '')
                    for row in csv.DictReader(handle, delimiter='\t')}
    reports = {}
    # EUKulele adds a report suffix to the sample name. Match the longest full
    # MAG ID so dotted IDs and IDs that are prefixes of others remain distinct.
    ordered = sorted(names, key=len, reverse=True)
    for path in sorted((Path(eukulele) / 'results' / 'max_level_mags').glob('*')):
        if not path.is_file() or path.name.startswith('.'):
            continue
        name = next((name for name in ordered if path.name == name or
                     any(path.name.startswith(name + separator) for separator in ('.', '-', '_'))), None)
        if name is None:
            continue
        if name in reports:
            raise ValueError(f'Multiple EUKulele rank summaries for {name}')
        reports[name] = read_max_levels(path)
    missing = set(names) - reports.keys()
    if missing:
        raise FileNotFoundError('Missing EUKulele rank summaries for: ' + ', '.join(sorted(missing)))
    ranks = [rank for rank in RANKS if any(rank in report for report in reports.values())]
    ranks.extend(sorted({rank for report in reports.values() for rank in report} - set(ranks)))
    fields = ['Name', 'EukCC_lineage'] + [field for rank in ranks
                                         for field in (rank, rank + '_proportion')]
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for name in names:
            row = dict(Name=name, EukCC_lineage=lineages.get(name, ''))
            for rank, (taxon, proportion) in reports[name].items():
                row[rank], row[rank + '_proportion'] = taxon, proportion
            writer.writerow(row)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('eukulele', 'inventory', 'quality', 'output'):
        parser.add_argument('--' + name, required=True)
    collect(**vars(parser.parse_args()))

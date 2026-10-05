#!/usr/bin/env python3
"""Aggregate native MetaEuk protein taxonomy into a supported MAG lineage."""
import argparse
import csv
import warnings
from collections import Counter
from pathlib import Path

FIELDS = ['Name', 'EukCC_lineage', 'Taxonomy', 'Taxid', 'Assigned_rank',
          'Taxonomy_status', 'Total_proteins', 'Classified_proteins',
          'Classified_fraction', 'Supporting_proteins', 'Supporting_fraction',
          'Classified_contigs', 'Conflicting_contigs']


def read_tree(path):
    """Read the indented, six-column MMseqs2 taxonomyreport (Kraken format)."""
    nodes, stack = {}, []
    with open(path) as handle:
        for row in csv.reader(handle, delimiter='\t'):
            if len(row) != 6:
                raise ValueError(f'Expected six taxonomyreport columns in {path}: {row}')
            taxid = int(row[4])
            if taxid == 0:
                continue
            name = row[5].lstrip(' ')
            depth = len(row[5]) - len(name)
            while stack and stack[-1][0] >= depth:
                stack.pop()
            ancestors = tuple(item[1] for item in stack) + (taxid,)
            nodes[taxid] = (row[3], name, ancestors)
            stack.append((depth, taxid))
    return nodes


def read_assignments(path, nodes):
    assignments = {}
    reported = set()
    with open(path) as handle:
        for row in csv.reader(handle, delimiter='\t'):
            if len(row) < 4:
                raise ValueError(f'Malformed taxonomy assignment in {path}: {row}')
            identifier, taxid = row[0], int(row[1])
            if identifier in assignments:
                raise ValueError(f'Duplicate taxonomy assignment in {path}: {identifier}')
            if taxid and taxid not in nodes:
                # The sequence-based reference report can omit predicted taxa.
                # --tax-lineage 2 supplies numeric ancestry in the final column.
                try:
                    lineage = tuple(int(value) for value in row[-1].split(';') if value)
                except ValueError:
                    lineage = ()
                # MetaEuk numeric lineages omit root in some versions.
                if lineage and lineage[0] != 1:
                    lineage = (1,) + lineage
                ancestors = lineage[:-1]
                if (not ancestors or lineage[-1] != taxid or
                        len(set(lineage)) != len(lineage) or
                        any(ancestor in nodes and nodes[ancestor][2] != ancestors[:i + 1]
                            for i, ancestor in enumerate(ancestors))):
                    raise ValueError(
                        f'Taxid {taxid} absent from reference taxonomy report; '
                        f'cannot resolve numeric lineage in {path}: {row[-1]!r}')
                if all(ancestor in nodes for ancestor in ancestors):
                    nodes[taxid] = (row[2], row[3], lineage)
                else:
                    resolved = next((ancestor for ancestor in reversed(ancestors)
                                     if ancestor in nodes and ancestor != 1), 0)
                    if taxid not in reported:
                        warnings.warn(
                            f'Taxid {taxid} in {path} has ancestors missing from the '
                            f'reference report; using ancestor {resolved} '
                            f'({nodes[resolved][1] if resolved else "Unclassified"})',
                            stacklevel=2)
                        reported.add(taxid)
                    taxid = resolved
            assignments[identifier] = taxid
    return assignments


def collect(metaeuk, inventory, quality, output, majority=0.8):
    if not 0.5 < majority <= 1:
        raise ValueError('majority must be greater than 0.5 and at most 1')
    with open(inventory) as handle:
        names = [row['MAG'] for row in csv.DictReader(handle, delimiter='\t')]
    if len(names) != len(set(names)):
        raise ValueError('Duplicate MAGs in inventory')
    with open(quality) as handle:
        lineages = {row['Name']: row.get('EukCC_lineage', '')
                    for row in csv.DictReader(handle, delimiter='\t')}
    base = Path(metaeuk)
    nodes = read_tree(base / 'reference_taxonomy.tsv') if names else {}
    rows = []
    for name in names:
        predictions = read_assignments(base / name / 'taxonomy_tax_per_pred.tsv', nodes)
        contigs = read_assignments(base / name / 'taxonomy_tax_per_contig.tsv', nodes)
        counts = Counter()
        classified = sum(taxid != 0 for taxid in predictions.values())
        for taxid in predictions.values():
            if taxid:
                counts.update(nodes[taxid][2])
        eligible = [taxid for taxid, count in counts.items()
                    if taxid != 1 and count / classified >= majority]
        selected = max(eligible, key=lambda taxid: len(nodes[taxid][2])) if eligible else 0
        support = counts[selected] if selected else 0
        lineage = ';'.join(nodes[taxid][1] for taxid in nodes[selected][2]) if selected else 'Unclassified'
        # Broader ancestor assignments are unresolved, rather than conflicting.
        conflicts = sum(bool(taxid and selected and
                             selected not in nodes[taxid][2] and
                             taxid not in nodes[selected][2]) for taxid in contigs.values())
        total = len(predictions)
        rows.append(dict(Name=name, EukCC_lineage=lineages.get(name, ''),
                         Taxonomy=lineage, Taxid=selected,
                         Assigned_rank=nodes[selected][0] if selected else '',
                         Taxonomy_status='Assigned' if selected else 'Unclassified',
                         Total_proteins=total, Classified_proteins=classified,
                         Classified_fraction=classified / total if total else 0,
                         Supporting_proteins=support,
                         Supporting_fraction=support / classified if classified else 0,
                         Classified_contigs=sum(taxid != 0 for taxid in contigs.values()),
                         Conflicting_contigs=conflicts))
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('metaeuk', 'inventory', 'quality', 'output'):
        parser.add_argument('--' + name, required=True)
    parser.add_argument('--majority', type=float, default=0.8)
    collect(**vars(parser.parse_args()))

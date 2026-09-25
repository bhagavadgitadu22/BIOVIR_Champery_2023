#!/usr/bin/env python3
"""Attach eggNOG annotations to MAG CDSs and list ribosomal protein gene IDs."""
import argparse
import csv
import re
from prepare_mag_genes import attributes, encode_attributes


def annotate(gff, annotations, output, ribosomal):
    rows = {}
    with open(annotations) as source:
        for line in source:
            if line.startswith('#query\t'):
                columns = line[1:].rstrip('\n').split('\t')
                break
        else:
            raise ValueError(f'No eggNOG #query header in {annotations}')
        for row in csv.DictReader((line for line in source if not line.startswith('#')),
                                  fieldnames=columns, delimiter='\t'):
            rows[row['query']] = row
    ribosomal_ids = set()
    with open(gff) as source, open(output, 'w') as target:
        in_fasta = False
        for line in source:
            if line.startswith('##FASTA'):
                in_fasta = True
            if not in_fasta and not line.startswith('#') and line.strip():
                fields = line.rstrip('\n').split('\t')
                attrs = attributes(fields[8])
                gene_id = attrs.get('locus_tag')
                row = rows.get(gene_id, {})
                if fields[2] == 'CDS':
                    attrs.update({'eggnog_' + key: value for key, value in row.items()
                                  if key != 'query' and value not in ('', '-', None)})
                    description = row.get('Description', '')
                    attrs['product'] = description if description not in ('', '-') else 'hypothetical protein'
                    # Exclude enzymes modifying ribosomal proteins from the HE set.
                    if (re.search(r'ribosomal (?:subunit )?protein', description, re.I)
                            and not re.search(r'methyl|hydroxy|acetyl|kinase|assembly|biogenesis', description, re.I)):
                        ribosomal_ids.add(gene_id)
                    fields[8] = encode_attributes(attrs)
                    line = '\t'.join(fields) + '\n'
            target.write(line)
    with open(ribosomal, 'w') as target:
        for gene_id in sorted(ribosomal_ids):
            target.write(gene_id + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('gff', 'annotations', 'output', 'ribosomal'):
        parser.add_argument('--' + name, required=True)
    annotate(**vars(parser.parse_args()))

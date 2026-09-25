#!/usr/bin/env python3
"""Give Prodigal/MetaEuk genes matching MAG-specific FASTA and GFF identifiers."""
import argparse
import re
import shutil
from pathlib import Path
from urllib.parse import quote, unquote


def fasta_records(path):
    with open(path) as handle:
        header, sequence = None, []
        for line in handle:
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(sequence)
                header, sequence = line[1:].strip(), []
            else:
                sequence.append(line.strip())
        if header is not None:
            yield header, ''.join(sequence)


def attributes(text):
    return {key: unquote(value) for key, value in
            (item.split('=', 1) for item in text.strip().split(';') if '=' in item)}


def encode_attributes(values):
    return ';'.join(f'{key}={quote(str(value), safe="|:_-.+")}' for key, value in values.items())


def gene_key(header, genome_type):
    if genome_type == 'prokaryotic':
        return re.search(r'\bID=([^;\s]+)', header).group(1)
    fields = header.split()[0].split('|')
    # MetaEuk v6+ uses target|contig|strand|low_coord as the TCS identifier.
    return '|'.join([*fields[:3], fields[6]])


def prepare(mag, genome_type, fasta, faa, ffn, gff, output_faa, output_ffn, output_gff):
    genes = {}
    with open(output_faa, 'w') as target:
        for index, (header, sequence) in enumerate(fasta_records(faa), 1):
            key = gene_key(header, genome_type)
            if key in genes:
                raise ValueError(f'Duplicate predicted gene: {key}')
            genes[key] = f'{mag}_CDS_{index:06d}'
            target.write(f'>{genes[key]}\n{sequence}\n')
    coding_ids = set()
    with open(output_ffn, 'w') as target:
        for header, sequence in fasta_records(ffn):
            key = gene_key(header, genome_type)
            coding_ids.add(key)
            target.write(f'>{genes[key]}\n{sequence}\n')
    if coding_ids != set(genes):
        raise ValueError('Protein and coding nucleotide gene IDs differ')

    features = []
    with open(gff) as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            fields = line.rstrip('\n').split('\t')
            if fields[2] != 'CDS':
                continue
            attrs = attributes(fields[8])
            key = attrs['ID'] if genome_type == 'prokaryotic' else attrs['TCS_ID'].rsplit('_CDS_', 1)[0]
            gene_id = genes[key]
            attrs.update(ID=gene_id, locus_tag=gene_id, protein_id=gene_id)
            if genome_type == 'eukaryotic':
                attrs['Parent'] = gene_id + '_mRNA'
            fields[8] = encode_attributes(attrs)
            features.append((key, fields))
    if {key for key, _ in features} != set(genes):
        raise ValueError('GFF and FASTA gene IDs differ')

    with open(output_gff, 'w') as target:
        target.write('##gff-version 3\n')
        for header, sequence in fasta_records(fasta):
            target.write(f'##sequence-region {header.split()[0]} 1 {len(sequence)}\n')
        # Explicit transcript parents allow theBIGbam to join CDS segments across introns.
        if genome_type == 'eukaryotic':
            by_gene = {}
            for key, fields in features:
                by_gene.setdefault(key, []).append(fields)
            for key, parts in by_gene.items():
                gene_id = genes[key]
                parent = parts[0].copy()
                parent[2] = 'mRNA'
                parent[3] = str(min(int(p[3]) for p in parts))
                parent[4] = str(max(int(p[4]) for p in parts))
                parent[7] = '.'
                parent[8] = encode_attributes(dict(ID=gene_id+'_mRNA', locus_tag=gene_id))
                target.write('\t'.join(parent) + '\n')
                for part in parts:
                    target.write('\t'.join(part) + '\n')
        else:
            for _, fields in features:
                target.write('\t'.join(fields) + '\n')
        target.write('##FASTA\n')
        with open(fasta) as source:
            shutil.copyfileobj(source, target)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('mag', 'genome-type', 'fasta', 'faa', 'ffn', 'gff', 'output-faa', 'output-ffn', 'output-gff'):
        parser.add_argument('--' + name, required=True)
    args = parser.parse_args()
    for path in (args.output_faa, args.output_ffn, args.output_gff):
        Path(path).parent.mkdir(parents=True, exist_ok=True)
    prepare(**vars(args))

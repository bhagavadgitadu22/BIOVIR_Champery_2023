"""Length-weighted raw-bin fractions; proportional scores are not probabilities.

Use score/sum(scores) for nonnegative scores. Missing/zero rows are unclassified;
tied positive maxima are unclassified only for hard assignment. Denominator is
always total bin length. No bins or contigs are removed or routed.
"""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path

CLASSES = ('Eukaryote', 'EukaryoteVirus', 'Plasmid', 'Prokaryote', 'ProkaryoteVirus')
COLUMNS = ['Assembly', 'Source_binner', 'Original_bin_ID', 'Source_FASTA',
           'Contig_count', 'Total_length', 'Candidate_group'] + [
    f'Hard_fraction_{label}' for label in CLASSES] + [
    f'Proportional_fraction_{label}' for label in CLASSES] + [
    'GFA_dominant_component', 'GFA_max_component_bin_fraction',
    'GFA_dominant_component_purity']


def predictions(path):
    result = {}
    with open(path, newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not {'Sequence Name', *CLASSES}.issubset(reader.fieldnames or []):
            raise ValueError(f'Missing prediction columns in {path}')
        for row in reader:
            name = row['Sequence Name'].split()[0]
            if name in result:
                raise ValueError(f'Duplicate prediction: {name} in {path}')
            scores = [float(row[c]) for c in CLASSES]
            if any(not math.isfinite(v) or v < 0 for v in scores):
                raise ValueError(f'Expected finite nonnegative scores for {name} in {path}')
            maximum = max(scores)
            if maximum == 0:
                result[name] = (5, [0.] * 5 + [1.])
                continue
            scaled = [v / maximum for v in scores]
            total = sum(scaled)
            hard = scores.index(maximum) if scores.count(maximum) == 1 else 5
            result[name] = (hard, [v / total for v in scaled] + [0.])
    return result


def fasta_lengths(path):
    seen = set()
    name, length = None, 0
    with open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    if not length:
                        raise ValueError(f'Empty sequence {name} in {path}')
                    yield name, length
                name = line[1:].split()[0]
                if name in seen:
                    raise ValueError(f'Duplicate contig {name} in {path}')
                seen.add(name)
                length = 0
            elif line.strip():
                if name is None:
                    raise ValueError(f'Sequence before FASTA header in {path}')
                length += len(''.join(line.split()))
    if name is None or not length:
        raise ValueError(f'Empty FASTA or sequence in {path}')
    yield name, length


def graph_index(path):
    # Shared parser keeps component IDs consistent with the GFA analysis reports.
    from gfa_pattern_report import parse_gfa, connected_components
    lengths, adjacency, _, _ = parse_gfa(path)
    if any(length <= 0 for length in lengths.values()):
        raise ValueError('GFA segments must have positive lengths')
    by_node, members = connected_components(adjacency)
    totals = {component: sum(lengths[node] for node in nodes)
              for component, nodes in members.items()}
    return lengths, by_node, totals


def summarize(path, assembly, binner, scores, graph=None):
    hard, proportional = [0] * 6, [0.] * 6
    total = count = 0
    component_bases = defaultdict(int)
    for name, length in fasta_lengths(path):
        total += length
        count += 1
        if graph is not None:
            lengths, by_node, component_totals = graph
            prefix = assembly + '_'
            node = name[len(prefix):] if name.startswith(prefix) else name
            if node not in lengths:
                raise ValueError(f'Bin contig {name!r} is absent from the GFA')
            if length != lengths[node]:
                raise ValueError(f'Bin/GFA length mismatch for {name!r}')
            component_bases[by_node[node]] += length
        label, weights = scores.get(name, (5, [0.] * 5 + [1.]))
        hard[label] += length
        for i, weight in enumerate(weights):
            proportional[i] += length * weight
    prokaryotic_bases = hard[3] + hard[2]
    group = ('Prokaryotic' if prokaryotic_bases > total / 2 else
             'Eukaryotic' if hard[0] > total / 2 else
             'EukaryoteVirus' if hard[1] > total / 2 else
             'ProkaryoteVirus' if hard[4] > total / 2 else 'Undetermined')
    values = [assembly, binner, path.stem, str(path.resolve()), count, total,
              group]
    values += [f'{v / total:.12g}' for v in (*hard[:5], *proportional[:5])]
    if graph is None:
        values += ['NA'] * 3
    else:
        dominant = min(component_bases, key=lambda c: (-component_bases[c], c))
        shared = component_bases[dominant]
        component_total = graph[2][dominant]
        values += [dominant, f'{shared / total:.12g}',
                   f'{shared / component_total:.12g}']
    return dict(zip(COLUMNS, values))


def build_report(assembly, prediction_file, directories, output, gfa):
    scores = predictions(prediction_file)
    graph = graph_index(gfa)
    with open(output, 'w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=COLUMNS, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for binner, directory in directories:
            directory = Path(directory)
            if not directory.is_dir():
                raise FileNotFoundError(directory)
            for path in sorted(directory.iterdir()):
                if path.is_file() and path.suffix.lower() in {'.fa', '.fna', '.fasta'}:
                    writer.writerow(summarize(path, assembly, binner, scores, graph))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--assembly', required=True)
    parser.add_argument('--predictions', required=True)
    parser.add_argument('--gfa', required=True)
    for binner in ('metabat2', 'comebin', 'metacat'):
        parser.add_argument('--' + binner, required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    build_report(args.assembly, args.predictions,
                 [(name, getattr(args, name)) for name in ('metabat2', 'comebin', 'metacat')], args.output, args.gfa)

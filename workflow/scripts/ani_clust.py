#!/usr/bin/env python

import time, resource, platform, sys, argparse, gzip, csv


CHECKV_QUALITY_RANK = {
    "not-determined": 0,
    "undetermined": 0,
    "low-quality": 1,
    "medium-quality": 2,
    "high-quality": 3,
    "complete": 4,
}


def parse_checkv(path):
    """Return CheckV quality and completeness keyed by contig ID."""
    scores = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"contig_id", "checkv_quality", "completeness"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError("Missing CheckV column(s): " + ", ".join(sorted(missing)))
        for row in reader:
            contig_id = row["contig_id"].strip()
            if not contig_id:
                continue
            quality = row["checkv_quality"].strip().lower().replace("_", "-").replace(" ", "-")
            raw_completeness = row["completeness"].strip().rstrip("%")
            try:
                completeness = float(raw_completeness)
            except ValueError:
                completeness = -1.0
            scores[contig_id] = (CHECKV_QUALITY_RANK.get(quality, 0), completeness)
    return scores

def parse_seqs(path):
    handle = gzip.open(path) if path.split('.')[-1] == 'gz' else open(path)
    id = next(handle).split()[0][1:]
    seq = ''
    for line in handle:
        if line[0] == '>':
            yield id, seq
            id = line.split()[0][1:]
            seq = ''
        else:
            seq += line.rstrip()
    yield id, seq
    handle.close()

def log_time(start):
    current_time = time.time()
    program_time = round(current_time - start, 2)
    peak_ram = round(max_mem_usage(), 2)
    print("time: %s seconds, peak RAM: %s GB" % (program_time, peak_ram))

def max_mem_usage():
    """ Return max mem usage (Gb) of self and child processes """
    max_mem_self = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    max_mem_child = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    if platform.system() == 'Linux':
        return round((max_mem_self + max_mem_child)/float(1e6), 2)
    else:
        return round((max_mem_self + max_mem_child)/float(1e9), 2)

def parse_arguments():
    parser = argparse.ArgumentParser(
        formatter_class=argparse.RawTextHelpFormatter,
        usage=argparse.SUPPRESS,
        description="Centroid based sequence clustering"
    )
    parser.add_argument('--fna', type=str, required=True, metavar='PATH',
        help="""Path to nucleotide sequences""")
    parser.add_argument('--ani', type=str, required=True, metavar='PATH',
        help="""Path to tab-delimited file with fields: [qname, tname, num_alns, ani, qcov, tcov]""")
    parser.add_argument('--checkv', type=str, required=True, metavar='PATH',
        help="""Path to CheckV quality_summary.tsv used to select representatives""")
    parser.add_argument('--out', type=str, required=True, metavar='BASENAME',
        help="""Path to output file""")
    parser.add_argument('--exclude', type=str, metavar='PATH',
        help="""Path to list of sequence ids to exclude from clustering""")
    parser.add_argument('--keep', type=str, metavar='PATH',
        help="""Path to list of sequence ids to keep from clustering""")
    parser.add_argument('--min_ani', type=float, metavar='FLOAT', default=95,
        help="""Minimum average nucleotide identity (0...100, default=95)""")
    parser.add_argument('--min_qcov', type=float, metavar='FLOAT', default=0,
        help="""Minimum alignment coverage of longer sequence (0...100, default=0)""")
    parser.add_argument('--min_tcov', type=float, metavar='FLOAT', default=85,
        help="""Minimum alignment coverage of shorter sequence (0...100, default=85)""")
    parser.add_argument('--min_length', type=float, metavar='INT', default=1,
        help="""Minimum sequence length (default=1)""")
    return vars(parser.parse_args())

# main
start = time.time()

# args
args = parse_arguments()

# list seqs, sorted by length
print("\nreading sequences...")
seq_lengths = {}
exclude = set([_.rstrip() for _ in open(args['exclude'])]) if args['exclude'] else None
keep = set([_.rstrip() for _ in open(args['keep'])]) if args['keep'] else None
for index, r in enumerate(parse_seqs(args['fna'])):
    id, seq  = r
    if len(seq) < args['min_length']:
        continue
    elif exclude and id in exclude:
        continue
    elif keep and id not in keep:
        continue
    else:
        seq_lengths[id] = len(seq)
seqs = [x[0] for x in sorted(seq_lengths.items(), key=lambda x: x[1], reverse=True)]
print("%s sequences retained from fna" % len(seqs))
log_time(start)

checkv_scores = parse_checkv(args['checkv'])
missing_checkv = set(seqs) - set(checkv_scores)
if missing_checkv:
    preview = ", ".join(sorted(missing_checkv)[:5])
    raise ValueError("%s sequences lack CheckV results (%s)" % (len(missing_checkv), preview))

# store edges
print("\nstoring edges...")
num_edges = 0
edges = dict([(x,[]) for x in seqs])
handle = gzip.open(args['ani']) if args['ani'].split('.')[-1] == 'gz' else open(args['ani'])
for index, line in enumerate(handle):
    qname, tname, num_alns, ani, qcov, tcov = line.split()
    if qname == tname:
        continue
    elif qname not in edges or tname not in edges:
        continue
    elif float(qcov) < args['min_qcov'] or float(tcov) < args['min_tcov'] or float(ani) < args['min_ani']:
        continue
    edges[qname].append(tname)
    num_edges += 1
#   if not num_edges % 1000000:
#       current_time = time.time()
#       program_time = round(current_time - start, 2)
#       peak_ram = round(max_mem_usage(), 2)
#       print("num edges: %s, seconds: %s, GB: %s" % (num_edges, program_time, peak_ram))
handle.close()
print("%s edges retained from blastani" % num_edges)
print("%s edges currently stored" % sum([len(_) for _ in edges.values()]))
log_time(start)

# cluster
print("\nclustering...")
clust_to_seqs = {}
seq_to_clust = {}
# loop over seqs in sorted order
for seq_id in seqs:
    # seq already been assigned; cant be centroid
    if seq_id in seq_to_clust:
        continue
    # seq is centroid for new cluster
    else:
        # add self to cluster
        clust_to_seqs[seq_id] = [seq_id]
        seq_to_clust[seq_id] = seq_id
        # update with cluster members
        for mem_id in edges[seq_id]:
            if mem_id not in seq_to_clust:
                clust_to_seqs[seq_id].append(mem_id)
                seq_to_clust[mem_id] = seq_id
print("%s total clusters" % len(clust_to_seqs))
log_time(start)

# Preserve the length-seeded cluster membership above, but select the strongest
# biological representative within each cluster. ID is the final deterministic
# tie-breaker (ascending), hence the explicit min after negating numeric scores.
representative_clusters = []
for mem_ids in clust_to_seqs.values():
    representative = min(
        mem_ids,
        key=lambda member: (
            -checkv_scores[member][0],
            -checkv_scores[member][1],
            -seq_lengths[member],
            member,
        ),
    )
    ordered_members = [representative] + sorted(member for member in mem_ids if member != representative)
    representative_clusters.append((representative, ordered_members))
representative_clusters.sort(key=lambda cluster: cluster[0])

# write
print("\nwriting clusters...")
out = open(args['out'], 'w')
for seq_id, mem_ids in representative_clusters:
    out.write(seq_id + '\t' + ','.join(mem_ids)+'\n')
log_time(start)


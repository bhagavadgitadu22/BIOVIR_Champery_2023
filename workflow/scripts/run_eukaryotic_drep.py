#!/usr/bin/env python3
"""Run dRep on assessed genomes, handling empty and singleton filtered sets."""
import argparse
import shutil
import subprocess

from extract_eukaryotic_candidates import (
    empty_output_directory, fastas, fasta_lengths, read_table, write_table,
)


def run(args):
    genomes = fastas(args.bins)
    quality = {row["genome"]: row for row in read_table(args.genome_info, ",")}
    if {p.name for p in genomes} != quality.keys():
        raise ValueError("Assessed FASTAs and dRep genomeInfo names differ")
    # Match dRep's default length cutoff as well as its inclusive quality cutoffs.
    passing = [p for p in genomes
               if float(quality[p.name]["completeness"]) >= args.completeness
               and float(quality[p.name]["contamination"]) <= args.contamination
               and sum(fasta_lengths(p).values()) >= args.min_length]
    work = empty_output_directory(args.work)
    if len(passing) < 2:
        representatives = work / "dereplicated_genomes"
        representatives.mkdir()
        write_table(work / "data_tables/Cdb.csv", ["genome", "secondary_cluster"],
                    [{"genome": p.name, "secondary_cluster": "1_1"} for p in passing], ",")
        for path in passing:
            shutil.copy2(path, representatives / path.name)
        mode = "singleton" if passing else "empty"
    else:
        subprocess.run([
            "dRep", "dereplicate", str(work), "-p", str(args.threads),
            "-comp", str(args.completeness), "-con", str(args.contamination),
            "-sa", str(args.ani), "-nc", str(args.coverage), "-l", str(args.min_length),
            "-comW", "1", "-conW", "5", "-strW", "0", "-N50W", "0.5",
            "-sizeW", "0", "-centW", "0", "--genomeInfo", str(args.genome_info),
            "-g", *map(str, genomes),
        ], check=True)
        mode = "dRep"
    write_table(work / "run_status.tsv", ["Mode"], [{"Mode": mode}])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("bins", "genome-info", "work"):
        parser.add_argument("--" + key, required=True)
    for key in ("completeness", "contamination", "ani", "coverage"):
        parser.add_argument("--" + key, type=float, required=True)
    parser.add_argument("--threads", type=int, required=True)
    parser.add_argument("--min-length", type=int, default=50000)
    run(parser.parse_args())


if __name__ == "__main__":
    main()

import sys

# File paths
gfa_file = sys.argv[1]
fasta_output = sys.argv[2]

# Open GFA file and write to FASTA file
with open(gfa_file, "r") as gfa, open(fasta_output, "w") as fasta:
    for line in gfa:
        if line.startswith("S"):  # Look for 'S' lines
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                contig_name = parts[1]  # Contig name
                sequence = parts[2]    # Contig sequence
                # Write to FASTA format
                fasta.write(f">{contig_name}\n{sequence}\n")

print(f"FASTA file written to: {fasta_output}")
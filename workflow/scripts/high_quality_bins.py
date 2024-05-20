import os
import sys

def determine_confidence(input_file, output_file):
    list_contigs_HQ = []
    idx = 0
    with open(input_file, 'r') as f:
        for line in f:
            if idx == 0:
                idx += 1
            else:
                elmt = line.split('\t')
                if (elmt[4] != "NA" and float(elmt[4])>90) or (elmt[11] != "NA" and float(elmt[11])>90):
                    list_contigs_HQ.append(elmt[0])

    file_out = open(output_file, 'w')
    for item in list_contigs_HQ:
        file_out.write(item+"\n")

determine_confidence(sys.argv[1], sys.argv[2])

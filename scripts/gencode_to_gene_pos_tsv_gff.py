#!/usr/bin/env python3

### converts gencode gff file to tsv file with gene id, chromosome, gene start, gene end, gene strand, gene name, and gene type
### usage, e.g. for gencode v49: python3 gencode_to_gene_pos_tsv.py https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gff3.gz gencode.v49.annotation.genes.tsv

import sys

from gencode_to_gene_pos_tsv import write_gene_pos_tsv


def gtf_attribute(fields, key):
    value = [f for f in map(str.strip, fields) if f.startswith(f"{key} ")][0]
    return value.split(" ")[1].replace('"', "")


if __name__ == "__main__":
    write_gene_pos_tsv(sys.argv[1], sys.argv[2], gtf_attribute)

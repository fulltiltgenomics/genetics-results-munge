#!/usr/bin/env python3

### converts gencode gff file to tsv file with gene id, chromosome, gene start, gene end, gene strand, gene name, and gene type
### usage, e.g. for gencode v49: python3 gencode_to_gene_pos_tsv.py https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_49/gencode.v49.annotation.gff3.gz gencode.v49.annotation.genes.tsv

import sys
import gzip
import io
import urllib.request

from sumstat_utils import chrom_code


def gff3_attribute(fields, key):
    return [f for f in fields if f.startswith(f"{key}=")][0].split("=")[1]


def write_gene_pos_tsv(gencode_file, output_tsv_file, attribute):
    """Write one row per `gene` line; `attribute(fields, key)` reads a key out of column 9's
    `;`-split fields, which is the only place the GFF3 and GTF spellings differ."""
    outfile_handle = open(output_tsv_file, "wt")
    outfile_handle.write(
        "gene_id\tchrom\tgene_start\tgene_end\tgene_strand\tgene_name\tgene_type\n"
    )

    response = None
    if gencode_file.startswith("http://") or gencode_file.startswith("https://"):
        response = urllib.request.urlopen(gencode_file)
        f = io.TextIOWrapper(gzip.GzipFile(fileobj=response), encoding="utf-8")
    else:
        f = gzip.open(gencode_file, "rt")

    for line in f:
        if line.startswith("#"):
            continue
        s = line.strip().split("\t")
        if s[2] != "gene":
            continue
        chrom = chrom_code(s[0])
        gene_start = s[3]
        gene_end = s[4]
        gene_strand = s[6]
        fields = s[8].split(";")
        gene_id = attribute(fields, "gene_id")
        gene_name = attribute(fields, "gene_name")
        gene_type = attribute(fields, "gene_type")
        outfile_handle.write(
            f"{gene_id}\t{chrom}\t{gene_start}\t{gene_end}\t{gene_strand}\t{gene_name}\t{gene_type}\n"
        )

    f.close()
    if response is not None:
        response.close()

    outfile_handle.close()


if __name__ == "__main__":
    write_gene_pos_tsv(sys.argv[1], sys.argv[2], gff3_attribute)

#!/usr/bin/env python3
"""
Build a FASTA + GTF reference for CROP-seq guide (gRNA) transcripts.

Each guide becomes its own "chromosome" consisting of:
    U6 promoter  +  guide sequence  +  Rest (scaffold / downstream vector)

Outputs:
    <prefix>.fa                 FASTA, one contig per guide
    <prefix>.gtf                gene/transcript/exon GTF (for cellranger mkref / STAR)
    <prefix>_structure.gtf      feature-level GTF (gene, U6, gRNA, Rest) for visualisation
"""
import argparse
import json
import os
import sys

import pandas as pd


FASTA_HEADER = ">{chrom}_chrom dna:chromosome chromosome:GRCh38:{chrom}_chrom:1:{length}:1 REF"

GTF_TEMPLATE = (
    '{chrom}_chrom\thavana\tgene\t1\t{length}\t.\t+\t.\t'
    'gene_id "{id}_gene"; gene_name "{id}_gene"; gene_source "ensembl_havana"; gene_biotype "lincRNA";\n'
    '{chrom}_chrom\thavana\ttranscript\t1\t{length}\t.\t+\t.\t'
    'gene_id "{id}_gene"; transcript_id "{id}_transcript"; gene_name "{id}_gene"; '
    'gene_source "ensembl_havana"; gene_biotype "lincRNA"; transcript_name "{id}_transcript"; '
    'transcript_source "havana";\n'
    '{chrom}_chrom\thavana\texon\t1\t{length}\t.\t+\t.\t'
    'gene_id "{id}_gene"; transcript_id "{id}_transcript"; exon_number "1"; gene_name "{id}_gene"; '
    'gene_source "ensembl_havana"; gene_biotype "lincRNA"; transcript_name "{id}_transcript"; '
    'transcript_source "havana"; exon_id "{id}_exon";\n'
)

STRUCT_TEMPLATE = '{chrom}_chrom\thavana\t{type}\t{start}\t{end}\t.\t+\t.\tgene_name "{id}_gene";\n'


def load_config(path):
    """Load U6/Rest sequences from a JSON or YAML file."""
    ext = os.path.splitext(path)[1].lower()
    with open(path) as fh:
        if ext in (".yaml", ".yml"):
            try:
                import yaml
            except ImportError:
                sys.exit("YAML config given but PyYAML is not installed (pip install pyyaml), "
                         "or use a .json config instead.")
            cfg = yaml.safe_load(fh)
        else:
            cfg = json.load(fh)

    missing = [k for k in ("U6_seq", "Rest_seq") if k not in cfg]
    if missing:
        sys.exit(f"Config {path} is missing key(s): {', '.join(missing)}")

    # Allow sequences to be written over several lines / with spaces in the config
    return {k: "".join(str(cfg[k]).split()).upper() for k in ("U6_seq", "Rest_seq")}


def read_guides(path, header):
    df = pd.read_csv(path, header=0 if header else None)
    if df.shape[1] < 2:
        sys.exit(f"{path}: expected 2 columns (oligo_name, sequence), found {df.shape[1]}")
    df = df.iloc[:, :2]
    df.columns = ["oligo_name", "sequence"]
    df["oligo_name"] = df["oligo_name"].astype(str).str.strip()
    df["sequence"] = df["sequence"].astype(str).str.strip().str.upper()

    dups = df["oligo_name"][df["oligo_name"].duplicated()].unique()
    if len(dups):
        sys.exit(f"Duplicate oligo names in {path}: {', '.join(dups)}")
    bad = df.loc[~df["sequence"].str.fullmatch(r"[ACGTN]+"), "oligo_name"].tolist()
    if bad:
        sys.exit(f"Non-ACGTN characters in sequence(s) for: {', '.join(bad)}")
    return df


def write_annotation(guides, u6_seq, rest_seq, out_fasta, out_gtf, out_struct):
    fasta_entries, gtf_entries, struct_entries = [], [], []
    u6_len = len(u6_seq)

    for name, guide in zip(guides["oligo_name"], guides["sequence"]):
        sequence = u6_seq + guide + rest_seq
        length = len(sequence)
        grna_start, grna_end = u6_len + 1, u6_len + len(guide)
        rest_start = grna_end + 1

        fasta_entries.append(FASTA_HEADER.format(chrom=name, length=length))
        fasta_entries.append(sequence)

        gtf_entries.append(GTF_TEMPLATE.format(chrom=name, id=name, length=length))

        for ftype, start, end in (("gene", 1, length),
                                  ("U6", 1, u6_len),
                                  ("gRNA", grna_start, grna_end),
                                  ("Rest", rest_start, length)):
            struct_entries.append(STRUCT_TEMPLATE.format(
                chrom=name, id=name, type=ftype, start=start, end=end))

    with open(out_fasta, "w") as fh:
        fh.write("\n".join(fasta_entries) + "\n")
    with open(out_gtf, "w") as fh:
        fh.writelines(gtf_entries)
    with open(out_struct, "w") as fh:
        fh.writelines(struct_entries)


def main():
    p = argparse.ArgumentParser(
        description="Build FASTA + GTF for CROP-seq guide transcripts (U6 + guide + Rest).",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument("-i", "--input", required=True,
                   help="CSV with 2 columns: oligo_name, guide sequence")
    p.add_argument("-c", "--config", required=True,
                   help="JSON or YAML file with keys 'U6_seq' and 'Rest_seq'")
    p.add_argument("-o", "--out-prefix", default="oligo_pool_plasmid",
                   help="Output prefix -> <prefix>.fa, <prefix>.gtf, <prefix>_structure.gtf")
    p.add_argument("--header", action="store_true",
                   help="Input CSV has a header row")
    args = p.parse_args()

    cfg = load_config(args.config)
    guides = read_guides(args.input, args.header)

    out_dir = os.path.dirname(args.out_prefix)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    out_fasta = f"{args.out_prefix}.fa"
    out_gtf = f"{args.out_prefix}.gtf"
    out_struct = f"{args.out_prefix}_structure.gtf"
    write_annotation(guides, cfg["U6_seq"], cfg["Rest_seq"], out_fasta, out_gtf, out_struct)

    print(f"Wrote {len(guides)} guides -> {out_fasta}, {out_gtf}, {out_struct}")


if __name__ == "__main__":
    main()

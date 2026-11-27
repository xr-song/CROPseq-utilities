# `prep_crop_guide_fa_gtf.py`

Builds a custom FASTA + GTF for CROP-seq guide transcripts, so guide reads can be counted
alongside the transcriptome (e.g. by appending to a reference for `cellranger mkref` / STAR).

Each guide becomes its own contig: **U6 promoter + guide + Rest (scaffold/vector)**.

## Requirements

Python 3 with `pandas` (and `pyyaml` only if you use a YAML config).

## Inputs

**Guides CSV** (`-i`): two columns, `oligo_name,sequence`, with no header by default (add `--header` if your CSV has one).

```
USP7_g1,GCTAGCTAGGATCCGATCGA
Control_g1,GACCGGAACGATCTCGCGTA
```

**Vector config** (`-c`): JSON (or `.yaml`/`.yml`) with the flanking sequences.
`crop_vector.json` holds the default CROP-seq sequences:

```json
{
  "U6_seq":   "GAGGGCCTATTTCCC...GGAAAGGACGAAACACC",
  "Rest_seq": "GTTTTAGAGCTAGAAATAGC...GTGACTCTGGT"
}
```

Whitespace and line breaks inside sequences are stripped, so in YAML you can wrap long sequences.

## Usage

```bash
python prep_crop_guide_fa_gtf.py \
    -i annotation.csv \
    -c crop_vector.json \
    -o ref/oligo_pool_plasmid
```

Outputs:

| File | Content |
|---|---|
| `ref/oligo_pool_plasmid.fa` | one contig per guide (`<oligo>_chrom`) |
| `ref/oligo_pool_plasmid.gtf` | gene / transcript / exon per guide (`<oligo>_gene`), for building the reference |
| `ref/oligo_pool_plasmid_structure.gtf` | `gene`, `U6`, `gRNA`, `Rest` features with coordinates, for IGV/visualisation |

Then, for example, append the guides to a genome reference:

```bash
cat genome.fa ref/oligo_pool_plasmid.fa > genome_guides.fa
cat genes.gtf ref/oligo_pool_plasmid.gtf > genes_guides.gtf
cellranger mkref --genome=GRCh38_guides --fasta=genome_guides.fa --genes=genes_guides.gtf
```

Run `python prep_crop_guide_fa_gtf.py -h` to see all options.

# autoprimer

Command-line tool that designs intron-flanking qPCR primers for human genes with Primer3 and checks
them for off-target products on the transcriptome and the genome. Input is one or more genes; output is a
tab-separated table with the best pairs per gene. It can also check primer pairs you already have.

## Requirements

- Python 3.8+ and the packages in `requirements.txt`: `pip install -r requirements.txt`
- gcc with OpenMP (`scan.c` is compiled automatically on first run)
- Internet access. The first run downloads about 1.2 GB into `data/` (Ensembl annotation and transcript
  sequences, hg38 from UCSC); every run also queries the Ensembl and UCSC web APIs.
- About 1 GB RAM (12 genes took 0.4 GB; more genes need more)

## Usage

```
python autoprimer.py HPRT1 TBP GAPDH
```

This writes `primers.tsv`. Main options: `--top` (pairs per gene, default 3), `--min-intron` (default
1000 bp), `--skip-genome`, `--release`, `--out`; see `--help` for the rest. With the files already
downloaded, six genes took about 3 minutes on 4 cores.

Genes can be given as symbols, Ensembl gene IDs (`ENSG...`) or Ensembl transcript IDs (`ENST...`), in any case
and without version number. With a transcript ID, the primers are designed on that transcript, which must be
protein-coding. Names that lead to the same transcript give one result; different transcripts of a gene
give one each, told apart by the column `transcript`. `--genes-file FILE` reads the names from a file, one per
line; blank lines and lines starting with `#` are ignored.

```
python autoprimer.py --check pairs.csv
```

This checks existing pairs instead of designing new ones. The file has the columns gene, forward and reverse,
separated by tabs, commas or semicolons; a header line is optional, and with the header names `gene`, `forward`
and `reverse` the columns can be in any order, as in `primers.tsv`. Both primers are written 5' to 3' and must
have 15-31 nt. All pairs are reported, in the order of the file.

`examples/primers.tsv` is the output of the command above with `--top 2`. Its GAPDH pair is marked
`specific = no` because a processed pseudogene (GAPDHP1) matches both primers perfectly.

## How it works

1. Reference transcript per gene: the one requested, else MANE Select, else Ensembl canonical; it must be
   protein-coding.
2. For each pair of neighbouring exons with an intron of at least `--min-intron` between them, Primer3
   places one primer in each exon: 18-24 nt, Tm 58.5-61.5 °C, GC 40-60 %, product 70-150 bp, common SNPs
   (dbSnp155Common) excluded. Slightly relaxed limits are used only if a gene gets no pair (column `settings`).
3. Transcriptome check (Ensembl cDNA and ncRNA): a pair fails if it can give a product of up to
   1000 bp on another gene's transcript with fewer than 8 mismatches, counting both primers together.
   It also fails if it can give a second product on the target's own transcripts with fewer than 5;
   different sizes from alternative splicing between the two primer sites do not count.
   Transcripts with the target's own symbol on alt and fix contigs (copies of the gene) are ignored.
   The ungapped search allows up to 4 mismatches per primer, or more if the other primer has at most 2.
4. Genome check, for the best 8 pairs per gene: a pair fails if it can give a product of up to 5000 bp
   other than the designed one with fewer than 5 mismatches, counted the same way. The search omits alt
   and fix contigs.
5. Pairs are ranked by `specific` in the order below, then by the number of protein-coding isoforms they
   match perfectly (`coding_isoforms`), then by Primer3 penalty.

With `--check`, steps 3 and 4 are applied to all pairs. The intended product is the smallest one that both primers
match perfectly on the reference transcript or, if there is none, on another protein-coding isoform; it takes
the place of the designed one. Further products from other sites in the same gene count as unwanted.

Values of `specific`:

- `yes`: both checks pass.
- `transcripts only`: the transcriptome check passes; the genome was not searched (`--skip-genome`).
- `same locus`: the only failures are transcripts of an overlapping gene, such as a read-through or an antisense
  transcript, that contain the designed product at the same genomic position. The primers also measure these transcripts.
- `no`: a check fails.
- `skipped: ...`: no primers for this gene, with the reason.
- `no product: ...` (`--check` only): the primers have no perfect product on any protein-coding isoform, with
  the reason, such as swapped primers or a primer that does not match. No off-target search is done.
- `not checked: ...` (`--check` only): a primer is missing, too short, too long or has letters other than A, C, G and T.

Other columns: `transcript` is the one that `product_bp`, `exons` and `intron_bp` refer to;
`gdna_product_bp` is the product size from genomic DNA, introns included;
`isoform_products_bp` lists all perfect product sizes on the coding isoforms; `offtarget_*` give the
unwanted product with the fewest mismatches, which can be on the target gene itself (for `same locus`,
the overlapping gene); `amplicon` marks exon junctions with `|`.

With `--check`, `rank`, `settings` and `primer3_penalty` are empty. `exons` is a single number if both primers are in the
same exon; `intron_bp` is then 0. `3/4-5` means that the forward primer spans the junction of exons 3 and 4.
`intron_bp` is the sum of all introns within the product. A primer that spans a junction has no intact site
in the genome, so `gdna_product_bp` is empty, and a genomic product at the gene itself counts as unwanted if it has fewer
than 5 mismatches.

## Limits

- Human GRCh38, protein-coding genes only. A gene is skipped if it has no suitable pair or no protein-coding
  reference transcript, or if its name is unknown or shared by several Ensembl genes; in the last case, use
  one of the gene IDs given as the reason. For pseudoautosomal genes the X copy is used, and the Y copy is not
  an off-target.
- Only neighbouring exons of the reference transcript. Only common SNPs are masked; `--check` does not look for SNPs.

## Licence

MIT, see `LICENSE`.

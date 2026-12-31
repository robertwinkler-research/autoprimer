# autoprimer

Command-line tool that designs intron-flanking qPCR primers for human genes with Primer3 and checks
them for off-target products on the transcriptome and the genome. Input is one or more gene symbols;
output is a tab-separated table with the best pairs per gene.

## Requirements

- Python 3.8+ and the packages in `requirements.txt`: `pip install -r requirements.txt`
- gcc with OpenMP (`scan.c` is compiled automatically on first run)
- Internet access. The first run downloads about 1.2 GB into `data/` (Ensembl annotation and transcript
  sequences, hg38 from UCSC); every run also queries the Ensembl and UCSC web APIs.
- About 5 GB RAM, because the genome search holds the genome in memory

## Usage

```
python autoprimer.py HPRT1 TBP GAPDH
```

This writes `primers.tsv`. Main options: `--top` (pairs per gene, default 3), `--min-intron` (default
1000 bp), `--skip-genome`, `--release`, `--out`; see `--help` for the rest. With the files already
downloaded, six genes took about 3 minutes on 4 cores.

`examples/primers.tsv` is the output of the command above with `--top 2`. Its GAPDH pair is marked
`specific = no` because a processed pseudogene (GAPDHP1) matches both primers perfectly.

## How it works

1. Reference transcript per gene: MANE Select, else Ensembl canonical; it must be protein-coding.
2. For each pair of neighbouring exons with an intron of at least `--min-intron` between them, Primer3
   places one primer in each exon: 18-24 nt, Tm 58.5-61.5 °C, GC 40-60 %, product 70-150 bp, common SNPs
   (dbSnp155Common) excluded. Slightly relaxed limits are used only if a gene gets no pair (column `settings`).
3. Transcriptome check (Ensembl cDNA and ncRNA): a pair fails if it can give a product of up to
   1000 bp on another gene's transcript with fewer than 8 mismatches, counting both primers together.
   The search allows up to 4 mismatches per primer, or more if the other primer has at most 2.
4. Genome check, for the best 8 pairs per gene: a pair fails if it can give a product of up to 5000 bp
   outside the intended locus with fewer than 5 mismatches, counted the same way.
5. `specific` is `yes` if both checks pass. Specific pairs rank first, then those matching more protein-coding
   isoforms perfectly (`coding_isoforms`), then those with lower Primer3 penalty.

Other columns: `gdna_product_bp` is the product size from genomic DNA, intron included; `offtarget_*`
give the off-target product with the fewest mismatches; `amplicon` marks the exon junction with `|`.

## Limits

- Human GRCh38, protein-coding genes only. A gene is left out with a warning if it has no
  suitable pair, is not protein-coding, or its symbol is unknown or shared by several Ensembl genes.
- Off-targets are judged by mismatch count, not thermodynamics; sites with indels can be missed.
  Alt and fix contigs are not searched.
- Only neighbouring exons of the reference transcript; only common SNPs are avoided.
- Designs are in silico. Check each pair at the bench: standard curve, melt curve, no-RT control.

## Licence

MIT, see `LICENSE`.

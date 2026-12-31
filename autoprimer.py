#!/usr/bin/env python3
"""Design intron-flanking qPCR primers for human genes and check their specificity.

Usage: python autoprimer.py GENE [GENE ...] [options]
"""
import argparse, collections, csv, gzip, json, os, re, shutil, subprocess, sys, time
import urllib.error, urllib.request

import numpy as np
import primer3

HERE = os.path.dirname(os.path.abspath(__file__))
ENSEMBL = 'https://rest.ensembl.org'
UCSC = 'https://api.genome.ucsc.edu'
TWOBIT = 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit'

MAX_MM = 4             # mismatches per primer in the exhaustive search
MAX_TX_PRODUCT = 1000  # longest off-target product considered on cDNA
MAX_GEN_PRODUCT = 5000 # longest off-target product considered on genomic DNA
MIN_TX_MM = 8          # total mismatches (both primers) needed on other transcripts
MIN_GEN_MM = 5         # the same for genomic DNA
# Primary assembly in a FASTA header: chromosomes and unplaced scaffolds (GL000009.2), not alt and fix
# contigs (HSCHR17_1_CTG5, HG2290_PATCH, in older releases CHR_HSCHR17_1_CTG5).
PRIMARY = re.compile(r':GRCh38:(\d+|X|Y|MT|[A-Z]{2}\d+\.\d+):')

SETTINGS = dict(
    PRIMER_OPT_SIZE=20, PRIMER_MIN_SIZE=18, PRIMER_MAX_SIZE=24,
    PRIMER_OPT_TM=60.0, PRIMER_MIN_TM=58.5, PRIMER_MAX_TM=61.5, PRIMER_PAIR_MAX_DIFF_TM=1.0,
    PRIMER_MIN_GC=40.0, PRIMER_MAX_GC=60.0, PRIMER_OPT_GC_PERCENT=50.0,
    PRIMER_MAX_POLY_X=3, PRIMER_MAX_END_GC=3,
    PRIMER_PRODUCT_SIZE_RANGE=[[70, 150]], PRIMER_PRODUCT_OPT_SIZE=100,
    PRIMER_PAIR_WT_PRODUCT_SIZE_LT=0.01, PRIMER_PAIR_WT_PRODUCT_SIZE_GT=0.01,
    PRIMER_SALT_MONOVALENT=50.0, PRIMER_SALT_DIVALENT=3.0, PRIMER_DNTP_CONC=0.8, PRIMER_DNA_CONC=50.0,
    PRIMER_TM_FORMULA=1, PRIMER_SALT_CORRECTIONS=1, PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT=1,
    PRIMER_MAX_SELF_ANY_TH=35.0, PRIMER_MAX_SELF_END_TH=25.0, PRIMER_MAX_HAIRPIN_TH=35.0,
    PRIMER_PAIR_MAX_COMPL_ANY_TH=35.0, PRIMER_PAIR_MAX_COMPL_END_TH=25.0,
    PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE=4)
# Used only for a gene that has no pair under SETTINGS.
RELAXED = dict(
    SETTINGS, PRIMER_MIN_TM=58.0, PRIMER_MAX_TM=62.5, PRIMER_PAIR_MAX_DIFF_TM=2.0,
    PRIMER_MIN_GC=38.0, PRIMER_MAX_GC=65.0, PRIMER_PRODUCT_SIZE_RANGE=[[70, 180]],
    PRIMER_MAX_SELF_ANY_TH=40.0, PRIMER_PAIR_MAX_COMPL_ANY_TH=40.0, PRIMER_MAX_HAIRPIN_TH=40.0)

COLUMNS = ['gene', 'rank', 'specific', 'forward', 'reverse', 'product_bp', 'exons', 'intron_bp', 'gdna_product_bp',
           'tm_f', 'tm_r', 'gc_f', 'gc_r', 'transcript', 'coding_isoforms', 'isoform_products_bp',
           'offtarget_transcript', 'offtarget_genome', 'settings', 'primer3_penalty', 'amplicon']


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def revcomp(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


# ---------------------------------------------------------------- downloads
def get_json(url):
    req = urllib.request.Request(url, headers={'Accept': 'application/json'})
    for i in range(5):
        try:
            with urllib.request.urlopen(req, timeout=90) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code not in (429, 500, 502, 503, 504) or i == 4:
                raise
        except (urllib.error.URLError, TimeoutError):
            if i == 4:
                raise
        log('retrying', url)
        time.sleep(3 * (i + 1))


def download(url, path):
    if os.path.exists(path):
        return path
    log('downloading', url)
    with urllib.request.urlopen(url, timeout=120) as r, open(path + '.part', 'wb') as f:
        shutil.copyfileobj(r, f, 1 << 20)
        size = r.headers.get('Content-Length')
        if size and f.tell() != int(size):
            sys.exit(f'incomplete download: {url}')
    os.replace(path + '.part', path)
    return path


def load_genes(symbols, gtf):
    """Gene models from the Ensembl GTF, plus common SNPs from UCSC. Unusable symbols are left out with a warning."""
    genes, shared, usable = {}, set(), {}
    attr = lambda k, t: (re.search(rf'{k} "([^"]+)"', t) or [None, None])[1]
    names = re.compile('gene_name "(' + '|'.join(map(re.escape, symbols)) + ')"')
    with gzip.open(gtf, 'rt') as f:
        for line in f:
            if line[0] == '#' or not names.search(line):
                continue
            chrom, _, kind, start, end, _, strand, _, text = line.rstrip('\n').split('\t')
            if kind not in ('gene', 'transcript', 'exon') or not re.fullmatch(r'\d+|X|Y|MT', chrom):
                continue
            s, start, end = attr('gene_name', text), int(start), int(end)
            if kind == 'gene':
                if s in genes:
                    shared.add(s)
                    continue
                genes[s] = dict(symbol=s, id=attr('gene_id', text), chrom='chr' + chrom.replace('MT', 'M'), start=start,
                                end=end, strand=1 if strand == '+' else -1, transcripts={}, seqs={})
                continue
            t = f"{attr('transcript_id', text)}.{attr('transcript_version', text)}"
            if kind == 'transcript':
                genes[s]['transcripts'][t] = dict(id=t, coding=attr('transcript_biotype', text) == 'protein_coding', exons=[],
                                                  mane='tag "MANE_Select"' in text, canonical='tag "Ensembl_canonical"' in text)
            else:
                genes[s]['transcripts'][t]['exons'].append((start, end))
    for s in symbols:
        if s not in genes or s in shared:
            reason = 'more than one Ensembl gene has this symbol' if s in shared else 'symbol not found in Ensembl'
            log(f'WARNING: {s}: {reason}, not in the output')
            continue
        g = genes[s]
        ts = g['transcripts'].values()
        g['ref'] = next((t for t in ts if t['mane']), None) or next((t for t in ts if t['canonical']), None)
        g['coding'] = [t['id'] for t in ts if t['coding']]
        if not g['ref'] or not g['ref']['coding']:
            log(f'WARNING: {s}: no protein-coding reference transcript, not in the output')
            continue
        snp = get_json(f"{UCSC}/getData/track?genome=hg38;track=dbSnp155Common;chrom={g['chrom']};start={g['start'] - 1};end={g['end']}")
        if 'maxItemsLimit' in snp:
            sys.exit(f'{s}: SNP download was truncated by UCSC')
        g['snps'] = [(x['chromStart'], x['chromEnd']) for x in snp['dbSnp155Common']]
        usable[s] = g
    return usable


# ---------------------------------------------------------------- design
def design(gene, settings, label, min_intron, per_junction):
    """Primer3 on every pair of neighbouring exons, one primer in each."""
    fwd, seq = gene['strand'] > 0, gene['seqs'][gene['ref']['id']]
    exons = sorted(gene['ref']['exons'], reverse=not fwd)
    pos = [p for a, b in exons for p in (range(a, b + 1) if fwd else range(b, a - 1, -1))]
    if len(pos) != len(seq):
        sys.exit(f"{gene['symbol']}: exon and cDNA lengths differ")
    index = {p: i for i, p in enumerate(pos)}
    masked = sorted({index[p] for a, b in gene['snps'] for p in range(a + 1, max(b, a + 1) + 1) if p in index})
    offset = [0]
    for a, b in exons:
        offset.append(offset[-1] + b - a + 1)
    longest = settings['PRIMER_PRODUCT_SIZE_RANGE'][0][1]
    out = []
    for i in range(len(exons) - 1):
        (a, b), (c, d) = exons[i], exons[i + 1]
        intron = c - b - 1 if fwd else a - d - 1
        lo, mid, hi = max(offset[i], offset[i + 1] - longest), offset[i + 1], min(offset[i + 2], offset[i + 1] + longest)
        if intron < min_intron or min(mid - lo, hi - mid) < settings['PRIMER_MIN_SIZE']:
            continue
        r = primer3.bindings.design_primers(
            dict(SEQUENCE_ID=gene['symbol'], SEQUENCE_TEMPLATE=seq,
                 SEQUENCE_PRIMER_PAIR_OK_REGION_LIST=[[lo, mid - lo, mid, hi - mid]],
                 SEQUENCE_EXCLUDED_REGION=[[x, 1] for x in masked if lo <= x < hi]),
            dict(settings, PRIMER_NUM_RETURN=per_junction))
        for k in range(r['PRIMER_PAIR_NUM_RETURNED']):
            s, e = r[f'PRIMER_LEFT_{k}'][0], r[f'PRIMER_RIGHT_{k}'][0]
            out.append(dict(
                gene=gene['symbol'], forward=r[f'PRIMER_LEFT_{k}_SEQUENCE'], reverse=r[f'PRIMER_RIGHT_{k}_SEQUENCE'],
                product_bp=e - s + 1, exons=f'{i + 1}-{i + 2}', intron_bp=intron, gdna_product_bp=abs(pos[e] - pos[s]) + 1,
                tm_f=round(r[f'PRIMER_LEFT_{k}_TM'], 1), tm_r=round(r[f'PRIMER_RIGHT_{k}_TM'], 1),
                gc_f=round(r[f'PRIMER_LEFT_{k}_GC_PERCENT']), gc_r=round(r[f'PRIMER_RIGHT_{k}_GC_PERCENT']),
                transcript=gene['ref']['id'],
                settings=label, primer3_penalty=round(r[f'PRIMER_PAIR_{k}_PENALTY'], 2),
                amplicon=seq[s:mid] + '|' + seq[mid:e + 1]))
    return out


def isoform_products(gene, pair):
    """Product sizes on the coding isoforms that both primers match perfectly."""
    out = []
    for t in gene['coding']:
        s, e = gene['seqs'][t].find(pair['forward']), gene['seqs'][t].find(revcomp(pair['reverse']))
        if 0 <= s < e:
            out.append(e + len(pair['reverse']) - s)
    return out


# ---------------------------------------------------------------- specificity
def scan(chunks, primers, work, name):
    """Run scan.c on FASTA chunks. Returns hits[primer, strand][sequence] = [(start, mismatches)]."""
    binary = os.path.join(HERE, 'scan')
    source = os.path.join(HERE, 'scan.c')
    if not os.path.exists(binary) or os.path.getmtime(binary) < os.path.getmtime(source):
        subprocess.run([os.environ.get('CC', 'gcc'), '-O3', '-march=native', '-fopenmp', source, '-o', binary], check=True)
    plist, out = os.path.join(work, f'{name}_primers.txt'), os.path.join(work, f'{name}_hits.tsv')
    with open(plist, 'w') as f:
        f.write('\n'.join(sorted(primers)) + '\n')
    log(f'searching {name}: {len(primers)} primers')
    with open(out, 'wb') as f:
        p = subprocess.Popen([binary, str(MAX_MM), plist], stdin=subprocess.PIPE, stdout=f)
        for c in chunks:
            p.stdin.write(c)
        p.stdin.close()
        if p.wait():
            sys.exit('scan failed')
    hits = collections.defaultdict(lambda: collections.defaultdict(list))
    with open(out) as f:
        for line in f:
            primer, strand, seq, start, mm = line.split('\t')[:5]
            hits[primer, strand][sys.intern(seq)].append((int(start), int(mm)))
    return hits


def products(hits, f, r, longest):
    """All products from any combination of the two primers: (sequence, start, size, mm1, mm2)."""
    out = []
    for a in (f, r):
        for b in (f, r):
            for seq, sites in hits[a, '+'].items():
                for e, m2 in hits[b, '-'].get(seq, ()):
                    for s, m1 in sites:
                        size = e + len(b) - s
                        if max(len(a), len(b)) <= size <= longest:
                            out.append((seq, s, size, m1, m2))
    return out


def fasta_chunks(paths):
    for p in paths:
        with gzip.open(p, 'rb') as f:
            while c := f.read(1 << 22):
                yield c


def twobit_chunks(path, step=1 << 22):
    """hg38.2bit as FASTA, without alt and fix contigs."""
    table = np.array([''.join('TCAG'[i >> s & 3] for s in (6, 4, 2, 0)) for i in range(256)], 'S4')
    with open(path, 'rb') as f:
        u32 = lambda n: np.frombuffer(f.read(4 * n), '<u4').tolist()
        magic, _, count, _ = u32(4)
        if magic != 0x1A412743:
            sys.exit(f'{path} is not a 2bit file')
        index = [(f.read(f.read(1)[0]).decode(), u32(1)[0]) for _ in range(count)]
        for name, o in index:
            if name.endswith(('_alt', '_fix')):
                continue
            f.seek(o)
            size, n = u32(2)
            blocks = list(zip(u32(n), u32(n)))
            f.seek(8 * u32(1)[0] + 4, 1)
            yield b'>' + name.encode() + b'\n'
            for start in range(0, size, step):
                s = table[np.frombuffer(f.read(step // 4), np.uint8)].view(np.uint8)[:size - start]
                for a, length in blocks:
                    s[max(a - start, 0):max(a + length - start, 0)] = ord('N')
                yield s.tobytes()
            yield b'\n'


def transcript_names(paths, wanted):
    """(gene ID, gene symbol) of the wanted transcripts, without those on alt and fix contigs."""
    names = {}
    for p in paths:
        with gzip.open(p, 'rt') as f:
            for line in f:
                if line[0] == '>' and line[1:].split()[0] in wanted and PRIMARY.search(line):
                    sym = re.search(r'gene_symbol:(\S+)', line)
                    gid = re.search(r' gene:([^\s.]+)', line).group(1)
                    names[line[1:].split()[0]] = (gid, sym.group(1) if sym else gid)
    return names


def read_transcripts(paths, wanted):
    """Sequences of the wanted transcripts, keyed by versioned ID."""
    seqs, cur = {}, None
    for p in paths:
        with gzip.open(p, 'rt') as f:
            for line in f:
                if line[0] == '>':
                    cur = line[1:].split()[0]
                    if cur in wanted:
                        seqs[cur] = []
                elif cur in seqs:
                    seqs[cur].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}


def best_partner(seq, start, length, strand, partner):
    """Fewest mismatches of the partner primer facing a site of the given length, within MAX_TX_PRODUCT. Returns (mm, start)."""
    n = len(partner)
    lo, hi = (start, start + MAX_TX_PRODUCT) if strand == '+' else (max(0, start + length - MAX_TX_PRODUCT), start + length)
    s = np.frombuffer(seq[lo:hi].encode(), np.uint8)
    if len(s) < n:
        return 99, 0
    q = np.frombuffer((revcomp(partner) if strand == '+' else partner).encode(), np.uint8)
    mm = (np.lib.stride_tricks.sliding_window_view(s, n) != q).sum(1)
    return int(mm.min()), lo + int(mm.argmin())


def check_transcripts(pairs, genes, paths, work):
    """Worst (fewest-mismatch) product on a transcript of another gene."""
    hits = scan(fasta_chunks(paths), {p[k] for p in pairs for k in ('forward', 'reverse')}, work, 'transcriptome')
    names = transcript_names(paths, {t for h in hits.values() for t in h})
    other = lambda p, t: t in names and names[t][0] != genes[p['gene']]['id']
    # A relative can fit one primer almost perfectly while the other site exceeds MAX_MM,
    # so for sites with 0-2 mismatches the best partner site is looked up directly.
    good = {q: [(t, st, s - 1, mm) for st in '+-' for t, h in hits[q, st].items() for s, mm in h if mm <= 2]
            for p in pairs for q in (p['forward'], p['reverse'])}
    seqs = read_transcripts(paths, {t for p in pairs for q in (p['forward'], p['reverse']) for t, *_ in good[q] if other(p, t)})
    for p in pairs:
        f, r = p['forward'], p['reverse']
        found = [(m1 + m2, names[t][1], size) for t, _, size, m1, m2 in products(hits, f, r, MAX_TX_PRODUCT) if other(p, t)]
        for q, partner in ((f, r), (r, f)):
            for t, strand, s, mm in good[q]:
                if other(p, t):
                    m2, e = best_partner(seqs[t], s, len(q), strand, partner)
                    size = e + len(partner) - s if strand == '+' else s + len(q) - e
                    if size >= len(f) + len(r):
                        found.append((mm + m2, names[t][1], size))
        p['tx'] = min(found, default=None)


def check_genome(pairs, genes, path, work):
    """Worst product on genomic DNA outside the intended locus."""
    hits = scan(twobit_chunks(path), {p[k] for p in pairs for k in ('forward', 'reverse')}, work, 'genome')
    for p in pairs:
        g, found = genes[p['gene']], []
        for c, s, size, m1, m2 in products(hits, p['forward'], p['reverse'], MAX_GEN_PRODUCT):
            if not (m1 == m2 == 0 and c == g['chrom'] and g['start'] <= s <= g['end']):
                found.append((m1 + m2, f'{c}:{s}', size))
        p['gen'] = min(found, default=None)


def sort_key(p):
    return (not p['ok'], -len(p['iso']), p['primer3_penalty'])


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('genes', nargs='+', help='human gene symbols')
    ap.add_argument('--min-intron', type=int, default=1000, help='shortest intron between the primers in bp (default 1000)')
    ap.add_argument('--top', type=int, default=3, help='pairs reported per gene (default 3)')
    ap.add_argument('--per-junction', type=int, default=6, help='Primer3 pairs per exon junction (default 6)')
    ap.add_argument('--shortlist', type=int, default=8, help='pairs per gene checked against the genome (default 8)')
    ap.add_argument('--skip-genome', action='store_true', help='skip the genome search')
    ap.add_argument('--release', type=int, help='Ensembl release (default: latest)')
    ap.add_argument('--data', default='data', help='folder for downloaded sequences (default data)')
    ap.add_argument('--work', default='work', help='folder for intermediate files (default work)')
    ap.add_argument('--out', default='primers.tsv', help='output table (default primers.tsv)')
    a = ap.parse_args()
    os.makedirs(a.data, exist_ok=True)
    os.makedirs(a.work, exist_ok=True)

    release = a.release or max(get_json(f'{ENSEMBL}/info/data')['releases'])
    log('Ensembl release', release)
    base = f'https://ftp.ensembl.org/pub/release-{release}'
    local = lambda n: os.path.join(a.data, f'ensembl{release}.{n}.gz')
    gtf = download(f'{base}/gtf/homo_sapiens/Homo_sapiens.GRCh38.{release}.gtf.gz', local('gtf'))
    cdna = [download(f'{base}/fasta/homo_sapiens/{d}/Homo_sapiens.GRCh38.{n}.fa.gz', local(f'{n}.fa'))
            for d, n in (('cdna', 'cdna.all'), ('ncrna', 'ncrna'))]

    log('reading gene models')
    genes, pairs = load_genes(list(dict.fromkeys(a.genes)), gtf), []
    if not genes:
        sys.exit('no usable genes')
    owner = {t: g for g in genes.values() for t in g['coding']}
    for t, seq in read_transcripts(cdna[:1], owner).items():
        owner[t]['seqs'][t] = seq
    for s, g in genes.items():
        missing = set(g['coding']) - set(g['seqs'])
        if missing:
            sys.exit(f"{s}: not in the Ensembl cDNA file: {', '.join(sorted(missing))}")
        new = design(genes[s], SETTINGS, 'standard', a.min_intron, a.per_junction) \
            or design(genes[s], RELAXED, 'relaxed', a.min_intron, a.per_junction)
        log(f'{s}: {len(new)} candidate pairs' if new else f'WARNING: {s}: no suitable primer pair, not in the output')
        pairs += new
    if not pairs:
        sys.exit('no candidate pairs')
    for p in pairs:
        p['iso'] = isoform_products(genes[p['gene']], p)

    check_transcripts(pairs, genes, cdna, a.work)
    for p in pairs:
        p['ok'] = p['tx'] is None or p['tx'][0] >= MIN_TX_MM
        p['gen'] = None
    pairs.sort(key=sort_key)
    pairs = [p for s in genes for p in [q for q in pairs if q['gene'] == s][:a.shortlist]]
    if not a.skip_genome:
        check_genome(pairs, genes, download(TWOBIT, os.path.join(a.data, 'hg38.2bit')), a.work)
        for p in pairs:
            p['ok'] = p['ok'] and (p['gen'] is None or p['gen'][0] >= MIN_GEN_MM)
        pairs.sort(key=sort_key)

    show = lambda x: f'{x[1]} ({x[0]} mismatches, {x[2]} bp)' if x else 'none found'
    with open(a.out, 'w', newline='') as f:
        w = csv.DictWriter(f, COLUMNS, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        for s in genes:
            for n, p in enumerate([q for q in pairs if q['gene'] == s][:a.top], 1):
                w.writerow(dict(p, rank=n, specific='yes' if p['ok'] else 'no',
                                coding_isoforms=f"{len(p['iso'])}/{len(genes[s]['coding'])}",
                                isoform_products_bp=','.join(map(str, sorted(set(p['iso'])))),
                                offtarget_transcript=show(p['tx']),
                                offtarget_genome='not checked' if a.skip_genome else show(p['gen'])))
    log('wrote', a.out)


if __name__ == '__main__':
    main()

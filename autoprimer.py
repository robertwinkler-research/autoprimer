#!/usr/bin/env python3
"""Design intron-flanking qPCR primers for human genes and check their specificity.

Usage: python autoprimer.py GENE [GENE ...] [options]
       python autoprimer.py --check PAIRS [options]
"""
import argparse, bisect, collections, csv, gzip, itertools, json, os, re, shutil, subprocess, sys, tempfile, time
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
MIN_LEN, MAX_LEN = 15, 31  # primer lengths accepted by --check: shorter ones have too many hits, scan.c takes at most 31 nt
VERDICTS = ['yes', 'same locus', 'no']
# Pseudoautosomal regions of GRCh38: start and end on chrX, and what to add for the position on chrY.
PAR = [(10001, 2781479, 0), (155701383, 156030895, -98813480)]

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


# ---------------------------------------------------------------- input files
def read_lines(path):
    """Lines of an input file without blank lines and comments."""
    try:
        with open(path, encoding='utf-8-sig', errors='replace') as f:
            return [x.rstrip('\n') for x in f if x.strip() and x.strip()[0] != '#']
    except OSError as e:
        sys.exit(f'cannot read {path}: {e.strerror}')


def read_pairs(path):
    """(gene, forward, reverse) from a table with or without a header line."""
    rows = [[x.strip(' "') for x in re.split('[\t,;]', line)] + ['', ''] for line in read_lines(path)]
    clean = lambda s: re.sub(r'\s', '', s).strip("53'\u2019\u2032\u00b4`-\u2013").upper()
    head, cols = [x.lower() for x in rows[0]] if rows else [], (0, 1, 2)
    if {'gene', 'forward', 'reverse'} <= set(head):  # in any order, such as the output of this script
        cols, rows = [head.index(k) for k in ('gene', 'forward', 'reverse')], rows[1:]
    elif rows and not any(re.fullmatch('[ACGTURYSWKMBDHVN]*', clean(x)) for x in rows[0][1:3]):
        rows = rows[1:]
    rows = [[r[c] if c < len(r) else '' for c in cols] for r in rows]
    return [(g, clean(f), clean(r)) for g, f, r in rows]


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


def skip(gene, reason):
    gene['skipped'] = reason
    log(f"WARNING: {gene['symbol']}: {reason}, skipped")


def load_genes(names, gtf):
    """Gene models from the Ensembl GTF for gene symbols, gene IDs or transcript IDs, keyed by upper-case name.
    Names with the same reference transcript share one entry. Unusable genes are marked as skipped."""
    wanted, found, genes, made = {n.upper() for n in names}, {}, {}, {}
    attr = lambda k, t: (re.search(rf'{k} "([^"]+)"', t) or [None, None])[1]
    with gzip.open(gtf, 'rt') as f:
        for i, lines in itertools.groupby((x for x in f if x[0] != '#'), lambda x: x.split('"', 2)[1]):
            lines = list(lines)
            s = attr('gene_name', lines[0]) or i
            known = {i, s.upper()} | {attr('transcript_id', x) for x in lines if '\ttranscript\t' in x}
            if not known & wanted:
                continue
            for line in lines:
                chrom, _, kind, start, end, _, strand, _, text = line.rstrip('\n').split('\t')
                if kind not in ('gene', 'transcript', 'exon') or not re.fullmatch(r'\d+|X|Y|MT', chrom):
                    continue
                start, end = int(start), int(end)
                if kind == 'gene':
                    found[i] = dict(symbol=s, id=i, names=known, chrom='chr' + chrom, start=start,
                                    end=end, strand=1 if strand == '+' else -1, transcripts={}, seqs={})
                    continue
                t = f"{attr('transcript_id', text)}.{attr('transcript_version', text)}"
                if kind == 'transcript':
                    found[i]['transcripts'][t] = dict(id=t, coding=attr('transcript_biotype', text) == 'protein_coding', exons=[],
                                                      mane='tag "MANE_Select"' in text, canonical='tag "Ensembl_canonical"' in text)
                else:
                    found[i]['transcripts'][t]['exons'].append((start, end))
    for n in names:
        if n.upper() in genes:
            continue
        same = [g for g in found.values() if n.upper() in g['names']]
        # A pseudoautosomal gene is annotated on both sex chromosomes: use the X copy.
        same = [g for g in same if g['chrom'] == 'chrX' and 'chrY' in copies('chrX', g['start'], g['end'])] or same
        if len(same) != 1:
            g = genes[n.upper()] = dict(symbol=same[0]['symbol'] if same else n)
            skip(g, f"several Ensembl genes have this symbol, use an ID ({', '.join(g['id'] for g in same)})" if same
                 else 'not found in Ensembl')
            continue
        ts = same[0]['transcripts'].values()
        chosen = [t for t in ts if t['id'].split('.')[0] == n.upper()]
        ref = next((t for k in ('mane', 'canonical') for t in ts if t[k]), None) if not chosen else chosen[0]
        key = same[0]['id'], ref and ref['id']
        if key not in made:
            made[key] = dict(same[0], ref=ref, coding=[t['id'] for t in ts if t['coding']])
            if not ref or not ref['coding']:
                skip(made[key], f"{ref['id']} is not protein-coding" if chosen else 'no protein-coding reference transcript')
        genes[n.upper()] = made[key]
    return genes


def common_snps(gene):
    """Common SNPs in a gene from UCSC."""
    snp = get_json(f"{UCSC}/getData/track?genome=hg38;track=dbSnp155Common;chrom={gene['chrom']};start={gene['start'] - 1};end={gene['end']}")
    if 'maxItemsLimit' in snp:
        sys.exit(f"{gene['symbol']}: SNP download was truncated by UCSC")
    return [(x['chromStart'], x['chromEnd']) for x in snp['dbSnp155Common']]


# ---------------------------------------------------------------- design
def copies(chrom, start, end):
    """Chromosomes that carry a region, with the offset of its position: two if it is pseudoautosomal."""
    at = {chrom: 0}
    if chrom == 'chrMT':
        at['chrM'] = 0  # its name in hg38
    for a, b, d in PAR:
        if chrom == 'chrX' and a <= start and end <= b:
            at['chrY'] = d
        if chrom == 'chrY' and a + d <= start and end <= b + d:
            at['chrX'] = -d
    return at


def layout(gene, t):
    """Genomic position of every base of a transcript, and the index of the first base of each exon plus the total length."""
    pos, offset = [], [0]
    for a, b in sorted(gene['transcripts'][t]['exons'], reverse=gene['strand'] < 0):
        pos += range(a, b + 1)[::gene['strand']]
        offset.append(len(pos))
    if len(pos) != len(gene['seqs'][t]):
        sys.exit(f"{gene['symbol']}: exon and cDNA lengths differ")
    return pos, offset


def oligo(forward, reverse):
    """Tm under the conditions in SETTINGS and GC content of both primers."""
    k = dict(mv_conc=SETTINGS['PRIMER_SALT_MONOVALENT'], dv_conc=SETTINGS['PRIMER_SALT_DIVALENT'],
             dntp_conc=SETTINGS['PRIMER_DNTP_CONC'], dna_conc=SETTINGS['PRIMER_DNA_CONC'],
             tm_method='santalucia', salt_corrections_method='santalucia')
    tm = [round(primer3.bindings.calc_tm(q, **k), 1) for q in (forward, reverse)]
    gc = [round(100 * sum(q.count(x) for x in 'GC') / len(q)) for q in (forward, reverse)]
    return dict(forward=forward, reverse=reverse, tm_f=tm[0], tm_r=tm[1], gc_f=gc[0], gc_r=gc[1])


def describe(gene, t, pos, offset, start, end, forward, reverse):
    """A pair with its product at start:end of transcript t."""
    seq, sites = gene['seqs'][t], (pos[start:start + len(forward)], pos[end - len(reverse):end])
    exon = lambda i: bisect.bisect(offset, i)
    f, r = ('/'.join(map(str, range(exon(a), exon(b - 1) + 1)))
            for a, b in ((start, start + len(forward)), (end - len(reverse), end)))
    cuts = [start] + [x for x in offset if start < x < end] + [end]
    genomic = abs(pos[end - 1] - pos[start]) + 1
    intact = all(abs(s[-1] - s[0]) + 1 == len(s) for s in sites)
    return dict(oligo(forward, reverse), id=gene['ref']['id'], gene=gene['symbol'], transcript=t,
                sites=sites, at=copies(gene['chrom'], *sorted((pos[start], pos[end - 1]))),
                product_bp=end - start, exons=f if f == r else f'{f}-{r}', intron_bp=genomic - (end - start),
                gdna_product_bp=genomic if intact else None,
                amplicon='|'.join(seq[a:b] for a, b in zip(cuts, cuts[1:])))


def design(gene, settings, label, min_intron, per_junction):
    """Primer3 on every pair of neighbouring exons, one primer in each."""
    t = gene['ref']['id']
    seq, (pos, offset) = gene['seqs'][t], layout(gene, t)
    index = {p: i for i, p in enumerate(pos)}
    masked = sorted({index[p] for a, b in gene['snps'] for p in range(a + 1, max(b, a + 1) + 1) if p in index})
    longest = settings['PRIMER_PRODUCT_SIZE_RANGE'][0][1]
    out = []
    for i in range(len(offset) - 2):
        lo, mid, hi = max(offset[i], offset[i + 1] - longest), offset[i + 1], min(offset[i + 2], offset[i + 1] + longest)
        intron = abs(pos[mid] - pos[mid - 1]) - 1
        if intron < min_intron or min(mid - lo, hi - mid) < settings['PRIMER_MIN_SIZE']:
            continue
        r = primer3.bindings.design_primers(
            dict(SEQUENCE_ID=gene['symbol'], SEQUENCE_TEMPLATE=seq,
                 SEQUENCE_PRIMER_PAIR_OK_REGION_LIST=[[lo, mid - lo, mid, hi - mid]],
                 SEQUENCE_EXCLUDED_REGION=[[x, 1] for x in masked if lo <= x < hi]),
            dict(settings, PRIMER_NUM_RETURN=per_junction))
        for k in range(r['PRIMER_PAIR_NUM_RETURNED']):
            out.append(dict(
                describe(gene, t, pos, offset, r[f'PRIMER_LEFT_{k}'][0], r[f'PRIMER_RIGHT_{k}'][0] + 1,
                         r[f'PRIMER_LEFT_{k}_SEQUENCE'], r[f'PRIMER_RIGHT_{k}_SEQUENCE']),
                settings=label, primer3_penalty=round(r[f'PRIMER_PAIR_{k}_PENALTY'], 2)))
    return out


def perfect_products(seq, forward, reverse):
    """(size, start) of all products without mismatches on a transcript."""
    starts, ends = ([m.start() for m in re.finditer(f'(?={q})', seq)] for q in (forward, revcomp(reverse)))
    return [(e + len(reverse) - s, s) for s in starts for e in ends if s < e]


def isoform_products(gene, pair):
    """Sizes of all perfect products on each coding isoform that has any."""
    out = [[n for n, _ in perfect_products(gene['seqs'][t], pair['forward'], pair['reverse'])] for t in gene['coding']]
    return [x for x in out if x]


# ---------------------------------------------------------------- check of existing pairs
def no_product(seqs, forward, reverse):
    """Why a pair has no perfect product on any of the sequences."""
    if any(perfect_products(s, reverse, forward) for s in seqs):
        return 'forward and reverse are swapped'
    why = []
    for name, q in (('forward', forward), ('reverse', revcomp(reverse))):
        if any(q in s for s in seqs):
            continue
        if any(revcomp(q) in s for s in seqs):
            why.append(f'{name} primer is on the wrong strand')
            continue
        a = np.frombuffer(q.encode(), np.uint8)
        mm = [(np.lib.stride_tricks.sliding_window_view(np.frombuffer(s.encode(), np.uint8), len(q)) != a).sum(1).min()
              for s in seqs if len(s) >= len(q)]
        why.append(f'{name} primer does not match' + (f' (mismatches at the best site: {min(mm)})' if mm else ''))
    return ', '.join(why) or 'both primers match, but they do not face each other on any isoform'


def check_pair(gene, forward, reverse):
    """An existing pair in the form that design() returns, or with the reason why it cannot be checked."""
    out = dict(gene=gene['symbol'], forward=forward, reverse=reverse)
    if 'skipped' in gene:
        return dict(out, specific='skipped: ' + gene['skipped'])
    for name, q in (('forward', forward), ('reverse', reverse)):
        why = 'is missing' if not q else 'has letters other than A, C, G and T' if set(q) - set('ACGT') \
            else f'has {len(q)} nt, not {MIN_LEN}-{MAX_LEN}' if not MIN_LEN <= len(q) <= MAX_LEN else None
        if why:
            return dict(out, specific=f'not checked: {name} primer {why}')
    for ts in [gene['ref']['id']], gene['coding']:
        found = [(size, s, t) for t in ts for size, s in perfect_products(gene['seqs'][t], forward, reverse)]
        if found:
            size, s, t = min(found, key=lambda x: x[0])
            return describe(gene, t, *layout(gene, t), s, s + size, forward, reverse)
    return dict(out, **oligo(forward, reverse), specific='no product: ' + no_product([gene['seqs'][t] for t in gene['coding']], forward, reverse))


# ---------------------------------------------------------------- specificity
def scan(chunks, primers, work, name):
    """Run scan.c on FASTA chunks. Returns hits[primer, strand][sequence] = [(start, mismatches)]."""
    binary = os.path.join(HERE, 'scan')
    source = os.path.join(HERE, 'scan.c')
    if not os.path.exists(binary) or os.path.getmtime(binary) < os.path.getmtime(source):
        new = f'{binary}.{os.getpid()}'  # another run may be using or compiling the old one
        subprocess.run([os.environ.get('CC', 'gcc'), '-O3', '-march=native', '-fopenmp', source, '-o', new], check=True)
        os.replace(new, binary)
    plist, out = os.path.join(work, f'{name}_primers.txt'), os.path.join(work, f'{name}_hits.tsv')
    with open(plist, 'w') as f:
        f.write('\n'.join(sorted(primers)) + '\n')
    log(f'searching {name}: {len(primers)} primers')
    with open(out, 'wb') as f:
        p = subprocess.Popen([binary, str(MAX_MM), plist], stdin=subprocess.PIPE, stdout=f)
        try:
            for c in chunks:
                p.stdin.write(c)
            p.stdin.close()
        except BrokenPipeError:
            pass  # scan has stopped, see its exit status
        if p.wait():
            sys.exit(f'scan failed while searching {name} (exit status {p.returncode})')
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
                ends = sorted(hits[b, '-'].get(seq, ()))  # can be very many for primers in repeats
                for s, m1 in sites:
                    i = bisect.bisect(ends, (s + max(len(a), len(b)) - len(b),))
                    j = bisect.bisect(ends, (s + longest - len(b) + 1,))
                    out += [(seq, s, e + len(b) - s, m1, m2) for e, m2 in ends[i:j]]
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


def transcript_info(paths, wanted):
    """(gene symbol or ID, chromosome, start, end, strand) of the wanted transcripts."""
    info = {}
    for p in paths:
        with gzip.open(p, 'rt') as f:
            for line in f:
                if line[0] == '>' and line[1:].split()[0] in wanted:
                    sym = re.search(r'gene_symbol:(\S+)', line) or re.search(r' gene:([^\s.]+)', line)
                    chrom, start, end, strand = line.split()[2].split(':')[2:]
                    info[line[1:].split()[0]] = (sym[1], 'chr' + chrom, int(start), int(end), int(strand))
    return info


def read_exons(gtf, wanted):
    """Exons of the wanted transcripts, keyed by versioned ID."""
    exons = collections.defaultdict(list)
    pattern = re.compile('transcript_id "([^"]+)"; transcript_version "([^"]+)"')
    with gzip.open(gtf, 'rt') as f:
        for line in f:
            if '\texon\t' in line and (t := '.'.join(pattern.search(line).groups())) in wanted:
                exons[t].append(tuple(map(int, line.split('\t')[3:5])))
    return exons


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


def best_partners(seq, start, length, strand, partner):
    """Best sites of the partner primer facing a site of the given length, within MAX_TX_PRODUCT: [(mm, start)].
    Three, because the designed site can take up to two of them."""
    n = len(partner)
    lo, hi = (start + length, start + MAX_TX_PRODUCT) if strand == '+' else (max(0, start + length - MAX_TX_PRODUCT), start)
    s = np.frombuffer(seq[lo:hi].encode(), np.uint8)
    if len(s) < n:
        return []
    q = np.frombuffer((revcomp(partner) if strand == '+' else partner).encode(), np.uint8)
    mm = (np.lib.stride_tricks.sliding_window_view(s, n) != q).sum(1)
    return [(int(mm[i]), lo + int(i)) for i in np.argsort(mm, kind='stable')[:3]]


def is_designed(pair, chrom, strand, exons, start, size):
    """Whether a product on a transcript comes from the genomic sites the primers were designed on.
    One shared base per primer is enough, as another isoform can splice within the site."""
    if chrom not in pair['at']:
        return False
    first, last = pair['sites']
    if (first[0] < first[-1]) != (strand > 0):  # antisense transcript
        first, last = last[::-1], first[::-1]
    for i, site in (start, first), (start + size - len(last), last):
        found = []
        for a, b in sorted(exons, reverse=strand < 0):
            r = range(a, b + 1)[::strand]
            found += r[max(i, 0):max(i + len(site), 0)]
            i -= len(r)
        if not any(x == y + pair['at'][chrom] for x, y in zip(found, site)):
            return False
    return True


def check_transcripts(pairs, genes, paths, gtf, work):
    """Worst (fewest-mismatch) product other than the designed one on any transcript, and the verdict."""
    hits = scan(fasta_chunks(paths), {p[k] for p in pairs for k in ('forward', 'reverse')}, work, 'transcriptome')
    info = transcript_info(paths, {t for h in hits.values() for t in h})
    # A gene's copy on an alt or fix contig has its own Ensembl ID but the same symbol.
    copy = lambda p, t, symbols: info[t][0] in symbols and info[t][1] not in p['at']
    # A relative can fit one primer almost perfectly while the other site exceeds MAX_MM,
    # so for sites with 0-2 mismatches the best partner sites are looked up directly.
    good = {q: [(t, st, s - 1, mm) for st in '+-' for t, h in hits[q, st].items() for s, mm in h if mm <= 2]
            for p in pairs for q in (p['forward'], p['reverse'])}
    seqs = read_transcripts(paths, {t for h in good.values() for t, *_ in h})
    exons = {t: v['exons'] for g in genes.values() for t, v in g['transcripts'].items()}
    near = set()
    for p in pairs:
        f, r = p['forward'], p['reverse']
        found = [(m1 + m2, info[t][0], size, t, s - 1) for t, s, size, m1, m2 in products(hits, f, r, MAX_TX_PRODUCT)]
        for q, partner in ((f, r), (r, f)):
            for t, strand, s, mm in good[q]:
                for m2, e in best_partners(seqs[t], s, len(q), strand, partner):
                    a, b = (s, e + len(partner)) if strand == '+' else (e, s + len(q))
                    found.append((mm + m2, info[t][0], b - a, t, a))
        p['found'] = [x for x in found if not copy(p, x[3], {p['gene']})]
        lo, *_, hi = sorted(p['sites'][0] + p['sites'][1])
        for t in {x[3] for x in p['found']} - set(exons):
            _, chrom, start, end, _ = info[t]
            if chrom in p['at'] and start <= hi + p['at'][chrom] and end >= lo + p['at'][chrom]:
                near.add(t)
    if near:
        log('reading overlapping gene models')
        exons.update(read_exons(gtf, near))
    for p in pairs:
        other, locus = [], []
        for x in p.pop('found'):
            t = x[3]
            same = t in exons and is_designed(p, info[t][1], info[t][4], exons[t], x[4], x[2])
            (locus if same else other).append(x)
        locus = [x for x in locus if x[1] != p['gene']]
        # On the gene's own transcripts a weak site competes with the perfect one next to it, so the lower limit applies.
        other = [x for x in other if x[1] != p['gene'] or x[0] < MIN_GEN_MM]
        symbols = {x[1] for x in locus}
        other = [x for x in other if not copy(p, x[3], symbols)]
        fails = lambda found: bool(found) and min(found)[0] < MIN_TX_MM
        p['specific'] = 'no' if fails(other) else 'same locus' if fails(locus) else 'yes'
        p['tx'] = min(locus if p['specific'] == 'same locus' else other, default=None)


def check_genome(pairs, path, work):
    """Worst product on genomic DNA other than the designed one."""
    hits = scan(twobit_chunks(path), {p[k] for p in pairs for k in ('forward', 'reverse')}, work, 'genome')
    for p in pairs:
        found, start = [], min(p['sites'][0][0], p['sites'][1][-1])
        for c, s, size, m1, m2 in products(hits, p['forward'], p['reverse'], MAX_GEN_PRODUCT):
            if not (c in p['at'] and s == start + p['at'][c] and size == p['gdna_product_bp']):
                found.append((m1 + m2, f'{c}:{s}', size))
        p['gen'] = min(found, default=None)
        if found and p['gen'][0] < MIN_GEN_MM:
            p['specific'] = 'no'


def sort_key(p):
    return (VERDICTS.index(p['specific']), -len(p['iso']), p['primer3_penalty'])


def best_pairs(table, pairs, top):
    """Output rows of a design run: the best pairs of each gene, or why it has none."""
    rows = []
    for g in {id(g): g for g in table.values()}.values():
        if 'skipped' in g:
            rows.append(dict(gene=g['symbol'], specific='skipped: ' + g['skipped'], transcript=(g.get('ref') or {}).get('id')))
        else:
            rows += [dict(p, rank=n) for n, p in enumerate([q for q in pairs if q['id'] == g['ref']['id']][:top], 1)]
    return rows


def write_table(path, genes, rows, skip_genome):
    show = lambda x: f'{x[1]} ({x[0]} mismatches, {x[2]} bp)' if x else 'none found'
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, COLUMNS, delimiter='\t', extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        for p in rows:
            if 'sites' in p:  # else there is no pair or no product
                p = dict(p, specific='transcripts only' if skip_genome and p['specific'] == 'yes' else p['specific'],
                         coding_isoforms=f"{len(p['iso'])}/{len(genes[p['id']]['coding'])}",
                         isoform_products_bp=','.join(map(str, sorted(set(sum(p['iso'], []))))),
                         offtarget_transcript=show(p['tx']),
                         offtarget_genome='not checked' if skip_genome else show(p['gen']))
            w.writerow(p)
    log('wrote', path)


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('genes', nargs='*', help='human gene symbols, Ensembl gene IDs or Ensembl transcript IDs')
    ap.add_argument('--genes-file', metavar='FILE', help='file with one gene per line, in addition to those on the command line')
    ap.add_argument('--check', metavar='FILE', help='check existing pairs instead: table with gene, forward and reverse primer')
    ap.add_argument('--min-intron', type=int, default=1000, help='shortest intron between the primers in bp (default 1000)')
    ap.add_argument('--top', type=int, default=3, help='pairs reported per gene (default 3)')
    ap.add_argument('--per-junction', type=int, default=6, help='Primer3 pairs per exon junction (default 6)')
    ap.add_argument('--shortlist', type=int, default=8, help='pairs per gene checked against the genome (default 8)')
    ap.add_argument('--skip-genome', action='store_true', help='skip the genome search')
    ap.add_argument('--release', type=int, help='Ensembl release (default: latest)')
    ap.add_argument('--data', default='data', help='folder for downloaded sequences (default data)')
    ap.add_argument('--work', default='work', help='folder for intermediate files, which are deleted after the run (default work)')
    ap.add_argument('--out', default='primers.tsv', help='output table (default primers.tsv)')
    a = ap.parse_args()
    names = a.genes + [x.strip() for x in read_lines(a.genes_file)] if a.genes_file else a.genes
    if a.check and names:
        ap.error('--check takes the genes from its file, not from the command line or --genes-file')
    given = read_pairs(a.check) if a.check else []
    names = names or [g for g, *_ in given]
    if not names:
        ap.error('no genes given')
    os.makedirs(a.data, exist_ok=True)
    os.makedirs(a.work, exist_ok=True)
    work = tempfile.TemporaryDirectory(dir=a.work)  # one per run, removed at exit

    release = a.release or max(get_json(f'{ENSEMBL}/info/data')['releases'])
    log('Ensembl release', release)
    base = f'https://ftp.ensembl.org/pub/release-{release}'
    local = lambda n: os.path.join(a.data, f'ensembl{release}.{n}.gz')
    gtf = download(f'{base}/gtf/homo_sapiens/Homo_sapiens.GRCh38.{release}.gtf.gz', local('gtf'))
    cdna = [download(f'{base}/fasta/homo_sapiens/{d}/Homo_sapiens.GRCh38.{n}.fa.gz', local(f'{n}.fa'))
            for d, n in (('cdna', 'cdna.all'), ('ncrna', 'ncrna'))]

    log('reading gene models')
    table, pairs = load_genes(names, gtf), []
    genes = {g['ref']['id']: g for g in table.values() if 'skipped' not in g}
    if genes:
        owner = {t: g for g in genes.values() for t in g['coding']}
        for t, seq in read_transcripts(cdna[:1], owner).items():
            owner[t]['seqs'][t] = seq
    for g in genes.values():
        missing = set(g['coding']) - set(g['seqs'])
        if missing:
            sys.exit(f"{g['symbol']}: not in the Ensembl cDNA file: {', '.join(sorted(missing))}")
        if a.check:
            continue
        if g['chrom'] == 'chrMT':
            skip(g, 'mitochondrial genes have no introns')
            continue
        g['snps'] = common_snps(g)
        new = design(g, SETTINGS, 'standard', a.min_intron, a.per_junction) \
            or design(g, RELAXED, 'relaxed', a.min_intron, a.per_junction)
        if new:
            log(f"{g['symbol']}: {len(new)} candidate pairs")
        else:
            skip(g, 'no suitable primer pair')
        pairs += new
    checked = [check_pair(table[n.upper()], f, r) for n, f, r in given]
    pairs += [p for p in checked if 'sites' in p]
    if not pairs:
        write_table(a.out, genes, checked or best_pairs(table, pairs, a.top), a.skip_genome)
        sys.exit('no pairs to check' if genes else 'no usable genes')
    for p in pairs:
        p['iso'] = isoform_products(genes[p['id']], p)

    check_transcripts(pairs, genes, cdna, gtf, work.name)
    if not a.check:
        pairs.sort(key=sort_key)
        pairs = [p for i in genes for p in [q for q in pairs if q['id'] == i][:a.shortlist]]
    if not a.skip_genome:
        check_genome(pairs, download(TWOBIT, os.path.join(a.data, 'hg38.2bit')), work.name)
    write_table(a.out, genes, checked or best_pairs(table, sorted(pairs, key=sort_key), a.top), a.skip_genome)


if __name__ == '__main__':
    main()

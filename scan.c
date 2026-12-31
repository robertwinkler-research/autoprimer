// Ungapped search for every site matching a primer with at most <max_mismatches>.
// Usage: scan <max_mismatches> <primers.txt> < sequences.fa
// Output (TSV): primer, strand, sequence, 1-based start, mismatches,
//               mismatches in the last 5 nt at the 3' end, mismatch at the 3' base (0/1)
// Primers must be at most 31 nt. The input is searched in blocks, so memory does not depend on its size.
#include <omp.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef uint64_t u;
#define MAX_PRIMERS 65536
#define BLOCK ((size_t)1 << 24) // bases searched at a time
#define KEEP 32                 // bases kept from the previous block, for sites across the boundary
static char P[MAX_PRIMERS + 1][40];
static u pf[MAX_PRIMERS], pr[MAX_PRIMERS];
static int L[MAX_PRIMERS], n, M;
static uint8_t s[KEEP + BLOCK]; // encoded bases, 4 = N or start of a sequence
static size_t N = KEEP;         // end of the bases in s
static char **nm;               // names of the sequences in s
static ptrdiff_t *st;           // their first bases in s, negative if in an earlier block
static size_t ns, mn, bases;
static void die(const char *msg) {
    fprintf(stderr, "scan: %s\n", msg);
    exit(1);
}
static void *grow(void *p, size_t bytes) {
    p = realloc(p, bytes);
    if (!p)
        die("out of memory");
    return p;
}
static int code(int c) {
    switch (c | 32) {
    case 'a':
        return 0;
    case 'c':
        return 1;
    case 'g':
        return 2;
    case 't':
        return 3;
    }
    return 4;
}
static void search(void) {
    const size_t B = 8192;
    size_t nb = (N - KEEP + B - 1) / B;
#pragma omp parallel for schedule(dynamic, 16)
    for (size_t b = 0; b < nb; b++) {
        u w[8192];
        uint8_t run[8192], mm[8192];
        size_t a = KEEP + b * B, e = a + B < N ? a + B : N;
        u x = 0;
        int r = 0;
        for (size_t p = a - KEEP; p < a; p++) {
            if (s[p] > 3) {
                r = 0;
                x <<= 2;
            } else {
                r++;
                x = x << 2 | s[p];
            }
        }
        for (size_t p = a; p < e; p++) {
            if (s[p] > 3) {
                r = 0;
                x <<= 2;
            } else {
                if (r < 200)
                    r++;
                x = x << 2 | s[p];
            }
            w[p - a] = x;
            run[p - a] = r;
        }
        int m = e - a;
        for (int i = 0; i < n; i++) {
            u mask = ((u)1 << 2 * L[i]) - 1;
            for (int d = 0; d < 2; d++) {
                u q = d ? pr[i] : pf[i];
                for (int k = 0; k < m; k++) {
                    u y = (w[k] ^ q) & mask;
                    y = (y | y >> 1) & 0x5555555555555555ull;
                    mm[k] = __builtin_popcountll(y);
                }
                for (int k = 0; k < m; k++)
                    if (__builtin_expect(mm[k] <= M, 0) && run[k] >= L[i]) {
                        u y = (w[k] ^ q) & mask;
                        y = (y | y >> 1) & 0x5555555555555555ull;
                        int l5 =
                            d ? __builtin_popcountll(y >> (2 * (L[i] - 5))) : __builtin_popcountll(y & 1023);
                        int l1 = d ? (y >> (2 * (L[i] - 1))) & 1 : y & 1;
                        ptrdiff_t p = a + k - L[i] + 1;
                        size_t lo = 0, hi = ns;
                        while (hi - lo > 1) {
                            size_t z = (lo + hi) / 2;
                            if (st[z] <= p)
                                lo = z;
                            else
                                hi = z;
                        }
                        char o[256];
                        int z = snprintf(o, 256, "%s\t%c\t%s\t%td\t%d\t%d\t%d\n", P[i], d ? '-' : '+', nm[lo],
                                         p - st[lo] + 1, mm[k], l5, l1);
                        fwrite(o, 1, z, stdout);
                    }
            }
        }
    }
    if (ferror(stdout))
        die("cannot write the output");
    // Keep the last bases and the last sequence, which may go on in the next block.
    memmove(s, s + N - KEEP, KEEP);
    if (ns) {
        for (size_t i = 0; i + 1 < ns; i++)
            free(nm[i]);
        nm[0] = nm[ns - 1];
        st[0] = st[ns - 1] - (ptrdiff_t)(N - KEEP);
        ns = 1;
    }
    N = KEEP;
}
static void add(int base) {
    if (N == sizeof s)
        search();
    s[N++] = base;
    bases++;
}
int main(int c, char **v) {
    if (c != 3)
        die("usage: scan <max_mismatches> <primers.txt> < sequences.fa");
    M = atoi(v[1]);
    FILE *f = fopen(v[2], "r");
    if (!f)
        die("cannot open the primer file");
    while (n <= MAX_PRIMERS && fscanf(f, "%39s", P[n]) == 1)
        n++;
    fclose(f);
    if (n > MAX_PRIMERS)
        die("too many primers");
    for (int i = 0; i < n; i++) {
        L[i] = strlen(P[i]);
        if (L[i] < 5 || L[i] > 31)
            die("primers must be 5-31 nt");
        for (int j = 0; j < L[i]; j++) {
            pf[i] = pf[i] << 2 | code(P[i][j]);
            pr[i] = pr[i] << 2 | (3 - code(P[i][L[i] - 1 - j]));
        }
    }
    memset(s, 4, KEEP);
    size_t seqs = 0;
    static char ln[1 << 20];
    while (fgets(ln, sizeof ln, stdin)) {
        if (*ln == '>') {
            add(4);
            ln[strcspn(ln, " \n")] = 0;
            if (ns == mn) {
                mn = mn ? 2 * mn : 1024;
                nm = grow(nm, mn * sizeof *nm);
                st = grow(st, mn * sizeof *st);
            }
            nm[ns] = strdup(ln + 1);
            st[ns++] = N;
            seqs++;
        } else
            for (char *q = ln; *q > ' '; q++)
                add(code(*q));
    }
    search();
    if (fclose(stdout))
        die("cannot write the output");
    fprintf(stderr, "%zu seqs %zu bases %d primers\n", seqs, bases, n);
}

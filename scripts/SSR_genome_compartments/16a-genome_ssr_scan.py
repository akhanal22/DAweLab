#!/usr/bin/env python3
"""Genome-wide perfect SSR scan of J702 chr1-10 (same thresholds as script 14).
Output BED (0-based): chrom start end motif motif_len copies class(strict|relaxed)
strict  : mono>=10, di>=6, tri-hexa>=5 copies
relaxed : mono>=6, di-hexa>=3 copies and >=8 bp  (strict is a subset; class = strongest)
Runs of each motif length are found independently; overlapping runs of different motif lengths are kept
(bp summaries merge them)."""
import re, sys
from multiprocessing import Pool
FA = '/scratch/ak18787/B73_project/final_vcf/J702_flip.fa'
STRICT = {1: 10, 2: 6, 3: 5, 4: 5, 5: 5, 6: 5}
RELAX = {1: 6, 2: 3, 3: 3, 4: 3, 5: 3, 6: 3}
CHROMS = [f'chr{i}_RagTag' for i in range(1, 11)]

def primitive(m):
    k = len(m)
    return not any(k % d == 0 and m[:d] * (k // d) == m for d in range(1, k))

def read(c):
    out = []; on = False
    with open(FA) as f:
        for l in f:
            if l[0] == '>':
                if on: break
                on = l[1:].split()[0] == c; continue
            if on: out.append(l.strip())
    return ''.join(out).upper()

def scan(c):
    seq = read(c); res = []
    for k in range(1, 7):
        pat = re.compile(r'([ACGT]{%d})\1{%d,}' % (k, RELAX[k] - 1))
        for m in pat.finditer(seq):
            mot = m.group(1)
            if not primitive(mot): continue
            s, e = m.start(), m.end()
            # extend partial copy at the end (as in script 14)
            t = 0
            while e + t < len(seq) and t < k - 1 and seq[e + t] == mot[t]: t += 1
            e2 = e + t; cop = (e - s) // k
            if e2 - s < 8: continue
            cls = 'strict' if cop >= STRICT[k] else 'relaxed'
            res.append(f'{c}\t{s}\t{e2}\t{mot}\t{k}\t{cop}\t{cls}\n')
    return c, res

if __name__ == '__main__':
    out = sys.argv[1]
    with Pool(len(CHROMS)) as p, open(out, 'w') as o:
        for c, res in p.imap(scan, CHROMS):
            o.writelines(res); print(c, len(res), flush=True)

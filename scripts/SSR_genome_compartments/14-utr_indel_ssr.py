#!/usr/bin/env python3
"""Check whether DeepVariant private indels (1-50 bp) in UTRs fall in simple sequence repeats (SSRs).

SSR = perfect tandem repeat in the J702 reference, MISA-style minimum copy numbers:
  mono >=10, di >=6, tri..hexa >=5 copies.
Relaxed STR = mono >=6, di..hexa >=3 copies and >=8 bp total.
An indel is "in" an SSR if the run overlaps the deleted bases (DEL) or touches the insertion point (INS).
'unit_match' = the indel sequence is a whole number of copies of a rotation of the SSR motif (slippage-like).
'flank_dup'  = the indel sequence occurs immediately adjacent in the reference (tandem copy of itself).
All 1-50 bp indels in CDS/intron/intergenic are scored the same way as background.
"""
import gzip, sys, os
from bisect import bisect_left
from collections import Counter

ROOT = '/scratch/ak18787/B73_project/final_vcf'
VCF = f'{ROOT}/private_biallelic_indels.all_sizes.exactly_one_line.chr1-10.vcf.gz'
FA = f'{ROOT}/J702_flip.fa'
BEDS = {r: f'{ROOT}/permutation/{r}.bed' for r in ['CDS', 'UTR', 'intron', 'intergenic']}
OUT = os.path.dirname(os.path.abspath(__file__))
FLANK = 80
STRICT = {1: 10, 2: 6, 3: 5, 4: 5, 5: 5, 6: 5}
RELAX = {1: 6, 2: 3, 3: 3, 4: 3, 5: 3, 6: 3}

fai = {l.split('\t')[0]: tuple(map(int, l.split('\t')[1:5])) for l in open(FA + '.fai')}
fh = open(FA, 'rb')
def fetch(c, s, e):  # 0-based half-open
    n, off, lb, lw = fai[c]; s = max(0, s); e = min(n, e)
    a = off + s // lb * lw + s % lb; b = off + e // lb * lw + e % lb
    fh.seek(a); return fh.read(b - a).replace(b'\n', b'').replace(b'\r', b'').decode().upper()

def load_bed(fn):
    d = {}
    for l in open(fn):
        c, s, e = l.split()[:3]; d.setdefault(c, []).append((int(s), int(e)))
    for c in d:  # merge
        m = []
        for s, e in sorted(d[c]):
            if m and s <= m[-1][1]: m[-1][1] = max(m[-1][1], e)
            else: m.append([s, e])
        d[c] = m
    return d
beds = {r: load_bed(f) for r, f in BEDS.items()}
def hit(bed, c, s, e):
    v = bed.get(c, []); j = bisect_left(v, [e, -1]) - 1
    return j >= 0 and v[j][1] > s

def runs(seq, k, minc):
    out = []; i = 0; n = len(seq)
    while i + k <= n:
        m = seq[i:i + k]
        if 'N' in m or (k > 1 and len(set(m)) == 1): i += 1; continue
        if k in (4, 6) and m[:k // 2] * 2 == m: i += 1; continue  # not primitive
        if k == 6 and m[:2] * 3 == m: i += 1; continue
        j = i + k
        while j + k <= n and seq[j:j + k] == m: j += k
        # extend partial copy at end
        t = 0
        while j + t < n and t < k and seq[j + t] == m[t]: t += 1
        if (j - i) // k >= minc: out.append((i, j + t, m)); i = j + t - k + 1 if j + t - k + 1 > i else i + 1
        else: i += 1
    return out

def rotations(m): return {m[i:] + m[:i] for i in range(len(m))}

def classify(seq, s, e, is_ins, ind, thr, minlen=0):
    best = None
    for k, mc in thr.items():
        for rs, re_, m in runs(seq, k, mc):
            if re_ - rs < minlen: continue
            ok = (rs <= s <= re_) if is_ins else (rs < e and re_ > s)
            if not ok: continue
            um = len(ind) % k == 0 and ind[:k] in rotations(m) and ind == ind[:k] * (len(ind) // k)
            cand = (um, re_ - rs, k, m, rs, re_)
            if best is None or cand[:2] > best[:2]: best = cand
    return best

rows = []; samples = None
with gzip.open(VCF, 'rt') as f:
    for l in f:
        if l.startswith('##'): continue
        a = l.rstrip('\n').split('\t')
        if a[0] == '#CHROM': samples = a[9:]; continue
        c, pos, ref, alt = a[0], int(a[1]), a[3], a[4]
        d = len(alt) - len(ref)
        if not 1 <= abs(d) <= 50: continue
        line = next((smp for smp, gt in zip(samples, a[9:]) if any(x not in '0.' for x in gt.split(':')[0].replace('|', '/').split('/'))), '?')
        is_ins = d > 0
        gs, ge = (pos - 1, pos) if is_ins else (pos, pos + len(ref) - 1)  # region-overlap coords, as script 01 (DEL uses pos..end)
        bs, be = (pos - 1, pos) if is_ins else (pos, pos - 1 + len(ref))  # 0-based deleted bases / insertion point
        ind = alt[1:] if is_ins else ref[1:]
        ind = ind if alt[0] == ref[0] else (alt if is_ins else ref)
        regs = [r for r in BEDS if hit(beds[r], c, gs if not is_ins else pos - 1, ge)]
        w0 = bs - FLANK; seq = fetch(c, w0, be + FLANK); w0 = max(0, w0)
        s, e = bs - w0, be - w0
        ins_pt = pos - w0  # insertion between ref index pos-1 and pos (0-based)
        st = classify(seq, ins_pt if is_ins else s, e, is_ins, ind, STRICT)
        rl = classify(seq, ins_pt if is_ins else s, e, is_ins, ind, RELAX, 8)
        L = len(ind)
        if is_ins: fd = seq[ins_pt:ins_pt + L] == ind or seq[ins_pt - L:ins_pt] == ind
        else: fd = seq[e:e + L] == ind or seq[s - L:s] == ind
        rows.append(dict(chrom=c, pos=pos, ref=ref, alt=alt, line=line, type='INS' if is_ins else 'DEL', size=L, indel_seq=ind,
                         regions=','.join(regs) or 'none',
                         ssr_strict='yes' if st else 'no', strict_motif=st[3] if st else '', strict_motif_len=st[2] if st else '',
                         strict_ssr_len=st[1] if st else '', strict_unit_match=('yes' if st and st[0] else 'no') if st else '',
                         strict_ssr_coords=f'{c}:{w0+st[4]+1}-{w0+st[5]}' if st else '',
                         str_relaxed='yes' if rl else 'no', relaxed_motif=rl[3] if rl else '', relaxed_ssr_len=rl[1] if rl else '',
                         relaxed_unit_match=('yes' if rl and rl[0] else 'no') if rl else '',
                         flank_dup='yes' if fd else 'no',
                         context=seq[max(0, s - 25):s].lower() + ('[+' + ind + ']' if is_ins else '[' + ind + ']') + seq[(s if is_ins else e):(s if is_ins else e) + 25].lower()))

cols = list(rows[0])
with open(f'{OUT}/UTR_indels_SSR.tsv', 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for r in rows:
        if 'UTR' in r['regions'].split(','): o.write('\t'.join(str(r[k]) for k in cols) + '\n')

with open(f'{OUT}/ALL_indels_SSR.tsv', 'w') as o:  # all 1-50 bp indels (genome-wide)
    o.write('\t'.join(cols) + '\n')
    for r in rows: o.write('\t'.join(str(r[k]) for k in cols) + '\n')

def summ(sub, name):
    n = len(sub)
    if not n: return f'{name}\t0'
    f = lambda k, v='yes': sum(r[k] == v for r in sub)
    su = sum(r['ssr_strict'] == 'yes' and r['strict_unit_match'] == 'yes' for r in sub)
    return (f"{name}\t{n}\t{f('ssr_strict')} ({100*f('ssr_strict')/n:.1f}%)\t{su} ({100*su/n:.1f}%)"
            f"\t{f('str_relaxed')} ({100*f('str_relaxed')/n:.1f}%)\t{f('flank_dup')} ({100*f('flank_dup')/n:.1f}%)")
hdr = 'set\tn\tSSR_strict(MISA)\tSSR_strict+unit_match\tSTR_relaxed\tflank_tandem_dup'
lines = [hdr]
for r in ['UTR', 'CDS', 'intron', 'intergenic']:
    lines.append(summ([x for x in rows if r in x['regions'].split(',')], r))
lines.append(summ(rows, 'all_1-50bp'))
utr = [x for x in rows if 'UTR' in x['regions'].split(',')]
lines += ['', 'UTR by type'] + [summ([x for x in utr if x['type'] == t], t) for t in ['INS', 'DEL']]
lines += ['', 'UTR by line'] + [summ([x for x in utr if x['line'] == s], s) for s in samples]
lines += ['', 'UTR strict SSR motif length: ' + str(sorted(Counter(x['strict_motif_len'] for x in utr if x['ssr_strict'] == 'yes').items()))]
lines += ['UTR strict SSR motifs: ' + str(Counter(x['strict_motif'] for x in utr if x['ssr_strict'] == 'yes').most_common(15))]
open(f'{OUT}/UTR_indels_SSR_summary.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))

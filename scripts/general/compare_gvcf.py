#!/usr/bin/env python3
"""Compare a gatkrs GVCF with a GATK GVCF for the same sample.

Reports variant-record concordance (position, alleles, genotype, GQ, PL)
and per-position reference-model agreement (GQ band, DP) over blocks.
Usage: compare_gvcf.py ours.g.vcf.gz gatk.g.vcf.gz [--show N]
"""
import gzip, sys, collections

BANDS = list(range(0, 60)) + [60, 70, 80, 90, 99]

def band(gq):
    b = 0
    for x in BANDS:
        if gq >= x:
            b = x
    return b

def load(path):
    var, blocks = {}, {}
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            t = line.rstrip('\n').split('\t')
            chrom, pos, ref, alt = t[0], int(t[1]), t[3], t[4]
            fmt = dict(zip(t[8].split(':'), t[9].split(':')))
            info = dict(kv.split('=', 1) if '=' in kv else (kv, '') for kv in t[7].split(';'))
            if alt == '<NON_REF>':
                end = int(info['END'])
                for p in range(pos, end + 1):
                    blocks[(chrom, p)] = (int(fmt['GQ']), int(fmt['DP']))
            else:
                var[(chrom, pos)] = dict(ref=ref, alt=alt, gt=fmt['GT'], gq=int(fmt['GQ']),
                                         pl=fmt['PL'], ad=fmt['AD'], dp=int(fmt['DP']),
                                         qual=t[5], info=info, line=line.rstrip('\n'))
    return var, blocks

def main():
    a, b = sys.argv[1], sys.argv[2]
    show = int(sys.argv[sys.argv.index('--show') + 1]) if '--show' in sys.argv else 10
    va, ba = load(a)
    vb, bb = load(b)
    keys = sorted(set(va) | set(vb))
    c = collections.Counter()
    diffs = collections.defaultdict(list)
    for k in keys:
        x, y = va.get(k), vb.get(k)
        if x and not y:
            c['only_ours'] += 1; diffs['only_ours'].append(x['line']); continue
        if y and not x:
            c['only_gatk'] += 1; diffs['only_gatk'].append(y['line']); continue
        c['both'] += 1
        if (x['ref'], x['alt']) != (y['ref'], y['alt']):
            c['allele_diff'] += 1; diffs['allele_diff'].append(x['line'] + '\n' + y['line']); continue
        c['same_alleles'] += 1
        if x['gt'] == y['gt']: c['gt_same'] += 1
        else: diffs['gt_diff'].append(x['line'] + '\n' + y['line'])
        if x['pl'] == y['pl']: c['pl_same'] += 1
        else: diffs['pl_diff'].append(x['line'] + '\n' + y['line'])
        if abs(x['gq'] - y['gq']) <= 2: c['gq_close'] += 1
        if x['ad'] == y['ad']: c['ad_same'] += 1
        if x['line'].split('\t')[7] == y['line'].split('\t')[7]: c['info_same'] += 1
        else: diffs['info_diff'].append(x['line'] + '\n' + y['line'])
        if x['line'] == y['line']: c['line_same'] += 1
    # Reference model over positions present in both as blocks.
    common = set(ba) & set(bb)
    c['ref_positions_both'] = len(common)
    c['ref_positions_ours_only'] = len(set(ba) - set(bb))
    c['ref_positions_gatk_only'] = len(set(bb) - set(ba))
    for k in common:
        (g1, d1), (g2, d2) = ba[k], bb[k]
        if band(g1) == band(g2): c['ref_band_same'] += 1
        if d1 == d2: c['ref_dp_same'] += 1
    for k, v in sorted(c.items()):
        print(f'{k}\t{v}')
    for kind, lines in diffs.items():
        print(f'\n## {kind} ({len(lines)})')
        for l in lines[:show]:
            print(l)

main()

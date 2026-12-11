#!/usr/bin/env python3
"""Consumer array export -> imputation-grade VCF per chromosome.

Why this exists: plink2 writes ALT="." for every homozygous site, and the Michigan
Imputation Server scores those as Invalid Alleles, which collapses usable input to a
few percent and then trips its >100 allele-switch abort. Emitting only informative
sites (het 0/1, hom-alt 1/1) with REF taken from the reference genome avoids it.

Usage:
    python3 build_vcf.py RAW.csv hg19.fa OUTDIR [--samples 5] [--id PREFIX]

RAW.csv : "rsid","chrom","pos","genotype" (GRCh37, forward strand)
hg19.fa : UCSC hg19 fasta, uncompressed

Requires ~10 min and flat memory for 600k sites. Emits VCFv4.2; BGZF separately:
    plink2 --vcf OUTDIR/chr6.vcf --export vcf-4.2 bgz --out chr6
"""
import argparse
import collections
import json
import os
import sys

MAPC = {'23': 'X', '24': 'Y', '25': 'MT'}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('csv')
    ap.add_argument('fasta')
    ap.add_argument('outdir')
    ap.add_argument('--samples', type=int, default=5,
                    help='sample columns; MIS2 refuses fewer than 5')
    ap.add_argument('--id', default='SAMPLE', help='sample ID prefix')
    args = ap.parse_args()

    rows = collections.defaultdict(list)
    dropped = {'indel': 0, 'nocall': 0, 'sexchrom': 0}
    with open(args.csv) as fh:
        for ln in fh:
            if not ln.startswith('"'):
                continue
            p = [x.strip('"\n') for x in ln.split(',')]
            if len(p) < 4:
                continue
            gt = p[3]
            if len(gt) != 2 or gt[0] not in 'ACGT' or gt[1] not in 'ACGT':
                dropped['indel' if set(gt) & set('ID') else 'nocall'] += 1
                continue
            c = MAPC.get(p[1], p[1])
            if c in ('Y', 'MT'):
                dropped['sexchrom'] += 1
                continue
            rows[c].append((int(p[2]), p[0], gt))

    if not rows:
        sys.exit('no usable genotypes parsed')

    need = {c: {} for c in rows}
    for c, recs in rows.items():
        for pos, _rs, _gt in recs:
            need[c].setdefault(pos, None)

    cur = None
    pos = 0
    with open(args.fasta) as fa:
        for line in fa:
            if line[0] == '>':
                cur = line[1:].split()[0].replace('chr', '')
                pos = 0
                continue
            if cur not in need:
                continue
            s = line.strip()
            for off, base in enumerate(s):
                gp = pos + off + 1
                if gp in need[cur]:
                    need[cur][gp] = base.upper()
            pos += len(s)

    samples = ['%s_%d' % (args.id, i) for i in range(1, args.samples + 1)]
    os.makedirs(args.outdir, exist_ok=True)

    written = {}
    for c in sorted(rows, key=lambda x: (len(x), x)):
        recs = []
        for p, rs, gt in rows[c]:
            ref = need[c].get(p)
            if not ref or ref not in 'ACGT':
                continue
            a, b = gt[0], gt[1]
            if a == ref and b == ref:
                continue                      # hom-ref: MIS scores ALT="." as invalid
            alt = b if a == ref else a
            if alt == ref:
                continue
            g = '1/1' if (a == b or (a != ref and b != ref)) else '0/1'
            recs.append((p, rs, ref, alt, g))
        recs.sort()
        with open(os.path.join(args.outdir, 'chr%s.vcf' % c), 'w') as out:
            out.write('##fileformat=VCFv4.2\n')          # v4.3 is rejected outright
            out.write('##contig=<ID=%s>\n' % c)
            out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
            out.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'
                      + '\t'.join(samples) + '\n')
            for p, rs, ref, alt, g in recs:
                out.write('%s\t%d\t%s\t%s\t%s\t.\tPASS\t.\tGT\t%s\n'
                          % (c, p, rs, ref, alt, '\t'.join([g] * len(samples))))
        written[c] = len(recs)

    print(json.dumps({'dropped': dropped, 'written': written}), flush=True)
    print('TOTAL', sum(written.values()))
    print('next: plink2 --vcf chrN.vcf --export vcf-4.2 bgz --out chrN')
    print('chrX needs --update-sex (1 = male) or plink2 errors')


if __name__ == '__main__':
    main()

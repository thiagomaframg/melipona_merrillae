#!/usr/bin/env python3
"""Prepara o GFF3 do depósito: prefixo de locus_tag ADC1G2 (BioProject PRJNA1571835), tipos aceitos pelo table2asn
(lncRNA/scaRNA -> ncRNA com ncRNA_class) e remoção de db_xref ilegais (NCBIOrtholog)."""
import re, sys
src, dst = sys.argv[1:3]
n = dict(lnc=0, sca=0, dbx=0)
with open(src) as fi, open(dst, 'w') as fo:
    for ln in fi:
        if ln.startswith('#'):
            fo.write(ln); continue
        ln = ln.replace('egapxtmp_', 'ADC1G2_')
        f = ln.rstrip('\n').split('\t')
        if f[2] in ('lncRNA', 'scaRNA'):
            n['lnc' if f[2] == 'lncRNA' else 'sca'] += 1
            f[8] += ';ncRNA_class=' + f[2]
            f[2] = 'ncRNA'
        if 'Dbxref=' in f[8]:
            def fix(m):
                keep = [x for x in m.group(1).split(',') if not x.startswith('NCBIOrtholog:')]
                n['dbx'] += len(m.group(1).split(',')) - len(keep)
                return ('Dbxref=' + ','.join(keep)) if keep else ''
            f[8] = re.sub(r'Dbxref=([^;]*)', fix, f[8]).replace(';;', ';').strip(';')
        fo.write('\t'.join(f) + '\n')
print(n)

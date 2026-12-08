#!/usr/bin/env python3
"""Nas leituras ONT, o códon de parada logo além da ponta 5' incompleta está mesmo na sequência? Rodar na raiz do projeto."""
import csv, re, subprocess, collections
ST = '/opt/apps/GeneMark-ETP/tools/samtools'; BAM = '76_qualidade_75final/map/ont.bam'
comp = str.maketrans('ACGT', 'TGCA')
lens = {l.split('\t')[1][3:]: int(l.strip().split('\t')[2][3:]) for l in subprocess.run([ST, 'view', '-H', BAM], capture_output=True, text=True, check=True).stdout.split('\n') if l.startswith('@SQ')}
print('gene', 'stop_pb_acima', 'codon', 'profundidade', 'fracao_igual_referencia_por_base', 'fracao_leituras_com_indel', sep='\t')
for r in csv.DictReader(open('80_anotacao/avaliacao/parciais/contexto.tsv'), delimiter='\t'):
    m = re.match(r'stop (\d+) pb acima', r['ext_em_fase'])
    if not m or r['ponta'] != "5'": continue
    d = int(m.group(1)); a, b = int(r['inicio']), int(r['fim'])
    x, y = (a-d, a-d+2) if r['fita'] == '+' else (b+d-2, b+d)
    o = subprocess.run([ST, 'mpileup', '-B', '-Q', '0', '-f', '75_final/curado.fa', '-r', f"{r['scaffold']}:{x}-{y}", BAM], capture_output=True, text=True, check=True).stdout
    cod = ''; fr = []; dp = []; ind = []
    for l in o.strip().split('\n'):
        f = l.split('\t'); ref = f[2].upper(); s = re.sub(r'\^.', '', f[4]).replace('$', '')
        n_ind = 0; out = []; i = 0
        while i < len(s):
            if s[i] in '+-':
                k = re.match(r'\d+', s[i+1:]).group(0); i += 1+len(k)+int(k); n_ind += 1; continue
            out.append(s[i]); i += 1
        eq = sum(c in '.,' for c in out)
        cod += ref; dp.append(len(out)); fr.append(eq/len(out) if out else 0); ind.append(n_ind/len(out) if out else 0)
    if r['fita'] == '-': cod = cod.translate(comp)[::-1]; fr = fr[::-1]
    print(r['gene'], d, cod, min(dp), ' '.join(f'{v:.2f}' for v in fr), f'{max(ind):.2f}', sep='\t')

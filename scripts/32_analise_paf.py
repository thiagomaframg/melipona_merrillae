#!/usr/bin/env python3
"""Análise dos PAF de 32_investigacao: mapeamento de reads em cada montagem e Flye x Raven 40x."""
import sys, collections

def union_len(iv):
    iv.sort(); tot = 0; cs, ce = None, None
    for s, e in iv:
        if cs is None: cs, ce = s, e
        elif s <= ce: ce = max(ce, e)
        else: tot += ce - cs; cs, ce = s, e
    if cs is not None: tot += ce - cs
    return tot

def reads(path, asm_len):
    q = collections.defaultdict(list); qlen = {}; tdep = collections.Counter(); m = b = 0
    for l in open(path):
        f = l.split('\t'); qn = f[0]; qlen[qn] = int(f[1]); q[qn].append((int(f[2]), int(f[3])))
        tdep[f[5]] += int(f[9]); m += int(f[9]); b += int(f[10])
    return q, qlen, tdep, m, b

if sys.argv[1] == 'reads':
    path, total_reads, total_bases, asm_len = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    q, qlen, tdep, m, b = reads(path, asm_len)
    frac = {k: union_len(v) / qlen[k] for k, v in q.items()}
    n = len(q); bases_al = sum(union_len(v) for v in q.values())
    print(f"reads com alinhamento: {n}/{total_reads} = {100*n/total_reads:.1f}%")
    print(f"bases das reads alinhadas: {100*bases_al/total_bases:.1f}%")
    for t in (0.5, 0.8, 0.95):
        print(f"reads com >= {int(t*100)}% alinhado: {100*sum(1 for x in frac.values() if x >= t)/total_reads:.1f}%")
    print(f"identidade média (matches/bloco): {100*m/b:.1f}%")
    print(f"profundidade média na montagem (matches/tamanho): {m/asm_len:.2f}x")
    # profundidade por contig (contigs >= 100 kb)
    lens = {}
    for l in open(sys.argv[6] if len(sys.argv) > 6 else '/dev/null'):
        n_, ln = l.split()[:2]; lens[n_] = int(ln)
    if lens:
        rows = sorted(((tdep[c] / ln, ln, c) for c, ln in lens.items() if ln >= 100000), reverse=True)
        tot = sum(ln for _, ln, _ in rows)
        print(f"contigs >= 100 kb: {len(rows)} ({tot/1e6:.1f} Mb)")
        d = sorted(r[0] for r in rows); med = d[len(d)//2]
        print(f"profundidade mediana por contig: {med:.2f}x")
        for lim in (1.5, 2, 3):
            hi = [r for r in rows if r[0] >= lim * med]
            print(f"  contigs com profundidade >= {lim}x mediana: {len(hi)} ({sum(r[1] for r in hi)/1e6:.1f} Mb)")
        print("  10 mais profundos:", ", ".join(f"{c}:{dep:.1f}x/{ln/1e6:.2f}Mb" for dep, ln, c in rows[:10]))
elif sys.argv[1] == 'asm':
    path, flye_len = sys.argv[2], int(sys.argv[3])
    q = collections.defaultdict(list); qlen = {}; ident = []
    for l in open(path):
        f = l.split('\t'); q[f[0]].append((int(f[2]), int(f[3]))); qlen[f[0]] = int(f[1]); ident.append((int(f[9]), int(f[10])))
    cov = sum(union_len(v) for v in q.values())
    print(f"bases do Flye cobertas por Raven 40x: {cov/1e6:.1f} Mb de {flye_len/1e6:.1f} Mb ({100*cov/flye_len:.1f}%)")
    print(f"identidade: {100*sum(a for a,_ in ident)/sum(b for _,b in ident):.2f}%")
    nao = {k: ln for k, ln in qlen.items()}
    print(f"contigs do Flye com algum alinhamento: {len(q)}")

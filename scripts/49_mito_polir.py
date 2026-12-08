#!/usr/bin/env python3
"""Polimento do mitogenoma v1 pela maioria das leituras de RNA-seq da organela, em rodadas até não haver mudança.
Referência circular com 500 pb repetidos em cada ponta; só a unidade central é editada. Regras:
- só o RNA-seq (>=8x) propõe mudança. O DNA do Hi-C NÃO é evidência: nas posições em que ele difere da v1, as três
  bibliotecas de RNA (inclusive a da amostra do Hi-C) apoiam a v1, há frações mistas e um indel dentro de cox2, o que
  indica que as leituras aceitas vêm sobretudo de cópias nucleares. Ele é só relatado;
- a repetição em tandem da região controle não é editada (leituras curtas não a resolvem);
- substituição, ou indel fora de homopolímero (<5), em que >=80% das leituras ONT apoiam a base atual não é aplicada.
Uso: bash scripts/49_com_guard.sh scripts/49_mito_polir.sh
"""
import collections
import re
import subprocess
from pathlib import Path

P = Path.home() / "projetos/asf/seminigra"
W = P / "49_mitocondria"
O = W / "08_polimento"
ST = str(Path.home() / "bin/anaconda3/envs/busco/bin/samtools")
MM = "/opt/apps/minimap2/minimap2"
DNA, RNA = O / "hic/organela_illumina.fq", O / "rna/organela_illumina.fq"
ONT = W / "05_organela/organela_reads.fa"
MIN = 8
PAD, T = 500, "8"
REP = (14725, 18168)  # repetição de 52 pb em coordenadas da v1 com os flancos corrigidos


def ler(p):
    return "".join(x.strip() for x in open(p) if x[0] != ">").upper()


def sh(cmd):
    subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], check=True, cwd=O)


def parse(ref, b):
    i, base, indel = 0, collections.Counter(), collections.Counter()
    while i < len(b):
        x = b[i]
        if x == "^":
            i += 2
        elif x == "$":
            i += 1
        elif x in "+-":
            n = re.match(r"\d+", b[i + 1:]).group()
            j = i + 1 + len(n)
            indel[x + b[j:j + int(n)].upper()] += 1
            i = j + int(n)
        else:
            if x in ".,":
                base[ref] += 1
            elif x not in "<>":
                base[x.upper()] += 1
            i += 1
    return base, indel


def pileup(nome, L):
    """{posição 1-based da unidade: (ref, bases, indels)}"""
    d = {}
    for line in open(O / f"{nome}.pileup"):
        f = line.rstrip("\n").split("\t")
        p = int(f[1]) - PAD
        if 1 <= p <= L:
            r = f[2].upper()
            d[p] = (r, *parse(r, f[4] if int(f[3]) else ""))
    return d


def candidatas(t):
    """mudanças com maioria numa posição: (tipo, ref, alt, leituras)"""
    r, base, indel = t
    d, c = sum(base.values()), []
    if base:
        a, n = base.most_common(1)[0]
        if a not in (r, "*") and n / d > 0.5:
            c.append(("sub", r, a, n))
    if indel:
        a, n = indel.most_common(1)[0]
        if n / d > 0.5:
            c.append(("ins" if a[0] == "+" else "del", r, a, n))
    return c


def homopolimero(s, p, alt):
    """tamanho do homopolímero da base do indel que toca a posição p (1-based)"""
    b = alt[1:]
    if len(set(b)) != 1:
        return 0
    c = b[0]
    maior = 0
    for i in (p - 1, p):
        if 0 <= i < len(s) and s[i] == c:
            a = z = i
            while a > 0 and s[a - 1] == c:
                a -= 1
            while z + 1 < len(s) and s[z + 1] == c:
                z += 1
            maior = max(maior, z - a + 1)
    return maior


v1 = ler(O / "Mmer_mitogenoma_v1_flancos.fa")  # partida: v1 com flancos corrigidos (49_mito_flancos.py)
anc_e, anc_d = v1[REP[0] - 31:REP[0] - 1], v1[REP[1]:REP[1] + 30]
assert v1.count(anc_e) == 1 and v1.count(anc_d) == 1
seq, mudancas, recusadas = v1, [], []
for rodada in range(1, 7):
    L = len(seq)
    rep = (seq.index(anc_e) + 31, seq.index(anc_d))
    (O / f"r{rodada}.fa").write_text(">mt_pad\n" + seq[-PAD:] + seq + seq[:PAD] + "\n")
    sh(f"bwa index r{rodada}.fa 2>> index.log")
    for tag, fq in (("dna", DNA), ("rna", RNA)):
        sh(f"bwa mem -t {T} -k 19 -T 50 r{rodada}.fa {fq} 2> r{rodada}.{tag}.bwa.log "
           f"| {ST} sort -@ 2 -m 500M -o r{rodada}.{tag}.bam -; {ST} index r{rodada}.{tag}.bam; "
           f"{ST} mpileup -aa -A -B -Q 13 -d 0 -f r{rodada}.fa r{rodada}.{tag}.bam 2>> mpileup.log > r{rodada}.{tag}.pileup")
    sh(f"{MM} -ax map-ont -t {T} -K 10M -f 200 --secondary=no r{rodada}.fa {ONT} 2> r{rodada}.mm.log "
       f"| {ST} sort -@ 2 -m 500M -o r{rodada}.ont.bam -; "
       f"{ST} mpileup -aa -A -B -Q 0 -d 0 -f r{rodada}.fa r{rodada}.ont.bam 2>> mpileup.log > r{rodada}.ont.pileup")
    dna, rna, ont = (pileup(f"r{rodada}.{t}", L) for t in ("dna", "rna", "ont"))
    assert len(dna) == len(rna) == L
    aplicar = []
    for p in range(1, L + 1):
        if sum(rna[p][1].values()) < MIN:
            continue
        for tipo, r, a, n in candidatas(rna[p]):
            _, ob, oi = ont.get(p, (r, collections.Counter(), collections.Counter()))
            od = sum(ob.values())
            if tipo == "sub":
                o_alt, o_atual = ob[a], ob[r]
            else:
                o_alt = oi[a]
                o_atual = od - sum(oi.values())
            hp = 0 if tipo == "sub" else homopolimero(seq, p, a)
            conta = lambda t: (t[1][a] if tipo == "sub" else t[2][a], sum(t[1].values()))
            (d_alt, d_prof), (r_alt, r_prof) = conta(dna[p]), conta(rna[p])
            reg = dict(rodada=rodada, pos=p, tipo=tipo, ref=r, alt=a, dna_alt=d_alt, dna_prof=d_prof,
                       rna_alt=r_alt, rna_prof=r_prof, ont_alt=o_alt,
                       ont_atual=o_atual, ont_prof=od, homopolimero=hp)
            toca_rep = p + (len(a) - 1 if tipo == "del" else 0) >= rep[0] and p <= rep[1]
            if toca_rep:
                recusadas.append({**reg, "motivo": "repeticao_regiao_controle"})
            elif hp < 5 and od and o_atual / od >= 0.8:
                recusadas.append({**reg, "motivo": "ONT_apoia_atual"})
            else:
                aplicar.append(reg)
    print(f"rodada {rodada}: comprimento {L}, mudanças aplicadas {len(aplicar)}", flush=True)
    if not aplicar:
        break
    limite = L + 1
    for m in sorted(aplicar, key=lambda m: -m["pos"]):
        p, a = m["pos"], m["alt"]
        fim = p + (len(a) - 1 if m["tipo"] == "del" else 0)
        assert fim < limite and fim <= L, ("mudanças sobrepostas ou na junção", m)
        if m["tipo"] == "sub":
            seq = seq[:p - 1] + a + seq[p:]
        elif m["tipo"] == "ins":
            seq = seq[:p] + a[1:] + seq[p:]
        else:
            assert seq[p:fim] == a[1:] or set(a[1:]) == {"N"}, m
            seq = seq[:p] + seq[fim:]
        limite = p
    mudancas += aplicar
else:
    raise SystemExit("não convergiu em 6 rodadas")

(O / "Mmer_mitogenoma_v2.fa").write_text(
    ">Mmer_mt_v2 v1 conferida/polida com RNA-seq; repeticao da regiao controle nao polida\n" + seq + "\n")
cols = "rodada pos tipo ref alt dna_alt dna_prof rna_alt rna_prof ont_alt ont_atual ont_prof homopolimero".split()
for nome, linhas, extra in (("mudancas.tsv", mudancas, []), ("recusadas.tsv", recusadas, ["motivo"])):
    with open(O / nome, "w") as f:
        f.write("\t".join(cols + extra) + "\n")
        for m in sorted(linhas, key=lambda m: (m["rodada"], m["pos"])):
            f.write("\t".join(str(m[c]) for c in cols + extra) + "\n")

# apoio da sequência final (pileups da última rodada, que não gerou mudança)
rel = [f"v1 com flancos {len(v1)} pb -> v2 {len(seq)} pb; repetição (não polida) {rep[0]}-{rep[1]}"]
menores = []
fora = [p for p in range(1, len(seq) + 1) if not rep[0] <= p <= rep[1]]
for tec, d_ in (("DNA", dna), ("RNA", rna), ("ONT", ont)):
    prof = sorted(sum(d_[p][1].values()) for p in fora)
    dif = []
    for p in fora:
        r, base, indel = d_[p]
        d = sum(base.values())
        if d < MIN:
            continue
        for a, n in list(base.items()) + list(indel.items()):
            if a in (r, "*"):
                continue
            if n / d > 0.5:
                dif.append(f"{p}:{r}>{a}({n}/{d})")
            if tec == "RNA" and n / d >= 0.15 and d >= 20:
                menores.append((p, r, a, n, d))
    rel.append(f"{tec}{' (só informativo)' if tec == 'DNA' else ''} fora da repetição: profundidade min/mediana/max {prof[0]}/{prof[len(prof) // 2]}/{prof[-1]}; "
               f"posições <{MIN}x: {sum(x < MIN for x in prof)}; posições com maioria diferente: {len(dif)}")
    rel += ["  " + x for x in dif]
sem = [p for p in fora if sum(rna[p][1].values()) < MIN]
blocos = []
for p in sem:
    if blocos and p == blocos[-1][1] + 1:
        blocos[-1][1] = p
    else:
        blocos.append([p, p])
rel.append(f"fora da repetição sem apoio de RNA (<{MIN}x): {len(sem)} posições em {len(blocos)} blocos: "
           + (", ".join(f"{x}-{y}" for x, y in blocos) or "-"))
(O / "sem_rna.bed").write_text("".join(f"Mmer_mt_v2\t{x - 1}\t{y}\n" for x, y in blocos))
for tec, d_ in (("DNA", dna), ("RNA", rna), ("ONT", ont)):
    prof = sorted(sum(d_[p][1].values()) for p in range(rep[0], rep[1] + 1))
    rel.append(f"{tec} na repetição: profundidade min/mediana/max {prof[0]}/{prof[len(prof) // 2]}/{prof[-1]}")
with open(O / "variantes_menores.tsv", "w") as f:
    f.write("pos\tref\talt\tleituras\tprofundidade\tfracao\n")
    for p, r, a, n, d in menores:
        f.write(f"{p}\t{r}\t{a}\t{n}\t{d}\t{n / d:.2f}\n")
rel.append(f"variantes no RNA >=15% fora da repetição: {len(menores)} (variantes_menores.tsv)")
rel.append(f"mudanças aplicadas: {len(mudancas)}; candidatas recusadas: {len(recusadas)}")
(O / "apoio.txt").write_text("\n".join(rel) + "\n")
print("\n".join(rel))
print("49 polir ok")

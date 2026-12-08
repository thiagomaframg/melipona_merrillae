#!/usr/bin/env python3
"""Cópia de 47_curadoria_hic.py para a montagem nova (entrada 65_hic_yahs, saída 67_curadoria; mesmos critérios).
Curadoria conservadora (só quebras) a partir dos contatos Hi-C.

  bin      pares (45/out_JBAT.txt, coordenadas 'assembly') -> matriz de contatos em bins de 50 kb ancorados nos contigs
  calibra  distribuição do escore em adjacências sabidamente verdadeiras (cortes simulados dentro de contigs) e falsas
           (janelas de scaffolds diferentes), por classe de satélite e tamanho de janela -> limiares
  aplica   quebra recursivamente cada scaffold na pior junção reprovada -> AGP + FASTA + log, em duas versões:
           estrita/ (mantém só junções eucromáticas aprovadas) e moderada/ (mantém também junções de satélite aprovadas)

Escore de uma junção = contatos(E,D) / sqrt(contatos(E,E) * contatos(D,D)), E e D = k bins de cada lado (mesmo k nos dois);
a razão cancela diferenças de mapeabilidade (satélite) e de cobertura.
Uso: python3 47_curadoria_hic.py bin|calibra|aplica   (env 'cooler')
"""
import collections
import pathlib
import sys

import numpy as np

P = pathlib.Path.home() / "projetos/asf/seminigra"
IN = P / "65_hic_yahs"
D = P / "67_curadoria"
D.mkdir(exist_ok=True)
BED = D / "satellite_regions.bed"
BIN = 50_000
KS = (2, 5, 10, 20)          # janelas de 100 kb, 250 kb, 500 kb e 1 Mb
CLASSES = ("eucro", "misto", "satelite")


def read_agp(path):
    scaf = collections.OrderedDict()
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if line.startswith("#") or f[4] != "W":
            continue
        assert int(f[6]) == 1, "esperado contig inteiro"
        scaf.setdefault(f[0], []).append((f[5], int(f[7]), f[8]))
    return scaf


# contigs em ordem fixa (do .fai) e deslocamento de cada um na matriz
contigs, length = [], {}
for line in open(IN / "contigs.fa.fai"):
    c, n = line.split()[:2]
    contigs.append(c)
    length[c] = int(n)
nbins = {c: max(1, -(-length[c] // BIN)) for c in contigs}
off, t = {}, 0
for c in contigs:
    off[c] = t
    t += nbins[c]
NB = t


def do_bin():
    import pandas as pd
    # posição de cada contig no eixo 'assembly' da rodada 45
    frag, groups = {}, []
    for line in open(IN / "out_JBAT.assembly"):
        if line.startswith(">"):
            name, idx, n = line[1:].split()
            frag[int(idx)] = (name, int(n))
        elif line.strip():
            groups.append([int(x) for x in line.split()])
    lift = {}
    for line in open(IN / "out_JBAT.liftover.agp"):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 9 and f[4] == "W":
            assert int(f[6]) == 1
            lift[f[0]] = f[5]
    starts, ends, strand, coff = [], [], [], []
    pos = 0
    for g in groups:
        for k in g:
            name, n = frag[abs(k)]
            c = lift[name]
            assert n == length[c], (c, n)
            starts.append(pos)
            ends.append(pos + n)
            strand.append(1 if k > 0 else -1)
            coff.append(off[c])
            pos += n
    starts, ends, strand, coff = map(np.array, (starts, ends, strand, coff))
    m = np.zeros((NB, NB), dtype=np.int32)
    total = 0
    for ch in pd.read_csv(IN / "out_JBAT.txt", sep=r"\s+", header=None, usecols=[2, 6], chunksize=5_000_000):
        idx = []
        for col in (2, 6):
            p = ch[col].to_numpy()
            i = np.clip(np.searchsorted(starts, p, side="right") - 1, 0, len(starts) - 1)
            local = np.where(strand[i] > 0, p - starts[i], ends[i] - 1 - p)
            local = np.clip(local, 0, ends[i] - starts[i] - 1)
            idx.append(coff[i] + local // BIN)
        a, b = np.minimum(*idx), np.maximum(*idx)
        key, cnt = np.unique(a * NB + b, return_counts=True)
        m.ravel()[key] += cnt.astype(np.int32)
        total += len(ch)
        print(f"{total} pares", flush=True)
    d = np.diag(m).copy()
    m += m.T
    m[np.diag_indices(NB)] = d
    np.save(D / "contatos_50kb.npy", m)
    print("ok bin", NB, "bins")


def sat_bins():
    cov = np.zeros(NB)
    size = np.zeros(NB)
    for c in contigs:
        for b in range(nbins[c]):
            size[off[c] + b] = min(BIN, length[c] - b * BIN)
    for line in open(BED):
        c, s, e = line.split()[:3]
        if c not in off:
            continue
        s, e = int(s), min(int(e), length[c])
        for b in range(s // BIN, (e - 1) // BIN + 1):
            cov[off[c] + b] += min(e, (b + 1) * BIN) - max(s, b * BIN)
    return np.minimum(cov, size), size


def seq_bins(parts):
    """lista ordenada de bins (na orientação do scaffold) e índice onde começa cada contig."""
    out, cuts = [], []
    for c, _, o in parts:
        cuts.append(len(out))
        r = range(off[c], off[c] + nbins[c])
        out.extend(r if o == "+" else reversed(r))
    return np.array(out), cuts


class Dados:
    def __init__(self):
        self.m = np.load(D / "contatos_50kb.npy")
        self.cov, self.size = sat_bins()

    def sat(self, bins):
        return self.cov[bins].sum() / self.size[bins].sum()

    def classe(self, left, right):
        a, b = self.sat(left), self.sat(right)
        if a < 0.2 and b < 0.2:
            return "eucro"
        return "satelite" if a >= 0.5 and b >= 0.5 else "misto"

    def score(self, left, right):
        cross = self.m[np.ix_(left, right)].sum(dtype=np.int64)
        dl = self.m[np.ix_(left, left)].sum(dtype=np.int64)
        dr = self.m[np.ix_(right, right)].sum(dtype=np.int64)
        return cross / np.sqrt(dl * dr) if dl and dr else 0.0


def kmax(n_left, n_right):
    ok = [k for k in KS if k <= min(n_left, n_right)]
    return ok[-1] if ok else 0


def do_calibra():
    rng = np.random.default_rng(1)
    X = Dados()
    scaf = read_agp(IN / "yahs_scaffolds_final.agp")
    where = {c: s for s, parts in scaf.items() for c, _, _ in parts}
    res = {}
    for k in KS:
        pos = collections.defaultdict(list)
        # verdadeiros: cortes a cada k bins dentro de cada contig
        for c in contigs:
            for cut in range(k, nbins[c] - k, k):
                left = np.arange(off[c] + cut - k, off[c] + cut)
                right = left + k
                pos[X.classe(left, right)].append(X.score(left, right))
        # falsos: pares de janelas de scaffolds diferentes, sorteados
        win = collections.defaultdict(list)
        for c in contigs:
            for s in range(0, nbins[c] - k + 1, k):
                w = np.arange(off[c] + s, off[c] + s + k)
                f = X.sat(w)
                win["eucro" if f < 0.2 else "satelite" if f >= 0.5 else "meio"].append((where[c], w))
        todas = [x for v in win.values() for x in v]
        neg = collections.defaultdict(list)
        pools = {"eucro": (win["eucro"], win["eucro"]), "satelite": (win["satelite"], win["satelite"]), "misto": (todas, todas)}
        for cl, (A, B) in pools.items():
            tent = 0
            while A and B and len(neg[cl]) < 20000 and tent < 400000:
                tent += 1
                a, b = A[rng.integers(len(A))], B[rng.integers(len(B))]
                if a[0] == b[0] or X.classe(a[1], b[1]) != cl:
                    continue
                neg[cl].append(X.score(a[1], b[1]))
        # próximos mas não adjacentes: mesmo contig, separados por um vão conhecido
        near = collections.defaultdict(list)
        for gap in (10, 20, 40):          # 0,5, 1 e 2 Mb
            for c in contigs:
                for s0 in range(0, nbins[c] - 2 * k - gap, k):
                    left = np.arange(off[c] + s0, off[c] + s0 + k)
                    right = left + k + gap
                    near[(X.classe(left, right), gap)].append(X.score(left, right))
        for cl in CLASSES:
            res[(k, cl)] = (np.array(pos[cl]), np.array(neg[cl]), {g: np.array(near[(cl, g)]) for g in (10, 20, 40)})
    with open(D / "calibracao.tsv", "w") as out:
        out.write("janela_kb\tclasse\tn_verdadeiros\tn_falsos\tAUC\tverd_p01\tverd_mediana\tfalso_mediana\tfalso_p99\tlimiar\tfrac_verdadeiros_acima\tfrac_falsos_acima\tacima_a_0.5Mb\tacima_a_1Mb\tacima_a_2Mb\n")
        for (k, cl), (p, n, near) in res.items():
            if len(p) < 30 or len(n) < 500:
                out.write(f"{k * 50}\t{cl}\t{len(p)}\t{len(n)}\t" + "\t".join(["NA"] * 11) + "\n")
                continue
            ns = np.sort(n)
            auc = ((np.searchsorted(ns, p, "left") + np.searchsorted(ns, p, "right")) / 2).mean() / len(ns)
            thr = max(np.quantile(n, 0.99), np.quantile(p, 0.01))   # o mais estrito dos dois
            perto = "\t".join(f"{(v > thr).mean():.3f}({len(v)})" if len(v) >= 20 else "NA" for v in near.values())
            out.write(f"{k * 50}\t{cl}\t{len(p)}\t{len(n)}\t{auc:.3f}\t{np.quantile(p, .01):.4f}\t{np.median(p):.4f}\t{np.median(n):.4f}\t"
                      f"{np.quantile(n, .99):.4f}\t{thr:.4f}\t{(p > thr).mean():.3f}\t{(n > thr).mean():.3f}\t{perto}\n")
    print(open(D / "calibracao.tsv").read())


KCUR = 5  # na curadoria a janela vai até 250 kb: janelas maiores deixam passar vizinhos próximos não adjacentes


def limiares():
    out = {}
    for line in open(D / "calibracao.tsv").read().splitlines()[1:]:
        f = line.split("\t")
        out[(int(f[0]) // 50, f[1])] = float(f[9])
    return out


def avalia(X, T, parts):
    """para cada junção do bloco: (índice, classe, k, escore, limiar)."""
    bins, cuts = seq_bins(parts)
    for j in range(1, len(parts)):
        x = cuts[j]
        k = min(kmax(x, len(bins) - x), KCUR)
        if k == 0:
            yield j, "curta", 0, float("nan"), float("nan")
            continue
        left, right = bins[x - k:x], bins[x:x + k]
        cl = X.classe(left, right)
        yield j, cl, k, X.score(left, right), T[(k, cl)]


def quebra(X, T, parts, modo, origem, log):
    """quebra recursivamente na pior junção reprovada. 'moderada': reprova escore < limiar ou lado < 100 kb.
    'estrita': além disso reprova toda junção que envolva satélite (classe não validável)."""
    falhas = []
    for j, cl, k, sc, thr in avalia(X, T, parts):
        if cl == "curta":
            falhas.append((0, -1.0, j, cl, k, sc, thr, "lado < 100 kb: sem como avaliar"))
        elif sc < thr:
            falhas.append((1, sc / thr, j, cl, k, sc, thr, "contato abaixo do limiar"))
        elif modo == "estrita" and cl != "eucro":
            falhas.append((2, sc / thr, j, cl, k, sc, thr, "envolve satélite: adjacência não validável"))
    if not falhas:
        return [parts]
    # ordem: reprovadas no limiar (pior primeiro), depois as de satélite, por último os lados curtos
    falhas.sort(key=lambda f: ({1: 0, 2: 1, 0: 2}[f[0]], f[1]))
    _, _, j, cl, k, sc, thr, motivo = falhas[0]
    log.append((origem, parts[j - 1][0], parts[j][0], cl, k * 50, sc, thr, motivo))
    return quebra(X, T, parts[:j], modo, origem, log) + quebra(X, T, parts[j:], modo, origem, log)


def rc(seq):
    return seq[::-1].translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf)
    return seqs


def manuais(modo):
    f = D / "quebras_manuais.tsv"
    if not f.exists():
        return {}
    linhas = [l.split("\t") for l in f.read_text().splitlines()[1:] if l.strip()]
    return {frozenset((a, b)): motivo for v, a, b, motivo in linhas if v == modo}


def do_aplica():
    import sys as _s
    sys.setrecursionlimit(20000)
    X, T = Dados(), limiares()
    scaf = read_agp(IN / "yahs_scaffolds_final.agp")
    seqs = read_fasta(IN / "contigs.fa")
    for modo in ("estrita", "moderada"):
        out = D / modo
        out.mkdir(exist_ok=True)
        log, blocos = [], []
        man = manuais(modo)
        for nome, parts in scaf.items():
            for b in quebra(X, T, parts, modo, nome, log):
                # quebras manuais (47_curadoria_C/quebras_manuais.tsv), aplicadas depois das automáticas
                ini = 0
                for j in range(1, len(b)):
                    par = frozenset((b[j - 1][0], b[j][0]))
                    if par in man:
                        log.append((nome, b[j - 1][0], b[j][0], "manual", 0, float("nan"), float("nan"), man.pop(par)))
                        blocos.append((nome, b[ini:j]))
                        ini = j
                blocos.append((nome, b[ini:]))
        assert not man, f"quebra manual sem junção correspondente: {man}"
        tam = lambda b: sum(n for _, n, _ in b[1]) + 100 * (len(b[1]) - 1)
        blocos.sort(key=tam, reverse=True)
        with open(out / "curado.agp", "w") as agp, open(out / "curado.fa", "w") as fa, open(out / "origem_scaffolds.tsv", "w") as org:
            org.write("scaffold_curado\tbp\tcontigs\tscaffold_na_rodada_45\n")
            for i, (nome, parts) in enumerate(blocos, 1):
                sid, pos, comp, chunks = f"scaffold_{i}", 0, 0, []
                for n, (c, L, o) in enumerate(parts):
                    if n:
                        comp += 1
                        agp.write(f"{sid}\t{pos + 1}\t{pos + 100}\t{comp}\tU\t100\tscaffold\tyes\tproximity_ligation\n")
                        pos += 100
                        chunks.append("N" * 100)
                    comp += 1
                    agp.write(f"{sid}\t{pos + 1}\t{pos + L}\t{comp}\tW\t{c}\t1\t{L}\t{o}\n")
                    pos += L
                    assert len(seqs[c]) == L
                    chunks.append(seqs[c] if o == "+" else rc(seqs[c]))
                s_ = "".join(chunks)
                fa.write(f">{sid}\n" + "\n".join(s_[x:x + 80] for x in range(0, len(s_), 80)) + "\n")
                org.write(f"{sid}\t{pos}\t{len(parts)}\t{nome}\n")
        with open(out / "quebras.tsv", "w") as q:
            q.write("scaffold_rodada_45\tcontig_esq\tcontig_dir\tclasse\tjanela_kb\tescore\tlimiar\tmotivo\n")
            for r in log:
                q.write("\t".join(f"{v:.4f}" if isinstance(v, float) else str(v) for v in r) + "\n")
        # conferência: todos os contigs presentes uma única vez
        usados = collections.Counter(c for _, p in blocos for c, _, _ in p)
        assert set(usados) == set(contigs) and max(usados.values()) == 1
        L = sorted((tam(b) for b in blocos), reverse=True)
        ac = np.cumsum(L)
        n50 = L[int(np.searchsorted(ac, ac[-1] * .5))]
        n90 = L[int(np.searchsorted(ac, ac[-1] * .9))]
        por_motivo = collections.Counter(r[7] for r in log)
        em_multi = sum(tam(b) for b in blocos if len(b[1]) > 1)
        print(f"== {modo}: {len(log)} quebras -> {len(blocos)} scaffolds; N50 {n50 / 1e6:.2f} Mb; N90 {n90 / 1e6:.2f} Mb; maior {L[0] / 1e6:.2f} Mb; "
              f"{em_multi / 1e6:.0f} Mb em scaffolds com 2+ contigs")
        for m_, n_ in por_motivo.most_common():
            print(f"   {n_:5d}  {m_}")
        print("   10 maiores:", ", ".join(f"{tam(b) / 1e6:.1f} Mb ({len(b[1])} ctg, de {b[0]})" for b in blocos[:10]))


if __name__ == "__main__":
    {"bin": do_bin, "calibra": do_calibra, "aplica": do_aplica}[sys.argv[1]]()

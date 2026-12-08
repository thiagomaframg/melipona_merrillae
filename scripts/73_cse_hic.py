#!/usr/bin/env python3
"""Contatos Hi-C ao redor dos 4 CSE do CRAQ fora de satélite (scaffold_1, 7 e 14 da 69_final). Só leitura.

extrai  lê 69_final/out_JBAT.txt ('juicer pre -a' do yahs.bin) e guarda em 73_cse_hic/pares.npz os pares com ao menos
        uma ponta nesses scaffolds (posição local + scaffold/posição da outra ponta)
testa   continuidade: escore = pares(E,D) / sqrt(pares(E,E) * pares(D,D)), E e D = W pb de cada lado, comparado com o
        mesmo escore em posições de controle (a cada 25 kb) do mesmo scaffold; parceiros dos trechos terminais; figuras
Uso: python -I -B 73_cse_hic.py extrai|testa   (env 'cooler')
"""
import pathlib
import sys

import numpy as np

P = pathlib.Path.home() / "projetos/asf/seminigra"
D = P / "73_cse_hic"
ALVOS = [1, 7, 14]


def montagem():
    frag, nomes, ini, fim = {}, [], [], []
    pos = 0
    for line in open(P / "69_final/out_JBAT.assembly"):
        if line.startswith(">"):
            name, idx, n = line[1:].split()
            frag[int(idx)] = int(n)
        elif line.strip():
            tam = sum(frag[abs(int(x))] for x in line.split())
            nomes.append(f"scaffold_{len(nomes) + 1}")
            ini.append(pos)
            pos += tam
            fim.append(pos)
    return nomes, np.array(ini), np.array(fim)


def extrai():
    import pandas as pd
    nomes, ini, fim = montagem()
    fai = {l.split()[0]: int(l.split()[1]) for l in open(P / "69_final/curado.fa.fai")}
    for k in ALVOS:                      # scaffolds de um só contig: coordenada local = coordenada do scaffold
        assert fim[k - 1] - ini[k - 1] == fai[f"scaffold_{k}"], k
    guarda = {k: [] for k in ALVOS}
    total = 0
    for ch in pd.read_csv(P / "69_final/out_JBAT.txt", sep=r"\s+", header=None, usecols=[2, 6], chunksize=5_000_000):
        x, y = ch[2].to_numpy(), ch[6].to_numpy()
        for k in ALVOS:
            s, e = ini[k - 1], fim[k - 1]
            for a, b, so_fora in ((x, y, False), (y, x, True)):
                ok = (a >= s) & (a < e)
                if so_fora:              # pares com as duas pontas dentro já entraram na primeira passada
                    ok &= ~((b >= s) & (b < e))
                o = b[ok]
                j = np.searchsorted(ini, o, side="right") - 1
                guarda[k].append(np.stack([a[ok] - s, j + 1, o - ini[j]]))
        total += len(ch)
    np.savez(D / "pares.npz", total=total, **{f"s{k}": np.concatenate(v, axis=1) for k, v in guarda.items()})
    print("pares lidos:", total, {k: sum(x.shape[1] for x in v) for k, v in guarda.items()})


def testa():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    nomes, ini, fim = montagem()
    z = np.load(D / "pares.npz")
    cis = {}
    for k in ALVOS:
        a, j, b = z[f"s{k}"]
        m = j == k
        lo, hi = np.minimum(a[m], b[m]), np.maximum(a[m], b[m])
        o = np.argsort(lo, kind="stable")
        cis[k] = (lo[o], hi[o])
    L = {k: int(fim[k - 1] - ini[k - 1]) for k in ALVOS}

    def conta(k, a0, a1, b0, b1):        # pares com a menor ponta em [a0,a1) e a maior em [b0,b1)
        lo, hi = cis[k]
        i, j = np.searchsorted(lo, [a0, a1])
        h = hi[i:j]
        return int(((h >= b0) & (h < b1)).sum())

    def escore(k, p, q, w):              # lados [p-w,p) e [q,q+w)
        e, d, x = conta(k, p - w, p, p - w, p), conta(k, q, q + w, q, q + w), conta(k, p - w, p, q, q + w)
        return (x / np.sqrt(e * d) if e and d else np.nan), e, d, x

    pontos = [(1, 24805224), (7, 17568563), (14, 2697799), (14, 2893432)]
    saida = open(D / "continuidade.tsv", "w")
    saida.write("teste\tscaffold\tpos_esq\tpos_dir\tjanela_kb\tpares_esq\tpares_dir\tpares_cruzando\tescore\t"
                "controle_n\tcontrole_p01\tcontrole_mediana\tpercentil_no_controle\n")

    def registra(nome, k, p, q, w):
        gap = q - p
        sc, e, d, x = escore(k, p, q, w)
        ctr = []
        for c in range(w, L[k] - w - gap, 25_000):
            if any(abs(c - pt) < w + 25_000 for s, pt in pontos if s == k):
                continue
            v, ce, cd, _ = escore(k, c, c + gap, w)
            if ce >= 200 and cd >= 200:
                ctr.append(v)
        ctr = np.array(ctr)
        linha = [nome, f"scaffold_{k}", p, q, w // 1000, e, d, x, f"{sc:.4f}", len(ctr)]
        linha += ([f"{np.quantile(ctr, .01):.4f}", f"{np.median(ctr):.4f}", f"{100 * (ctr < sc).mean():.1f}"]
                  if len(ctr) >= 20 else ["NA"] * 3)
        saida.write("\t".join(map(str, linha)) + "\n")

    for k, p in pontos:
        for w in (25_000, 50_000, 100_000, 250_000, 500_000):
            if p - w >= 0 and p + w <= L[k]:
                registra("ponto", k, p, p, w)
            elif w <= p and L[k] - p >= 25_000 and w <= 100_000 < L[k] - p + 100_000 and w > L[k] - p:
                pass
    for w in (50_000, 100_000, 250_000, 500_000):   # flancos da região sem MAPQ do scaffold_14
        registra("flancos_2,30-3,00", 14, 2_300_000, 3_000_000, w)
    saida.close()

    with open(D / "falsos_scaffold14.tsv", "w") as o:     # referência negativa: flanco do scaffold_14 x outros scaffolds
        o.write("janela_kb\tn\tmediana\tp99\tmaximo\n")
        a, j, b = z["s14"]
        rng = np.random.default_rng(1)
        for w in (50_000, 100_000, 250_000, 500_000):
            e = conta(14, 2_300_000 - w, 2_300_000, 2_300_000 - w, 2_300_000)
            sel = (a >= 2_300_000 - w) & (a < 2_300_000)
            v = []
            for k in (1, 7):
                d_lo, d_hi = cis[k]
                m = sel & (j == k)
                bb = b[m]
                for c in rng.integers(0, L[k] - w, 400):
                    d = conta(k, c, c + w, c, c + w)
                    if d >= 200:
                        v.append(((bb >= c) & (bb < c + w)).sum() / np.sqrt(e * d))
            o.write(f"{w // 1000}\t{len(v)}\t{np.median(v):.5f}\t{np.quantile(v, .99):.5f}\t{max(v):.5f}\n")

    def pontas(k):       # pares internos ao scaffold são guardados uma só vez: espelha para contar as duas pontas
        a, j, b = z[f"s{k}"]
        m = j == k
        return np.concatenate([a, b[m]]), np.concatenate([j, j[m]]), np.concatenate([b, a[m]])

    with open(D / "parceiros.tsv", "w") as o:             # para onde vão os contatos de cada trecho
        o.write("trecho\tscaffold\tini\tfim\tpares\tpct_mesmo_scaffold\tpct_a_ate_1Mb_fora_do_trecho\t"
                "maiores_outros(scaffold:pct)\n")
        trechos = [("cauda_s1", 1, 24805224, L[1]), ("antes_s1", 1, 24805224 - (L[1] - 24805224), 24805224),
                   ("cauda_s7", 7, 17568563, L[7]), ("antes_s7", 7, 17568563 - (L[7] - 17568563), 17568563),
                   ("entre_s14", 14, 2697799, 2893432), ("controle_ponta_s14", 14, L[14] - 500_000, L[14])]
        for nome, k, s, e in trechos:
            a, j, b = pontas(k)
            m = (a >= s) & (a < e) & ~((j == k) & (b >= s) & (b < e))   # exclui pares internos ao trecho
            n = int(m.sum())
            mesmo = (j[m] == k)
            perto = mesmo & (b[m] >= s - 1_000_000) & (b[m] < e + 1_000_000)
            ids, c = np.unique(j[m][~mesmo], return_counts=True)
            top = "; ".join(f"scaffold_{i}:{100 * v / max(n, 1):.1f}" for v, i in sorted(zip(c, ids), reverse=True)[:5])
            o.write(f"{nome}\tscaffold_{k}\t{s}\t{e}\t{n}\t{100 * mesmo.sum() / max(n, 1):.1f}\t"
                    f"{100 * perto.sum() / max(n, 1):.1f}\t{top}\n")

    # figuras: matriz + escore local (janela 50 kb)
    quadros = [(1, 24_200_000, L[1], 5_000, [24805224], "scaffold_1"),
               (7, 17_150_000, L[7], 5_000, [17568563], "scaffold_7"),
               (14, 1_800_000, 3_600_000, 10_000, [2697799, 2893432], "scaffold_14")]
    fig = plt.figure(figsize=(21, 9.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[5, 1.2], hspace=0.12, wspace=0.18)
    for col, (k, s, e, res, pts, nome) in enumerate(quadros):
        n = (e - s - 1) // res + 1
        lo, hi = cis[k]
        m = (lo >= s) & (hi < e)
        M = np.zeros((n, n))
        np.add.at(M, ((lo[m] - s) // res, (hi[m] - s) // res), 1)
        M = M + np.triu(M, 1).T
        ax, a1 = fig.add_subplot(gs[0, col]), fig.add_subplot(gs[1, col])
        ext = (s / 1e6, (s + n * res) / 1e6)
        ax.imshow(M + 1, cmap="magma_r", norm=LogNorm(1, max(10, np.percentile(M[M > 0], 99.3))),
                  extent=(*ext, ext[1], ext[0]), interpolation="nearest", aspect="auto")
        ax.set_title(f"{nome} ({res // 1000} kb)")
        w = 50_000
        xs = np.arange(max(s, w), min(e, L[k] - w) + 1, res)
        ys = [escore(k, x, x, w)[0] for x in xs]
        a1.plot(xs / 1e6, ys, color="#222222", lw=0.9)
        a1.set_xlim(*ext)
        ax.set_xlim(*ext)
        ax.set_ylim(ext[1], ext[0])
        a1.set_ylabel("continuidade (50 kb)", fontsize=8)
        a1.set_xlabel("Mb")
        for pt in pts:
            ax.axvline(pt / 1e6, color="#1f9fbf", lw=0.9, ls="--")
            ax.axhline(pt / 1e6, color="#1f9fbf", lw=0.9, ls="--")
            a1.axvline(pt / 1e6, color="#1f9fbf", lw=0.9, ls="--")
    fig.suptitle("Hi-C (pares do yahs.bin) ao redor dos CSE do CRAQ fora de satélite; tracejado azul = ponto apontado",
                 y=0.94)
    fig.savefig(D / "mapa_pontos.png", dpi=110, bbox_inches="tight")
    print("ok")


if __name__ == "__main__":
    {"extrai": extrai, "testa": testa}[sys.argv[1]]()

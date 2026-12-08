#!/usr/bin/env python3
# Derivado de 78_figura_satelites.py: painéis (A)-(C), grafia americana, saída TIFF em 89_manuscrito/.
"""Figura 1 de M. merrillae (composição e arquitetura dos satélites), nos moldes da Figure1_composition_and_architecture
da capixaba. A: composição do genoma (75_final/repeticoes/categorias.tsv e repeats/tabelas/classes.tsv).
B: unidade de 395 pb do MmerSat02-196 (scripts/78_dimero_sat02.py + blastn/needle em 78_satelites_figura/).
C: MmerSat01-2453 (auto-blastn, needle e RepeatMasker/Dfam do consenso). Valores de B e C vêm das análises de 02/12/2026
(constantes abaixo, com a origem de cada uma)."""
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib import font_manager as fm

def r2(x): return f'{x + 1e-9:.2f}'

P = '/home/thiagomafra/projetos/asf/seminigra/'
OUT = P + '89_manuscrito/figuras/'
for f in ('Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans'):
    if any(f == x.name for x in fm.fontManager.ttflist):
        plt.rcParams['font.family'] = f
        break
plt.rcParams['hatch.linewidth'] = 1.1

BLUE, ORANGE, PURPLE, GREY, TEAL, PALE = '#3b7dd8', '#e8a33d', '#8660a8', '#9a9a9a', '#3aa6a0', '#f3d29a'

# ---- A: composição (% do genoma de 870.892.031 pb, 75_final) ----
cls = {}
with open(P + '75_final/repeats/tabelas/classes.tsv') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        cls[(r['categoria'], r['classe'])] = float(r['pct_genoma'])
cat = {r['categoria']: float(r['pct_scaffolds']) for r in csv.DictReader(open(P + '75_final/repeticoes/categorias.tsv'), delimiter='\t')}
sat01 = cls[('Satélite', 'MmerSat01')]
sat02 = cls[('Satélite', 'MmerSat02')]
sat_other = cat['Satélite'] - sat01 - sat02            # MmerSat03, MmerSat04 e "Satellite" genérico
intra = cat['Intra-array (associado a satélite)']
numt = cat['Origem mitocondrial (NUMT)']
inter = sum(cat[k] for k in ('SINE', 'LINE', 'LTR', 'Transposons de DNA', 'Rolling circle', 'Não classificados', 'RNAs (rRNA e outros)'))
simple = cat['Repetições simples'] + cat['Baixa complexidade']
unm = cat['Não anotado (inclui lacunas)']
masked = cat['Total repetitivo (sem organela)']
GENOME_MB = 870.892031

# ---- B: unidade de 395 pb do MmerSat02 (consenso de 2.459 janelas refaseadas; blastn vs MmerSat02-196) ----
B = dict(unit=395, a=188, a_id=86.7, b=198, b_id=84.8, rest=9, ab_id=65.2, spacing395=18911)
# ---- C: MmerSat01-2453 (auto-blastn: 68-1114 x 1318-2333; needle A vs B; Dfam/RepeatMasker) ----
C = dict(unit=2453, flank=67, a0=68, a1=1244, b0=1318, b1=2453, ab_id=62.7,
         gypsy=[(1016, 1254), (2207, 2452)])

W, H = 1876, 1490
fig = plt.figure(figsize=(W / 150, H / 150), dpi=150)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off')
X0, X1 = 156, 1616
LW = 0.9


def T(x, y, s, size=17, weight='normal', ha='left', va='center', color='#1a1a1a'):
    ax.text(x, y, s, fontsize=size, fontweight=weight, ha=ha, va=va, color=color)


def bar(y0, h, segs, total, lab=None):
    """segs: lista (início, fim, cor, hatch, rótulo, negrito) em unidades de `total`; barra de X0 a X1 com cantos arredondados."""
    sc = (X1 - X0) / total
    clip = FancyBboxPatch((X0, y0), X1 - X0, h, boxstyle='round,pad=0,rounding_size=12', fc='none', ec='none')
    ax.add_patch(clip)
    for s, e, col, hatch, label, bold in segs:
        r = Rectangle((X0 + s * sc, y0), (e - s) * sc, h, fc=col, ec='black' if hatch is None else 'black', lw=LW,
                      hatch=hatch)
        ax.add_patch(r); r.set_clip_path(clip)
        if label:
            T(X0 + (s + e) / 2 * sc, y0 + h / 2, label, 19, 'bold' if bold else 'normal', 'center')
    ax.add_patch(FancyBboxPatch((X0, y0), X1 - X0, h, boxstyle='round,pad=0,rounding_size=12', fc='none', ec='black', lw=LW))
    return sc


def swatch(x, y, col, hatch=None, dots=False):
    r = FancyBboxPatch((x, y - 13), 26, 26, boxstyle='round,pad=0,rounding_size=4', fc=col, ec='black', lw=LW, hatch=hatch)
    ax.add_patch(r)


def sep(y): ax.plot([52, 1824], [y, y], color='#d9d9d9', lw=2.2)


# ================= A =================
T(52, 62, '(A)', 25, 'bold')
T(156, 78, f'Genome composition · {GENOME_MB:,.1f} Mb · {r2(masked)}% masked', 17.5)
segA = []; acc = 0
for pct, col, hatch, lab, bold in ((sat01, BLUE, None, 'MmerSat01', True), (sat02, ORANGE, None, 'MmerSat02', False),
                                   (intra, ORANGE, '//', None, False), (sat_other, PALE, None, None, False),
                                   (numt, TEAL, None, None, False), (inter, PURPLE, None, None, False),
                                   (simple, GREY, None, None, False), (unm, 'white', None, 'Unmasked', False)):
    segA.append((acc, acc + pct, col, hatch, lab, bold)); acc += pct
bar(109, 120, segA, acc)
rows = [(BLUE, None, f'MmerSat01-2453 · {r2(sat01)}%', PURPLE, None, f'Interspersed repeats and rRNA · {r2(inter)}%'),
        (ORANGE, None, f'MmerSat02-196 · {r2(sat02)}%', GREY, None, f'Simple / low complexity · {r2(simple)}%'),
        (ORANGE, '//', f'Intra-array structure · {r2(intra)}%', TEAL, None, f'Mitochondrial insertions (NUMT) · {r2(numt)}%'),
        (PALE, None, f'Other satellites (MmerSat03/04) · {r2(sat_other)}%', 'white', None, f'Unmasked · {r2(unm)}%')]
for i, (c1, h1, t1, c2, h2, t2) in enumerate(rows):
    y = 289 + 57 * i
    swatch(156, y, c1, h1); T(201, y, t1, 17.5)
    swatch(912, y, c2, h2); T(957, y, t2, 17.5)
D = 57   # deslocamento das demais seções (4ª linha da legenda)
sep(500 + D)

# ================= B =================
T(52, 563 + D, '(B)', 25, 'bold')
T(156, 579 + D, f'MmerSat02 · {B["unit"]} bp repeat unit · localized divergence', 17.5)
a, b, r = B['a'], B['b'], B['rest']
sc = bar(609 + D, 100, [(0, a, ORANGE, None, 'Monomer A', True), (a, a + b, ORANGE, None, 'Monomer B', False),
                        (a + b, B['unit'], ORANGE, '//', None, False)], B['unit'])
T(X0 + a / 2 * sc, 751 + D, f'{a} bp · {B["a_id"]:.1f}%', 17.5, ha='center')
T(X0 + (a + b / 2) * sc, 751 + D, f'{b} bp · {B["b_id"]:.1f}%', 17.5, ha='center')
T(X0 + (a + b + r / 2) * sc, 751 + D, f'~{r} bp', 17.5, ha='center')
T(156, 813 + D, f'{B["ab_id"]:.1f}% between monomers · fixed breakpoint · higher-order phase detected', 17.5)
sep(875 + D)

# ================= C =================
T(52, 938 + D, '(C)', 25, 'bold')
T(156, 954 + D, f'MmerSat01 · {C["unit"]:,} bp repeat unit · distributed divergence', 17.5)
la, lb = C['a1'] - C['a0'] + 1, C['b1'] - C['b0'] + 1
sc = bar(984 + D, 100, [(0, C['a0'] - 1, GREY, None, None, False), (C['a0'] - 1, C['a1'], BLUE, None, 'Monomer A', True),
                        (C['a1'], C['b0'] - 1, GREY, None, None, False), (C['b0'] - 1, C['b1'], BLUE, None, 'Monomer B', False)],
         C['unit'])
for g0, g1 in C['gypsy']:
    ax.add_patch(FancyBboxPatch((X0 + g0 * sc, 1104 + D), (g1 - g0) * sc, 34, boxstyle='round,pad=0,rounding_size=5',
                                fc=PURPLE, ec='black', lw=LW, hatch='..'))
T(X0 + (C['a0'] - 1 + C['a1']) / 2 * sc, 1183 + D, f'~{la:,} bp · inferred', 17.5, ha='center')
T(X0 + (C['b0'] - 1 + C['b1']) / 2 * sc, 1183 + D, f'~{lb:,} bp · inferred', 17.5, ha='center')
T(156, 1245 + D, f'{C["ab_id"]:.1f}% between monomers · no phase detected · two Gypsy-homologous segments', 17.5)
sep(1307 + D)

# ================= legenda inferior =================
y = 1365 + D
swatch(156, y, ORANGE, '//'); T(201, y, 'Not recognized by monomer consensus', 16)
swatch(820, y, GREY); T(865, y, 'Outside the inferred monomers', 16)
swatch(1385, y, PURPLE, '..'); T(1430, y, 'Gypsy-homologous segment', 16)


import io
from PIL import Image


def salva_tiff(fig, destino, dpi_render, **kw):
    """Rasteriza o vetor no tamanho final e grava TIFF RGB, LZW, marcado com 300 dpi."""
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi_render, facecolor='white', **kw)
    buf.seek(0)
    im = Image.open(buf).convert('RGB')
    im.save(destino, compression='tiff_lzw', dpi=(300, 300))
    print(destino, im.size)
salva_tiff(fig, OUT + 'Figure_satellites_composition_architecture.tif', 2128 * 150 / W)
print('A:', dict(sat01=sat01, sat02=sat02, intra=intra, other=sat_other, numt=numt, inter=inter, simple=simple, unm=unm,
              soma=sat01 + sat02 + intra + sat_other + numt + inter + simple + unm, mascarado=masked))

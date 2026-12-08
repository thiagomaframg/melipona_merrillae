#!/usr/bin/env python3
"""Figura dos satélites de M. merrillae, versão 2 (arquitetura própria, diferente da Figure 1 da capixaba).
A: rosca da composição do genoma (75_final/repeticoes/categorias.tsv e repeats/tabelas/classes.tsv).
B: mapa circular da unidade de 395 pb do MmerSat02 (conservação por posição de 2.459 janelas refaseadas, fita de homologia
   A-B do auto-blastn) + histograma de espaçamentos entre cópias consecutivas (sat_hits.tsv).
C: diagrama de arcos de auto-homologia do MmerSat01-2453 (auto-blastn), trilha Gypsy (RepeatMasker/Dfam) e perfil de
   identidade A vs B (needle). Entradas em 78_satelites_figura/ (análises de 02/12/2026)."""
import csv, math, subprocess
from collections import Counter, defaultdict
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle, FancyBboxPatch, Circle
from matplotlib import font_manager as fm

P = '/home/thiagomafra/projetos/asf/seminigra/'
O = P + '78_satelites_figura/'
for f in ('Lato', 'Noto Sans', 'Carlito', 'DejaVu Sans'):
    if any(f == x.name for x in fm.fontManager.ttflist):
        plt.rcParams['font.family'] = f
        break
plt.rcParams['hatch.linewidth'] = 1.0

# paleta nova (sem azul/laranja/roxo/cinza da figura da capixaba)
C_S1, C_S1L = '#B3205A', '#E58AA9'        # MmerSat01: framboesa (escuro/claro)
C_S2, C_S2L = '#0B6E6E', '#6FBFB5'        # MmerSat02: verde-petróleo
C_MINT = '#BFE3D6'                        # outros satélites
C_NUMT = '#F2A900'                        # inserções mitocondriais: âmbar
C_INTER = '#27324D'                       # interspersas: azul-ardósia
C_SIMPLE = '#CDBE9F'                      # simples/baixa complexidade: areia
C_UNM = '#F1EEE6'                         # sem máscara
C_GYP = '#6B7F1E'                         # Gypsy: oliva
C_NEUT = '#B9B6C6'                        # fora dos monômeros
INK = '#1b1f2a'

# ---------------- dados ----------------
def r2(x): return f'{x + 1e-9:.2f}'
cls = {}
for r in csv.DictReader(open(P + '75_final/repeats/tabelas/classes.tsv'), delimiter='\t'):
    cls[(r['categoria'], r['classe'])] = float(r['pct_genoma'])
cat = {r['categoria']: float(r['pct_scaffolds']) for r in csv.DictReader(open(P + '75_final/repeticoes/categorias.tsv'), delimiter='\t')}
GENOME_MB = 870.892031
sat01, sat02 = cls[('Satélite', 'MmerSat01')], cls[('Satélite', 'MmerSat02')]
other = cat['Satélite'] - sat01 - sat02
intra = cat['Intra-array (associado a satélite)']
numt = cat['Origem mitocondrial (NUMT)']
inter = sum(cat[k] for k in ('SINE', 'LINE', 'LTR', 'Transposons de DNA', 'Rolling circle', 'Não classificados', 'RNAs (rRNA e outros)'))
simple = cat['Repetições simples'] + cat['Baixa complexidade']
unm = cat['Não anotado (inclui lacunas)']
masked = cat['Total repetitivo (sem organela)']

# B: unidade de 395 pb (consenso refaseado; blastn vs MmerSat02-196; needle A vs B)
cons = [float(l.split('\t')[2]) for l in open(O + 'conservation395.tsv').read().splitlines()[1:]]
UNIT, A_END, B_END = 395, 188, 386            # A = 1-188 (86,7% ao consenso de 196 pb); B = 189-386 (84,8%)
RIB = ((1, 141), (198, 338), 75.2)            # HSP A-B do auto-blastn da unidade (75,2%)
AB_ID_B = 65.2
# C: MmerSat01-2453
L1 = 2453
DOM = dict(flank=(1, 67), A=(68, 1244), link=(1245, 1317), B=(1318, 2453))
HSP = [((68, 1114), (1318, 2333), 64.6), ((437, 1244), (1671, 2444), 66.5), ((1148, 1332), (2227, 2393), 68.3)]  # auto-blastn
GYP = [((1016, 1254), 'Gypsy1-I_Dmoj', 23.0), ((2207, 2452), 'Gypsy6-I_Dmoj', 20.9)]                           # Dfam
AB_ID_C = 62.7

def fa(f): return ''.join(l.strip() for l in open(f) if not l.startswith('>'))
def needle_profile(a, b, win):
    open(O + '_a.fa', 'w').write('>a\n' + a + '\n'); open(O + '_b.fa', 'w').write('>b\n' + b + '\n')
    subprocess.run(['needle', '-asequence', O + '_a.fa', '-bsequence', O + '_b.fa', '-gapopen', '10', '-gapextend', '0.5',
                    '-outfile', O + '_o.aln', '-aformat', 'fasta', '-auto'], check=True, capture_output=True)
    s = []
    for l in open(O + '_o.aln'):
        if l.startswith('>'): s.append([])
        else: s[-1].append(l.strip())
    A, B = ''.join(s[0]), ''.join(s[1]); pa = 0; buf = []; out = []
    for x, y in zip(A, B):
        if x != '-': pa += 1
        buf.append(1 if x == y and x != '-' else 0)
        if x != '-' and pa % win == 0: out.append((pa - win / 2, 100 * sum(buf) / len(buf))); buf = []
    return out
seq1 = fa(O + 'Sat01.fa')
prof1 = needle_profile(seq1[DOM['A'][0] - 1:DOM['A'][1]], seq1[DOM['B'][0] - 1:], 100)

# espaçamentos entre inícios consecutivos (mesma fita) do MmerSat02
h = defaultdict(list)
for l in open(O + 'sat_hits.tsv'):
    f = l.rstrip('\n').split('\t')
    if f[4] == 'MmerSat02-196': h[(f[0], f[3])].append(int(f[1]))
sp = Counter()
for v in h.values():
    v.sort()
    for a, b in zip(v, v[1:]): sp[b - a] += 1

# ---------------- desenho ----------------
W, H, DPI = 2400, 1700, 200
fig = plt.figure(figsize=(W / DPI, H / DPI), dpi=DPI)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off')

def T(x, y, s, size=11, weight='normal', ha='left', va='center', color=INK, **k):
    return ax.text(x, y, s, fontsize=size, fontweight=weight, ha=ha, va=va, color=color, **k)

def tag(x, y, letter):
    ax.add_patch(Circle((x, y), 26, fc=INK, ec='none')); T(x, y + 1, letter, 15, 'bold', 'center', color='white')

def arcpts(cx, cy, r, a0, a1, n=None):
    n = n or max(2, int(abs(a1 - a0) * 90) + 2)
    t = np.linspace(a0, a1, n)
    return list(zip(cx + r * np.cos(t), cy + r * np.sin(t)))

def ring(cx, cy, r0, r1, a0, a1, **k):
    pts = arcpts(cx, cy, r1, a0, a1) + arcpts(cx, cy, r0, a1, a0)
    p = Polygon(pts, closed=True, **k); ax.add_patch(p); return p

def ang_deg(deg): return math.radians(deg)

# ================= A: rosca =================
tag(50, 50, 'A'); T(100, 50, 'Genome composition', 15, 'bold')
T(100, 90, f'{GENOME_MB:,.1f} Mb  ·  {r2(masked)}% repetitive', 11.5, color='#5a6070')
cx, cy, R1, R0 = 280, 450, 245, 132
slices = [(sat02, C_S2, None, 'MmerSat02-196'), (sat01, C_S1, None, 'MmerSat01-2453'), (inter, C_INTER, None, 'Interspersed repeats + rRNA'),
          (simple, C_SIMPLE, None, 'Simple / low complexity'), (numt, C_NUMT, None, 'NUMT (mtDNA insertions)'),
          (intra, C_S2L, '////', 'Intra-array structure'), (other, C_MINT, None, 'Other satellites (Sat03/04)'),
          (unm, C_UNM, None, 'Unannotated')]
tot = sum(s[0] for s in slices); a = -math.pi / 2
for pct, col, hatch, lab in slices:
    da = 2 * math.pi * pct / tot
    ring(cx, cy, R0, R1, a, a + da, fc=col, ec='white', lw=1.6, hatch=hatch)
    if pct > 8:
        m = a + da / 2; rr = (R0 + R1) / 2
        T(cx + rr * math.cos(m), cy + rr * math.sin(m), f'{r2(pct)}%', 12, 'bold', 'center', color='white' if col != C_UNM else INK)
    a += da
T(cx, cy - 30, f'{r2(masked)}%', 22, 'bold', 'center'); T(cx, cy + 4, 'repetitive', 11.5, 'normal', 'center', color='#5a6070')
T(cx, cy + 34, f'satellite {r2(sat01 + sat02 + other + intra)}%', 10, 'normal', 'center', color='#5a6070')
for i, (pct, col, hatch, lab) in enumerate(slices):
    y = 215 + 64 * i
    ax.add_patch(FancyBboxPatch((565, y - 17), 34, 34, boxstyle='round,pad=0,rounding_size=7', fc=col, ec='#8d8d8d' if col == C_UNM else 'none',
                                lw=0.8, hatch=hatch))
    T(765, y, f'{r2(pct)}%', 11.5, 'bold', 'right'); T(790, y, lab, 11)

# ================= B: mapa circular da unidade de 395 pb =================
tag(1210, 50, 'B'); T(1260, 50, 'MmerSat02: 395-bp higher-order unit', 15, 'bold')
T(1260, 90, 'two diverged ~196-bp monomers · localised divergence', 11.5, color='#5a6070')
bx, by = 1480, 470; RO1, RO0 = 250, 212
def pa(p): return -math.pi / 2 + 2 * math.pi * p / UNIT
ring(bx, by, RO0, RO1, pa(0), pa(A_END), fc=C_S2, ec='white', lw=1.4)
ring(bx, by, RO0, RO1, pa(A_END), pa(B_END), fc=C_S2L, ec='white', lw=1.4)
ring(bx, by, RO0, RO1, pa(B_END), pa(UNIT), fc='white', ec='#555', lw=0.8, hatch='////')
# conservação por posição (barras radiais; escala 80-100%)
RB0, RBH = 140, 62
ax.add_patch(Circle((bx, by), RB0, fc='none', ec='#c9ccd3', lw=1.0))
ax.add_patch(Circle((bx, by), RB0 + RBH, fc='none', ec='#c9ccd3', lw=0.8, ls=(0, (3, 3))))
for p in range(UNIT):
    v = max(0.0, min(1.0, (cons[p] - 80) / 20)); a0, a1 = pa(p), pa(p + 1) + 0.002
    ring(bx, by, RB0, RB0 + RBH * v, a0, a1, fc=C_S2 if p < A_END else C_S2L, ec='none', lw=0)
# fita de homologia A-B (auto-blastn da unidade)
(aq0, aq1), (bs0, bs1), ident = RIB; r_in = RB0 - 12
def bez(p0, p1, c, n=40):
    t = np.linspace(0, 1, n)[:, None]; p0, p1, c = map(np.array, (p0, p1, c))
    return [tuple(q) for q in (1 - t) ** 2 * p0 + 2 * (1 - t) * t * c + t ** 2 * p1]
pA = arcpts(bx, by, r_in, pa(aq0 - 1), pa(aq1)); pB = arcpts(bx, by, r_in, pa(bs0 - 1), pa(bs1))
rib = pA + bez(pA[-1], pB[0], (bx, by)) + pB + bez(pB[-1], pA[0], (bx, by))
ax.add_patch(Polygon(rib, closed=True, fc=C_NUMT, ec='#b87d00', lw=0.9, alpha=0.55))
T(bx, by, '395 bp', 14, 'bold', 'center', bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='none', alpha=0.85))
for p in range(0, UNIT, 50):
    a_ = pa(p); x0, y0 = bx + (RO1 + 4) * math.cos(a_), by + (RO1 + 4) * math.sin(a_)
    x1, y1 = bx + (RO1 + 16) * math.cos(a_), by + (RO1 + 16) * math.sin(a_)
    ax.plot([x0, x1], [y0, y1], color='#666', lw=1)
    T(bx + (RO1 + 42) * math.cos(a_), by + (RO1 + 42) * math.sin(a_), f'{p}', 9.5, 'normal', 'center', color='#666')
# legenda/valores à direita
lx = 1830
def key(y, col, hatch, text, sub):
    ax.add_patch(FancyBboxPatch((lx, y - 14), 28, 28, boxstyle='round,pad=0,rounding_size=6', fc=col, ec='#777' if col == 'white' else 'none', lw=0.8, hatch=hatch))
    T(lx + 42, y - 16, text, 11.5, 'bold'); T(lx + 42, y + 16, sub, 10, color='#5a6070')
key(165, C_S2, None, 'Monomer A · 188 bp', '86.7% to the 196-bp consensus')
key(240, C_S2L, None, 'Monomer B · 198 bp', '84.8% to the 196-bp consensus')
key(315, 'white', '////', '~9 bp not assigned', 'diverged start of the next monomer A')
key(390, C_NUMT, None, 'A↔B homology ribbon', f'{AB_ID_B:.1f}% global · {ident:.0f}% in 141 bp')
# histograma de espaçamentos
hax = fig.add_axes([1880 / W, 1 - 740 / H, 480 / W, 215 / H])
xs = np.arange(60, 2100); ys = np.array([sp.get(int(x), 0) for x in xs])
hax.bar(xs, ys, width=1.0, color=C_S2, lw=0)
hax.set_yscale('log'); hax.set_ylim(1, 3e4); hax.set_xlim(0, 2100)
for k in range(1, 6): hax.axvline(395 * k, color=C_NUMT, lw=0.9, ls=(0, (2, 2)), zorder=0)
hax.set_xticks([395 * k for k in range(1, 6)]); hax.set_xticklabels([f'{k}×' for k in range(1, 6)], fontsize=8.5)
hax.tick_params(axis='y', labelsize=8.5, length=2); hax.tick_params(axis='x', length=2)
for s_ in ('top', 'right'): hax.spines[s_].set_visible(False)
hax.set_ylabel('copy pairs', fontsize=9, labelpad=2)
T(lx, 482, 'Spacing between consecutive copies', 10.5, 'bold')
T(lx, 508, f'peaks at multiples of 395 bp (1×: n = {sp[395]:,})', 9.5, color='#5a6070')

# ================= C: diagrama de arcos do MmerSat01 =================
ax.plot([50, 2350], [815, 815], color='#d9d6cc', lw=2)
tag(50, 875, 'C'); T(100, 875, 'MmerSat01: 2,453-bp unit with two diverged halves', 15, 'bold')
T(100, 915, f'self-homology between halves {AB_ID_C:.1f}% · distributed divergence · two segments homologous to Dfam Gypsy elements', 11.5, color='#5a6070')
X0, X1 = 215, 2260; sc = (X1 - X0) / L1
def X(p): return X0 + p * sc
Y_AX = 1300
# arcos (fitas) acima do eixo
for (q0, q1), (s0, s1), idn in HSP:
    xa0, xa1, xb0, xb1 = X(q0), X(q1), X(s0), X(s1)
    hgt = 0.135 * (xb0 + xb1 - xa0 - xa1)
    def curve(xs_, xe_):
        t = np.linspace(0, 1, 60); mid = (xs_ + xe_) / 2
        # Bézier cúbica com altura hgt
        return [((1 - u) ** 3 * xs_ + 3 * (1 - u) ** 2 * u * xs_ + 3 * (1 - u) * u ** 2 * xe_ + u ** 3 * xe_,
                 Y_AX - (3 * (1 - u) ** 2 * u * hgt * 1.33 + 3 * (1 - u) * u ** 2 * hgt * 1.33)) for u in t]
    top = curve(xa0, xb0); bot = curve(xb1, xa1)
    ax.add_patch(Polygon(top + [(xb1, Y_AX)] + bot + [(xa0, Y_AX)], closed=True, fc=C_S1L, ec=C_S1, lw=0.9, alpha=0.45))
    xm = (xa0 + xa1 + xb0 + xb1) / 4
    T(xm, Y_AX - hgt - 14, f'{idn:.0f}%', 10.5, 'bold', 'center', color=C_S1)
# trilha de domínios
def dom(p0, p1, col, lab=None, bold=False, ec='none'):
    r = Rectangle((X(p0 - 1), Y_AX), (p1 - p0 + 1) * sc, 54, fc=col, ec=ec, lw=0.8); ax.add_patch(r)
    if lab: T(X((p0 + p1) / 2), Y_AX + 27, lab, 12.5, 'bold' if bold else 'normal', 'center', color='white')
dom(*DOM['flank'], C_NEUT); dom(*DOM['A'], C_S1, f'Monomer A · {DOM["A"][1] - DOM["A"][0] + 1:,} bp', True)
dom(*DOM['link'], C_NEUT); dom(*DOM['B'], C_S1L, f'Monomer B · {DOM["B"][1] - DOM["B"][0] + 1:,} bp')
for t in range(0, L1 + 1, 250):
    ax.plot([X(t), X(t)], [Y_AX + 54, Y_AX + 62], color='#666', lw=1)
    T(X(t), Y_AX + 78, f'{t:,}', 9.5, 'normal', 'center', color='#666')
T(X1 + 12, Y_AX + 78, 'bp', 9.5, color='#666')
T(X(34), Y_AX + 112, 'flank', 9.5, 'normal', 'center', color='#666'); T(X(1281), Y_AX + 112, 'linker', 9.5, 'normal', 'center', color='#666')
# trilha Gypsy
yg = Y_AX + 142
T(X0 - 12, yg + 15, 'Dfam Gypsy', 10, 'bold', 'right', color=C_GYP)
for (g0, g1), nm, dv in GYP:
    ax.add_patch(FancyBboxPatch((X(g0), yg), (g1 - g0) * sc, 30, boxstyle='round,pad=0,rounding_size=6', fc=C_GYP, ec='none'))
    T(X(g0) - 10, yg + 15, f'{nm} · {dv:.0f}% divergence', 10, 'normal', 'right', color=C_GYP)
# perfil de identidade A vs B
yp0, yph = Y_AX + 330, 110     # base e altura do gráfico (40-80%)
T(X0, yp0 - yph - 24, 'A vs B identity (100-bp windows along monomer A, aligned to B with needle)', 10, 'bold', 'left', color=C_S1)
for v in (40, 60, 80):
    yy = yp0 - (v - 40) / 40 * yph
    ax.plot([X0, X1], [yy, yy], color='#e4e1d8', lw=0.8); T(X0 - 8, yy, f'{v}%', 8.5, 'normal', 'right', color='#888')
pts = [(X(DOM['A'][0] - 1 + p), yp0 - (v - 40) / 40 * yph) for p, v in prof1]
ax.plot([p[0] for p in pts], [p[1] for p in pts], color=C_S1, lw=2, marker='o', ms=5, mfc='white', mec=C_S1, zorder=3)

for ext in ('png', 'pdf', 'svg'):
    fig.savefig(O + f'Fig_satelites_arquitetura_Mmer.{ext}', dpi=DPI, facecolor='white')
print('ok', r2(sat01), r2(sat02), r2(masked), [round(v) for _, v in prof1])

#!/usr/bin/env python3
# Paisagem de divergência do manuscrito (origem: fig2.py da sessão de 02/12), painéis (A) e (B), TIFF.
import csv, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
rows=list(csv.DictReader(open('/home/thiagomafra/projetos/asf/seminigra/75_final/repeats/tabelas/paisagem_divergencia.tsv'),delimiter='\t'))
x=[int(r['kimura']) for r in rows]
g=lambda k:[float(r[k]) for r in rows]
fig,(a,b)=plt.subplots(2,1,figsize=(7.1,6.5),dpi=300,sharex=True,gridspec_kw={'height_ratios':[1,1]})
a.plot(x,g('MmerSat01'),color='#2a74d6',lw=2,label='MmerSat01-2453')
a.plot(x,g('MmerSat02'),color='#e86a33',lw=2,label='MmerSat02-196')
a.set_ylabel('% of genome'); a.set_title('(A) Main satellite families',loc='left',fontsize=10); a.legend(frameon=False)
cats=[('Transposons de DNA','DNA transposons','#1fae7d'),('LTR','LTR','#f0a000'),('LINE','LINE','#e87aa5'),('SINE e rolling circle','SINE and rolling circle','#008000'),('Origem mitocondrial (NUMT)','Mitochondrial insertions (NUMT)','#6a52d6'),('Intra-array (satélite)','Intra-array structure','#e34a4a'),('Não classificados','Unclassified','#a8a6a0')]
bot=[0]*len(x)
for k,l,col in cats:
    v=g(k); b.bar(x,v,bottom=bot,color=col,label=l,width=0.85); bot=[p+q for p,q in zip(bot,v)]
b.set_ylabel('% of genome'); b.set_xlabel('Kimura divergence from consensus (%)'); b.set_title('(B) Other repeat categories',loc='left',fontsize=10); b.legend(frameon=False,fontsize=8)
for ax in (a,b):
    ax.spines[['top','right']].set_visible(False); ax.grid(axis='y',color='#e6e6e6',lw=0.7); ax.set_axisbelow(True)
plt.tight_layout()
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
salva_tiff(fig, '/home/thiagomafra/projetos/asf/seminigra/89_manuscrito/figuras/Figure_repeat_landscape.tif', 300)


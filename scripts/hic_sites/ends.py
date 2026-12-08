import pandas as pd, numpy as np, re, collections, bisect
P='/home/thiagomafra/projetos/asf/seminigra/41_hic_yahs_C/'
# GATC posições por contig
seqs={}
n=None;buf=[]
for l in open(P+'contigs.fa'):
    if l[0]=='>':
        if n: seqs[n]=''.join(buf)
        n=l[1:].split()[0];buf=[]
    else: buf.append(l.strip().upper())
seqs[n]=''.join(buf)
gpos={k:np.array([m.start() for m in re.finditer('(?=GATC)',s)]) for k,s in seqs.items()}
# satélite intervalos fundidos
cov=collections.defaultdict(list)
for l in open('sat_vs_contigs.tsv'):
    r,s,e,p,L=l.split(); s=int(s);e=int(e)
    if s>e:s,e=e,s
    cov[r].append((s,e))
sat={}
for r,iv in cov.items():
    iv.sort(); m=[]
    for s,e in iv:
        if m and s<=m[-1][1]+1: m[-1][1]=max(m[-1][1],e)
        else: m.append([s,e])
    sat[r]=m
def satbp(r,a,b): # a,b 1-based inclusivo
    t=0
    for s,e in sat.get(r,[]):
        lo=max(s,a);hi=min(e,b)
        if hi>=lo:t+=hi-lo+1
    return t
import pandas as pd
F=20000
ag=[l.rstrip('\n').split('\t') for l in open(P+'yahs_scaffolds_final.agp')]
byS=collections.defaultdict(list)
for x in ag:
    if x[4]=='W': byS[x[0]].append(x)
rows=[]
for sc,L in byS.items():
    for i,x in enumerate(L):
        _,_,_,_,_,ctg,a,b,o=x; a=int(a);b=int(b)
        if b-a+1<2*F: continue
        g=gpos[ctg]
        # extremos do componente no sentido do scaffold: esquerdo (5') e direito (3')
        ends=[('L',a,a+F-1),('R',b-F+1,b)]
        for nm,lo,hi in ends:
            # vizinho existe?
            if o=='+': joined=(i>0) if nm=='L' else (i<len(L)-1)
            else: joined=(i<len(L)-1) if nm=='L' else (i>0)
            # nm refere-se ao contig (coordenada), 'joined' conforme orientação
            # lado do contig a=início do contig ('L' coord) -> no scaffold é esquerda se '+'
            rows.append((sc,ctg,nm,joined,((g>=lo-1)&(g<hi)).sum()/F*1000,satbp(ctg,lo,hi)/F,len(L)))
d=pd.DataFrame(rows,columns=['sc','ctg','end','joined','gatc_kb','satf','ncomp'])
d['tipo']=np.where(d.ncomp==1,'contig isolado',np.where(d.joined,'extremo unido','extremo livre (borda de scaffold)'))
print(d.groupby('tipo').agg(n=('sc','size'),gatc_kb=('gatc_kb','mean'),gatc_med=('gatc_kb','median'),sat=('satf','mean'),sat_alto=('satf',lambda x:(x>0.5).mean())).round(3))

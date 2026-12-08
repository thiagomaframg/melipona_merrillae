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
rows=[]
ag=[l.rstrip('\n').split('\t') for l in open(P+'yahs_scaffolds_final.agp')]
ncomp=collections.Counter(x[0] for x in ag if x[4]=='W')
for x in ag:
    if x[4]!='W':continue
    sc,_,_,_,_,ctg,a,b,o=x; a=int(a);b=int(b);L=b-a+1
    g=gpos[ctg]; ng=((g>=a-1)&(g<b)).sum()
    rows.append((sc,ctg,a,b,L,ng,satbp(ctg,a,b),ncomp[sc]))
d=pd.DataFrame(rows,columns=['scaffold','contig','a','b','len','gatc','satbp','ncomp'])
d['satf']=d.satbp/d.len; d['gatc_kb']=d.gatc/d.len*1000
d.to_csv('components.tsv',sep='\t',index=False)
d['grp']=np.where(d.ncomp==1,'não-scaffoldado (1 componente)','em scaffold (>=2)')
d['sizeclass']=pd.cut(d.len,[0,1e5,1e6,1e9],labels=['<100kb','100kb-1Mb','>=1Mb'])
f=lambda x:pd.Series({'n':len(x),'Mb':x.len.sum()/1e6,'sat%':x.satbp.sum()/x.len.sum()*100,'GATC/kb':x.gatc.sum()/x.len.sum()*1000})
print(d.groupby('grp').apply(f).round(2))
print(d.groupby(['grp','sizeclass'],observed=True).apply(f).round(2))

import pandas as pd, numpy as np, collections, sys
R='/tmp/claude-1001/-home-thiagomafra-projetos-asf-seminigra/98734087-6392-4847-99ef-c06f43d73583/scratchpad/reads_sample.fa'
# intervalos mascarados por read: TRF (copies>=3, período>=20) + blast 2523 (>=70%, >=100)
iv=collections.defaultdict(list)
d=pd.read_csv('arrays_reads.tsv',sep='\t',dtype={'seq':str})
d=d[(d.copies>=3)&(d.period>=20)]
for s,a,b in zip(d.seq,d.start,d.end): iv[s].append((a,b,'T'))
n2523=0
for l in open('blast/2523_vs_reads.tsv'):
    q,s,a,b,p,L,qs,qe=l.split()
    if float(p)<70 or int(L)<100: continue
    a=int(a);b=int(b); iv[s].append((min(a,b),max(a,b),'S')); n2523+=1
tot=0; mT=0; mS=0; mU=0; out=open('residual.fa','w'); nres=0; resbp=0
def merge(l):
    l=sorted(l); m=[]
    for a,b in l:
        if m and a<=m[-1][1]+1: m[-1][1]=max(m[-1][1],b)
        else: m.append([a,b])
    return m
name=None;buf=[]
def proc(name,seq):
    global tot,mT,mS,mU,nres,resbp
    L=len(seq); tot+=L
    t=merge([(a,b) for a,b,k in iv.get(name,[]) if k=='T']); s=merge([(a,b) for a,b,k in iv.get(name,[]) if k=='S'])
    u=merge([(a,b) for a,b,k in iv.get(name,[])])
    mT+=sum(b-a+1 for a,b in t); mS+=sum(b-a+1 for a,b in s); mU+=sum(b-a+1 for a,b in u)
    prev=0
    for a,b in u+[[L+1,L+1]]:
        if a-1-prev>=300:
            out.write(f'>{name}_{prev+1}-{a-1}\n{seq[prev:a-1]}\n'); nres+=1; resbp+=a-1-prev
        prev=max(prev,b)
for l in open(R):
    if l[0]=='>':
        if name: proc(name,''.join(buf))
        name=l[1:].split()[0]; buf=[]
    else: buf.append(l.strip())
proc(name,''.join(buf))
print(f'reads: {tot/1e6:.1f} Mb | TRF {mT/tot*100:.1f}% | 2523 {mS/tot*100:.1f}% | união {mU/tot*100:.1f}% | residual (segmentos>=300) {resbp/1e6:.1f} Mb = {resbp/tot*100:.1f}%')

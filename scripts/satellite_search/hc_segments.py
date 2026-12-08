import sys
comp=str.maketrans('ACGT','TGCA')
hc=set(l.split()[0] for l in open('kmc/hc50.txt'))   # canônicos (KMC)
def canon(k):
    r=k.translate(comp)[::-1]; return k if k<r else r
out=open('residual_hc.fa','w'); n=0; bp=0; tot=0
name=None;buf=[]
def proc(name,seq):
    global n,bp,tot
    L=len(seq); tot+=L
    if L<k: return
    hit=0
    for i in range(0,L-k+1):
        if canon(seq[i:i+k]) in hc: hit+=1
    if hit/(L-k+1)>=0.5:
        out.write(f'>{name}\n{seq}\n'); n+=1; bp+=L
k=21
for l in open('residual.fa'):
    if l[0]=='>':
        if name: proc(name,''.join(buf).upper())
        name=l[1:].strip(); buf=[]
    else: buf.append(l.strip())
proc(name,''.join(buf).upper())
print(f'segmentos residuais: {tot/1e6:.1f} Mb; segmentos com >=50% k-mers hc50: {n} ({bp/1e6:.1f} Mb = {bp/tot*100:.1f}% do residual)')

import sys,re,gzip
# uso: sites.py fasta saida_prefix  -> por sequencia: len, N, GATC, GANTC ; por bin 50kb: GATC
fa,out=sys.argv[1],sys.argv[2]
B=50000
def seqs(f):
    n=None;buf=[]
    for l in open(f):
        if l[0]=='>':
            if n: yield n,''.join(buf)
            n=l[1:].split()[0];buf=[]
        else: buf.append(l.strip().upper())
    if n: yield n,''.join(buf)
fs=open(out+'.seq.tsv','w'); fb=open(out+'.bins.tsv','w')
fs.write('seq\tlen\tN\tgatc\tgantc\tgc\n'); fb.write('seq\tbin\tlen\tgatc\tgantc\tgc\n')
g=re.compile('(?=GATC)'); gn=re.compile('(?=GA[ACGT]TC)')
for n,s in seqs(fa):
    L=len(s)
    fs.write(f'{n}\t{L}\t{s.count("N")}\t{len(g.findall(s))}\t{len(gn.findall(s))}\t{(s.count("G")+s.count("C"))/max(1,L-s.count("N")):.4f}\n')
    for i in range(0,L,B):
        w=s[i:i+B]
        fb.write(f'{n}\t{i//B}\t{len(w)}\t{len(g.findall(w))}\t{len(gn.findall(w))}\t{(w.count("G")+w.count("C"))/max(1,len(w)-w.count("N")):.4f}\n')

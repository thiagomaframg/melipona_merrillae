import sys,glob,gzip
# uso: parse_trf.py dir_chunks saida.tsv ; colunas: seq start end period copies pct_match pct_indel score cons
out=open(sys.argv[2],'w'); out.write('seq\tstart\tend\tperiod\tcopies\tmatch\tindel\tscore\tcons\n')
for f in sorted(glob.glob(sys.argv[1]+'/*.dat')):
    seq=None
    for l in open(f):
        if l.startswith('Sequence:'): seq=l.split(None,1)[1].split()[0]; continue
        t=l.split()
        if len(t)<15 or not t[0].isdigit(): continue
        out.write(f'{seq}\t{t[0]}\t{t[1]}\t{t[2]}\t{t[3]}\t{t[5]}\t{t[6]}\t{t[7]}\t{t[13]}\n')

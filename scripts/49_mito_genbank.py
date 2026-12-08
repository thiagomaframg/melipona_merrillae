#!/usr/bin/env python3
"""Gera o FASTA e o GenBank finais do mitogenoma, confere os genes, compara com M. scutellaris e M. capixaba e valida
com table2asn (offline). A sequência é a 08_polimento/Mmer_mitogenoma_v2.fa girada para começar no trnI (a região
controle fica contígua no fim). Limites (curados à mão a partir de 09_anotacao/v2): CDS pelo MitoFinder, com parada
incompleta onde o tRNA vizinho começa (nad2, nad4, cytb); tRNAs pelo MiTFi; rrnL delimitado pelos tRNAs vizinhos;
ponta 5' de rrnS pelo MitoFinder. Mesmo critério do trabalho de capixaba.
Uso: ~/bin/anaconda3/envs/paqman/bin/python -I -B scripts/49_mito_genbank.py [v3|v4]
Com "v3", a região controle (14854 em diante) é trocada pela representativa de 11_regiao_controle/cr_v3.fa e as saídas
recebem o sufixo v3; os genes não mudam.
"v4" tem a mesma sequência da v3 e muda dois limites (revisão em 12_revisao/REVISAO.md, aprovada pelo usuário): trnL1
com 69 nt (pela estrutura secundária) e nad1 começando no ATA logo depois dele. Escreve também 10_final/genes_v4.tsv.
"""
import shutil
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

P = Path.home() / "projetos/asf/seminigra/49_mitocondria"
O = P / "10_final"
O.mkdir(exist_ok=True)
v2 = str(SeqIO.read(P / "08_polimento/Mmer_mitogenoma_v2.fa", "fasta").seq).upper()
assert len(v2) == 18322
INI = 18172  # posição na v2 do primeiro nucleotídeo do trnI
seq = Seq(v2[INI - 1:] + v2[:INI - 1])
VER = sys.argv[1] if sys.argv[1:] else "v2"
assert VER in ("v2", "v3", "v4") and len(sys.argv) <= 2, sys.argv[1:]
if VER != "v2":
    cr = str(SeqIO.read(P / "11_regiao_controle/cr_v3.fa", "fasta").seq).upper()
    seq = seq[:14853] + cr
L = len(seq)
unica = str(SeqIO.read(P / "09_anotacao/parte_unica.fa", "fasta").seq)
assert unica[3:14856] == str(seq[:14853])  # antes da região controle: coordenada final = parte única - 3
D = 3
# coordenadas abaixo: as da parte única (09_anotacao/v2)
CDS = [("nad2", 367, 1348, 1, "NADH dehydrogenase subunit 2"), ("cox1", 1604, 3166, 1, "cytochrome c oxidase subunit I"),
       ("cox2", 3237, 3911, 1, "cytochrome c oxidase subunit II"), ("atp8", 3994, 4152, 1, "ATP synthase F0 subunit 8"),
       ("atp6", 4143, 4826, 1, "ATP synthase F0 subunit 6"), ("cox3", 4842, 5621, 1, "cytochrome c oxidase subunit III"),
       ("nad3", 5696, 6049, 1, "NADH dehydrogenase subunit 3"), ("nad5", 6402, 8021, -1, "NADH dehydrogenase subunit 5"),
       ("nad4", 8111, 9416, -1, "NADH dehydrogenase subunit 4"), ("nad4L", 9420, 9695, -1, "NADH dehydrogenase subunit 4L"),
       ("nad6", 9875, 10399, 1, "NADH dehydrogenase subunit 6"), ("cytb", 10400, 11543, 1, "cytochrome b"),
       ("nad1", 11608, 12540, -1, "NADH dehydrogenase subunit 1")]
FRACO = "low-scoring prediction"
TRNA = [("trnI", 4, 70, 1, "Ile", "gau", ""), ("trnA", 71, 131, 1, "Ala", "ugc", ""),
        ("trnK", 132, 200, -1, "Lys", "uuu", ""), ("trnM", 211, 280, 1, "Met", "cau", ""),
        ("trnC", 1349, 1412, 1, "Cys", "gca", ""), ("trnW", 1413, 1477, 1, "Trp", "uca", ""),
        ("trnY", 1479, 1545, -1, "Tyr", "gua", ""), ("trnL2", 3172, 3236, 1, "Leu", "uaa", ""),
        ("trnD", 3919, 3984, 1, "Asp", "guc", ""), ("trnG", 5630, 5695, 1, "Gly", "ucc", ""),
        ("trnR", 6052, 6119, -1, "Arg", "ucg", ""), ("trnN", 6123, 6186, 1, "Asn", "guu", ""),
        ("trnS1", 6190, 6246, 1, "Ser", "ucu", ""), ("trnE", 6247, 6314, 1, "Glu", "uuc", FRACO),
        ("trnF", 6309, 6374, -1, "Phe", "gaa", ""), ("trnH", 8049, 8110, -1, "His", "gug", ""),
        ("trnT", 9718, 9783, -1, "Thr", "ugu", ""), ("trnP", 9784, 9848, -1, "Pro", "ugg", ""),
        ("trnS2", 11544, 11609, 1, "Ser", "uga", ""), ("trnL1", 12542, 12603, -1, "Leu", "uag", FRACO),
        ("trnV", 13942, 14009, -1, "Val", "uac", ""), ("trnQ", 14789, 14856, -1, "Gln", "uug", "")]
RRNA = [("rrnL", 12604, 13941, -1, "16S ribosomal RNA"), ("rrnS", 14010, 14755, -1, "12S ribosomal RNA")]
CR = (14857 - D, L)  # coordenadas finais
NOTA_GENE = {}
if VER == "v4":
    CDS = [(g, a, 12534 if g == "nad1" else b, st, prod) for g, a, b, st, prod in CDS]
    TRNA = [(g, 12535 if g == "trnL1" else a, b, st, aa, ac, obs) for g, a, b, st, aa, ac, obs in TRNA]
    NOTA_GENE = {"trnL1": "3' end set manually from the cloverleaf secondary structure",
                 "nad1": "start codon set at the ATA immediately downstream of trnL1"}

ref = SeqIO.read(P / "00_refs/Mscutellaris_mtDNA_full.gb", "genbank")
capi = SeqIO.read(Path.home() / "projetos/asf/capixaba/montagem/mitogenoma_organela_CQ947/final/"
                  "Mcapixaba_CQ947_mitogenoma_v1.gb", "genbank")


def proteinas(r):
    ps = []
    for f in r.features:
        if f.type == "CDS":
            nt = f.extract(r.seq)
            ps.append(str(nt[:len(nt) // 3 * 3].translate(table=5)).rstrip("*"))
    return ps


al = PairwiseAligner()
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score, al.extend_gap_score, al.mode = -11, -1, "global"


def melhor(p, lista):
    """(identidade %, comprimento) da proteína de referência mais parecida"""
    q = max(lista, key=lambda r: al.score(p.replace("*", "X"), r.replace("*", "X")))
    a = al.align(p.replace("*", "X"), q.replace("*", "X"))[0]
    ig = sum(x == y and x != "-" for x, y in zip(a[0], a[1]))
    return 100 * ig / len(a[0]), len(q)


rs, rc_ = proteinas(ref), proteinas(capi)
rec = SeqRecord(seq, id="Mmer_mt", name="Mmer_mt",
                description="Melipona merrillae isolate CQ946 mitochondrion (draft; " + (
                    "control region tandem repeat unresolved)" if VER == "v2" else
                    "variable control region shown as one representative molecule)"))
rec.annotations.update(molecule_type="DNA", topology="circular", data_file_division="INV",
                       organism="Melipona merrillae", source="mitochondrion Melipona merrillae", date="26-NOV-2026")
F = [SeqFeature(FeatureLocation(0, L, 1), type="source", qualifiers={
    "organism": ["Melipona merrillae"], "organelle": ["mitochondrion"], "mol_type": ["genomic DNA"], "isolate": ["CQ946"]})]
body, tab = [], ["gene\ttipo\tinicio\tfim\tfita\tnt\taa\tcodon_inicial\tparada\tid_Mscut\taa_Mscut\tid_Mcap\taa_Mcap"]
for g, a, b, st, prod in CDS:
    a, b = a - D, b - D
    loc = FeatureLocation(a - 1, b, st)
    nt = loc.extract(seq)
    q = {"gene": [g], "codon_start": [1], "transl_table": [5], "product": [prod]}
    rest = len(nt) % 3
    if rest:
        assert str(nt[-rest:]) in ("T", "TA"), (g, str(nt[-6:]))
        p = str(nt[:-rest].translate(table=5))
        assert "*" not in p, (g, p)
        x, y = (b - rest + 1, b) if st == 1 else (a, a + rest - 1)
        pos = f"{x}" if x == y else f"{x}..{y}"
        pos = pos if st == 1 else f"complement({pos})"
        q["transl_except"] = [f"(pos:{pos},aa:TERM)"]
        q["note"] = ["TAA stop codon is completed by the addition of 3' A residues to the mRNA"]
        parada = str(nt[-rest:]) + "-" * (3 - rest)
    else:
        p = str(nt.translate(table=5))
        assert p.endswith("*") and p.count("*") == 1, (g, p)
        p, parada = p[:-1], str(nt[-3:])
    assert str(nt[:3]) in ("ATG", "ATA", "ATT"), (g, str(nt[:3]))
    p = "M" + p[1:]
    q["translation"] = [p]
    if g in NOTA_GENE:
        q.setdefault("note", []).append(NOTA_GENE[g])
    s, c = melhor(p, rs), melhor(p, rc_)
    tab.append(f"{g}\tCDS\t{a}\t{b}\t{'+' if st == 1 else '-'}\t{len(nt)}\t{len(p)}\t{nt[:3]}\t{parada}\t"
               f"{s[0]:.1f}\t{s[1]}\t{c[0]:.1f}\t{c[1]}")
    body += [SeqFeature(loc, type="gene", qualifiers={"gene": [g]}), SeqFeature(loc, type="CDS", qualifiers=q)]
for g, a, b, st, aa, ac, obs in TRNA:
    a, b = a - D, b - D
    loc = FeatureLocation(a - 1, b, st)
    note = f"anticodon: {ac}" + (f"; {obs}" if obs else "") + (f"; {NOTA_GENE[g]}" if g in NOTA_GENE else "")
    body += [SeqFeature(loc, type="gene", qualifiers={"gene": [g]}),
             SeqFeature(loc, type="tRNA", qualifiers={"gene": [g], "product": [f"tRNA-{aa}"], "note": [note]})]
    tab.append(f"{g}\ttRNA\t{a}\t{b}\t{'+' if st == 1 else '-'}\t{b - a + 1}\t\t\t\t\t\t\t")
for g, a, b, st, prod in RRNA:
    a, b = a - D, b - D
    loc = FeatureLocation(a - 1, b, st)
    body += [SeqFeature(loc, type="gene", qualifiers={"gene": [g]}),
             SeqFeature(loc, type="rRNA", qualifiers={"gene": [g], "product": [prod],
                                                      "note": ["boundaries inferred from adjacent genes and homology"]})]
    tab.append(f"{g}\trRNA\t{a}\t{b}\t{'+' if st == 1 else '-'}\t{b - a + 1}\t\t\t\t\t\t\t")
body.sort(key=lambda f: (int(f.location.start), f.type != "gene"))
NOTA = ("A+T-rich control region containing a tandem repeat of about 52 bp; repeat copy number and internal sequence "
        "are not resolved (one representative version from ONT reads)") if VER == "v2" else (
    f"A+T-rich control region, representative of one molecule (single ONT read). Poly-T of variable length and a block "
    f"of about 52-bp repeat units ({CR[0]}..15510) and the 3' end ({L - 138}..{L}) are shared by most spanning reads; "
    f"the central TA-rich arrays interrupted by G vary in length and sequence among molecules")
body.append(SeqFeature(FeatureLocation(CR[0] - 1, CR[1], 1), type="misc_feature", qualifiers={"note": [NOTA]}))
rec.features = F + body
base = O / f"Mmer_mitogenoma_{VER}"
SeqIO.write(rec, f"{base}.gb", "genbank")
head = ">Mmer_mt [organism=Melipona merrillae] [location=mitochondrion] [topology=circular] [mgcode=5] [isolate=CQ946]\n"
(O / f"Mmer_mitogenoma_{VER}.fasta").write_text(head + "".join(str(seq[i:i + 70]) + "\n" for i in range(0, L, 70)))
if VER != "v3":  # a v3 tem os mesmos genes da v2
    (O / ("genes.tsv" if VER == "v2" else f"genes_{VER}.tsv")).write_text(
        "\n".join(tab[:1] + sorted(tab[1:], key=lambda x: int(x.split("\t")[2]))) + "\n")

r = SeqIO.read(f"{base}.gb", "genbank")
n = {t: sum(f.type == t for f in r.features) for t in ("CDS", "tRNA", "rRNA")}
assert str(r.seq) == str(seq) and n == {"CDS": 13, "tRNA": 22, "rRNA": 2}, n
ordem = lambda rr: [("-" if f.location.strand == -1 else "") + (f.qualifiers.get("gene", ["?"])[0])
                    for f in sorted(rr.features, key=lambda f: int(f.location.start)) if f.type in ("CDS", "tRNA", "rRNA")]
a, b = ordem(r), ordem(capi)
gc = 100 * (str(seq).count("G") + str(seq).count("C")) / L
print("\n".join(tab[:1] + [x for x in tab[1:] if "\tCDS\t" in x]))
print(n, f"L = {L}; GC = {gc:.2f}%; região controle {CR[0]}..{CR[1]}")
print("ordem e orientação iguais às de capixaba (nomes dos genes):",
      [x.lower() for x in a] == [x.lower() for x in b])
print("merrillae:", " ".join(a))
print("capixaba :", " ".join(b))

# validação offline com table2asn
v = O / ("table2asn" if VER == "v2" else f"table2asn_{VER}")
v.mkdir(exist_ok=True)
shutil.copy(O / f"Mmer_mitogenoma_{VER}.fasta", v / "mt.fsa")
with open(v / "mt.tbl", "w") as t:
    print(f">Feature {rec.id}", file=t)
    for f in rec.features[1:]:
        x, y = int(f.location.start) + 1, int(f.location.end)
        if f.location.strand == -1:
            x, y = y, x
        print(x, y, f.type, sep="\t", file=t)
        for k, vs in f.qualifiers.items():
            if k != "translation":
                for val in vs:
                    print("", "", "", k, val, sep="\t", file=t)
if shutil.which("table2asn"):
    res = subprocess.run(["table2asn", "-i", str(v / "mt.fsa"), "-f", str(v / "mt.tbl"), "-o", str(v / "mt.sqn"),
                          "-V", "vb", "-Z", "-j", "[organism=Melipona merrillae] [location=mitochondrion] [mgcode=5] "
                          "[topology=circular]"], capture_output=True, text=True)
    print("table2asn rc", res.returncode, res.stdout, res.stderr)
    for p in sorted(v.glob("mt*")):
        if p.suffix in (".val", ".dr", ".stats"):
            print("=====", p.name)
            print(p.read_text()[:3000])
else:
    print("table2asn não encontrado: validação não feita")
print("49 genbank ok")

# Montagem do genoma de *Melipona merrillae*: resumo da metodologia

Descreve a montagem como estava em 30/11/2026. Depois disso o `scaffold_7` foi editado (25 kb removidos e um trecho de 8,7 kb invertido), a qualidade e os contaminantes foram avaliados e a anotação gênica foi feita. Os números atuais estão no [README](../README.md).

## 1. Visão geral

| item | valor |
|---|---|
| Tamanho esperado (citometria de fluxo) | 833 Mb |
| ONT | PromethION, R10.4.1, Dorado SUP v5.0.0 |
| Hi-C | PE150, NovaSeq X, enzima DpnII |
| RNA-seq | PE150, NovaSeq X (reservado para anotação) |
| Particularidades | ~75% repetitivo (satélites); ONT com mistura de haplótipos; ONT, Hi-C e RNA de indivíduos diferentes |
| **Montagem final** | **870,9 Mb, 2.130 scaffolds, N50 2,45 Mb, BUSCO C 99,6%** |

Fluxo: QC → filtro Q25 → corte de adaptadores → hifiasm → purge_dups com filtro de satélite → correção das emendas → remoção de organela → Hi-C (YaHS) → curadoria → repetições → avaliação.

Hardware: servidor compartilhado com 80 threads e ~250 GB de RAM.

## 2. QC e pré-processamento

### 2.1 ONT

QC com NanoPlot 1.48.0 nos dados brutos e nos "clean" do fornecedor.

| conjunto | reads | bases | N50 |
|---|--:|--:|--:|
| bruto | 21,2 M | 89,3 Gb | 9,7 kb |
| "clean" do fornecedor | 10,5 M | 81,2 Gb (~97x) | 10,5 kb |
| Q≥25, ≥1 kb | 4,33 M | 38,0 Gb (~46x) | 11,4 kb |
| Q25 sem adaptador (usado) | 4,34 M | 37,8 Gb | 11,4 kb |

Filtro com chopper 0.15.0, em duas etapas (Q10 e depois Q25):

```bash
zcat ont_clean.fq.gz | chopper -q 10 -l 1000 --threads 16 | pigz > ont.q10.fq.gz
zcat ont.q10.fq.gz   | chopper -q 25 -l 1000 --threads 16 | pigz > ont.q25.fq.gz
```

**Adaptadores: não confie no "clean" do fornecedor.** No nosso caso, 76% das reads ainda tinham adaptador nos primeiros 100 pb, e a primeira montagem ficou com cerca de 200 restos (pontas, trechos internos e algumas quimeras). Corrigimos e remontamos do zero:

- porechop 0.2.4 (corta pontas e parte reads com adaptador interno). Rodamos em blocos de 250 mil reads para limitar a memória, deixando só o ID no cabeçalho (as tags do Dorado atrapalham as reads partidas).
- Segunda passada com script próprio: procura `GTTCAGTTACGTATTGC` nos primeiros 100 pb, corta até 1 pb depois do motivo e descarta reads <1 kb.
- Resultado: 99,5% das bases mantidas; no primário, os acertos do FCS-adaptor caíram de 192 para 0 (uma busca mais sensível ainda achou 2 restos de read única, cortados depois).

### 2.2 Hi-C e RNA-seq

FastQC 0.11.9 + MultiQC; trimagem com fastp 0.20.1 a partir dos dados brutos.

```bash
# Hi-C (conservador, sem corte no início)
fastp -i R1 -I R2 -o R1.trim -O R2.trim --detect_adapter_for_pe --trim_poly_g \
  --cut_tail --cut_tail_window_size 4 --cut_tail_mean_quality 15 --length_required 50

# RNA-seq
fastp -i R1 -I R2 -o R1.trim -O R2.trim --detect_adapter_for_pe --trim_poly_g \
  --cut_right --cut_right_window_size 4 --cut_right_mean_quality 20 --length_required 50
```

Hi-C: 224,0 M → 215,4 M pares.

### 2.3 Tamanho do genoma e ploidia

- GenomeScope2 sobre k-mers do Hi-C (KMC, k=21 e 31, ploidias 1 a 4) **não convergiu**. Uma estimativa anterior (ntCard) deu ~120 Mb e estava errada. Usamos a citometria.
- Nas reads ONT Q25, o pico de cópia única ficou em ~62x e a massa de k-mers indicou ~560–580 Mb, abaixo da citometria (causa não testada; satélites subamostrados são uma hipótese).
- Em genes BUSCO de cópia única (cobertura ~65x), as frequências alélicas formaram picos próximos de k/6. Interpretação provável: o DNA ONT mistura cerca de 6 haplótipos. Por isso buscamos uma **montagem colapsada**, sem faseamento.

## 3. Montagem

### 3.1 Montadores testados

Testes feitos antes do corte de adaptadores; BUSCO hymenoptera_odb12.

| estratégia | tamanho | N50 | BUSCO D | observação |
|---|--:|--:|--:|---|
| hifiasm `-l 0` | 2,54 Gb | 0,49 Mb | 95,4% | muito redundante |
| hifiasm `-l 3` | 1,72 Gb | 0,96 Mb | 90,2% | muito redundante |
| hifiasm `-l 3` + Hi-C (`--h1/--h2`) | 1,73 Gb | 0,97 Mb | 90,5% | Hi-C de outro indivíduo; sem ganho |
| Flye `--nano-hq --asm-coverage 25` | 522 Mb | 0,25 Mb | 0,3% | colapsa bem, fragmentada |
| Raven (reads mais longas, ~40x) | 315 Mb | 4,86 Mb | 0,4% | contígua, mas perde repetições |
| NextDenovo | — | — | — | falhou (memória ou travamento) |
| **hifiasm `--hom-cov 62 --n-hap 6 -s 0.4`** | **0,88 Gb** | **2,3 Mb** | **1,4%** | **escolhida** |

O parâmetro decisivo foi `--n-hap 6`: só com `-s 0.4` o resultado foi igual ao da base (1,41 Gb); só com `--n-hap 6`, caiu para 0,92 Gb. BUSCO C ficou em ~99,5% em quase todas as opções, então **BUSCO C sozinho não discrimina montagens**.

No Raven, os ~500 Mb "faltantes" eram principalmente satélite colapsado (monômero de 197 pb), e não genes.

### 3.2 Montagem adotada

hifiasm 0.25.0 (~4,4 h, pico de 65 GB):

```bash
hifiasm --ont -t 48 -l 3 --hom-cov 62 --n-hap 6 -s 0.4 -o asm ont.q25.porechop.fq.gz
awk '/^S/{print ">"$2"\n"$3}' asm.bp.p_ctg.gfa > p_ctg.fa
```

Primário: 888 Mb, 2.295 contigs, N50 2,36 Mb, BUSCO C 99,6% (D 1,6%).

## 4. purge_dups com filtro de satélite

Uma purga sem filtro, num teste anterior (primário de `-l 3`), removeu 463 Mb como "REPEAT", provavelmente satélite real. Passamos a retirar do autoalinhamento os hits entre duas regiões repetitivas.

1. Consenso do satélite de ~197 pb a partir dos monômeros do TRF (MAFFT, consenso por maioria).
2. RepeatMasker com esse consenso; o BED usa todos os hits (satélite e também repetições simples/baixa complexidade): 46,8% da montagem.
3. purge_dups 1.2.6 com minimap2 2.26:

```bash
RepeatMasker -pa 10 -lib Sat.fa -dir rm p_ctg.fa      # gerar satellite_regions.bed

minimap2 -x map-ont -f 0.002 -K 500m --secondary=no p_ctg.fa reads.fq.gz | gzip > reads.paf.gz
pbcstat reads.paf.gz
calcuts PB.stat > cutoffs

split_fa p_ctg.fa > split.fa
minimap2 -x asm5 split.fa split.fa | gzip > self.paf.gz      # sem -DP
python3 filter_sat_paf.py satellite_regions.bed self.paf.gz filtered.paf.gz
  # remove hits em que OS DOIS lados são >=90% cobertos pelo BED

purge_dups -2 -T cutoffs -c PB.base.cov filtered.paf.gz > dups.bed
get_seqs dups.bed p_ctg.fa                                   # sem -e
```

- O filtro removeu 13,7% dos hits (1.253 de 9.129).
- O calcuts gerou `5 -11 45 46 80 189`. O valor negativo é estranho: confira o histograma e ajuste à mão se for o caso.
- Resultado: **871,2 Mb, 2.111 contigs, N50 2,45 Mb**, BUSCO C 99,6% (D 0,6%); apenas 17 Mb foram para `hap.fa`.
- `-f 0.002` no mapeamento acelera muito em genomas repetitivos.

### 4.1 Correções após a purga

- **Emendas artificiais:** sem `-e`, o `get_seqs` também remove trechos internos e une as pontas com 23 N. Foram 29 trechos (4 Mb), sem nenhuma read apoiando as uniões. **Quebramos os contigs nesses pontos.** Os trechos removidos existiam em outro lugar da montagem. Vale usar `-e` ou conferir essas junções.
- **Organela:** removidos 8 contigs mitocondriais (149 kb), identificados por BLASTN (≥80% do contig mitocondrial, flancos não mitocondriais <1 kb, identidade ≥97,4% com o mitogenoma). Inserções nucleares (NUMTs) foram mantidas.
- Corte de 2 pontas com resto de adaptador (2,6 kb).

Resultado: 2.131 contigs, 871,0 Mb. O mitogenoma foi montado à parte, a partir de reads recrutadas, com revisão manual.

## 5. Scaffolding com Hi-C

```bash
bwa-mem2 index contigs.fa
bwa-mem2 mem -5SP -t 16 contigs.fa R1.fq.gz R2.fq.gz \
  | samblaster | samtools view -@ 4 -h -b -F 3340 -o hic.bam -
yahs --no-contig-ec -e GATC,GANTC -o yahs contigs.fa hic.bam
juicer pre -a -o out_JBAT yahs.bin yahs_scaffolds_final.agp contigs.fa.fai
```

bwa-mem2 2.2.1, samblaster 0.1.26, samtools 1.16.1, YaHS 1.2.2. Duplicatas: 7,0%.

- `--no-contig-ec`: num teste anterior, a correção de contigs do YaHS (ligada por padrão) cortou 454 de 2.148 contigs, inclusive um de 26,8 Mb.
- Observação: a biblioteca é DpnII, então o correto seria `-e GATC`; incluímos `GANTC` e não medimos o efeito.
- YaHS bruto: 1.250 scaffolds, N50 4,34 Mb.

### 5.1 Curadoria

Curadoria conservadora (apenas quebras), com script próprio:

- Matriz de contatos em bins de 50 kb; escore da junção = `C(E,D) / sqrt(C(E,E) * C(D,D))`, com janelas de até 250 kb de cada lado.
- Limiar calibrado com adjacências verdadeiras (cortes simulados dentro de contigs) e falsas (janelas de scaffolds diferentes).
- Mantidas só junções entre regiões eucromáticas (<20% de satélite). Em satélite, o Hi-C não validava a adjacência (96% das reads no satélite de 197 pb com MAPQ 0).
- Conferência visual (mapas, PretextMap, arquivos para Juicebox) e checagem com reads: quebradas 3 junções num bloco de rDNA e cortada uma sobreposição de 127 kb em outra.

Sobrou **1 junção**: o N50 de scaffolds é igual ao de contigs. Preferimos isso a depositar um scaffolding não sustentado.

## 6. Repetições

| etapa | ferramenta |
|---|---|
| 1. Mascarar os satélites principais (~197 pb e ~2,5 kb) | RepeatMasker 4.1.4 (rmblast 2.11.0), `-engine ncbi -gff -a` |
| 2. Busca de novo no resíduo | RepeatModeler 2.0.3, `-LTRStruct` (55 h, 1.066 famílias) |
| 3. Triagem: satélites novos e origem mitocondrial | TRF 4.09 e BLAST |
| 4. Mascaramento com a biblioteca final | RepeatMasker, `-xsmall -gff -a` |
| 5. Tabelas, reclassificação intra-array, divergência Kimura | scripts próprios e utilitários do RepeatMasker |

O consenso do satélite de ~2,5 kb veio de uma espécie próxima (*M. capixaba*). O RepeatModeler rodou numa versão anterior da montagem; a biblioteca foi reaplicada na atual. Mascarar os satélites antes evita que eles dominem a amostragem do RepeatModeler.

Resultado: **75,1% repetitivo**: satélites 66,4%, intra-array 1,2%, NUMT 1,3%, elementos transponíveis e não classificados ~4,9%, rRNA 0,1%, simples e baixa complexidade 1,2%.

## 7. Avaliação de qualidade

### 7.1 BUSCO

BUSCO 6.0.0, miniprot 0.18, hymenoptera_odb12 (n = 5.920):

```bash
busco -i asm.fa -l hymenoptera_odb12 -m genome -c 24 -o saida
```

**C 99,6% [S 99,1%, D 0,5%], F 0,0%, M 0,4%**

Atenção: nessa combinação de versões, o campo "E" (códons de parada internos) parece lido da tag errada do miniprot (`da` em vez de `st`). O relatório diz 3,8%; contando `st` numa versão anterior, deu 1,7%, similar ao de outras *Melipona*.

### 7.2 Contiguidade e outras métricas

| métrica (gfastats 1.3.11 e scripts) | valor |
|---|--:|
| Tamanho total | 870,9 Mb (~105% da citometria) |
| Scaffolds / contigs | 2.130 / 2.131 |
| N50 / N90 | 2,45 Mb / 150 kb |
| L50 (contigs) | 52 |
| Maior sequência | 25,4 Mb |
| GC | 34,9% |
| Gaps | 1 (100 pb) |
| Pontas com telômero (TTAGG)n | 20; nenhum scaffold com as duas |
| Pares Hi-C no mesmo contig | 45,0% |

## 8. Lições para a próxima montagem

1. Conferir adaptadores nas reads antes de montar, mesmo nas "limpas".
2. Estimar cobertura haploide e ploidia antes de ajustar o hifiasm.
3. Comparar montagens por tamanho esperado, BUSCO D e N50, não só BUSCO C.
4. Em genomas ricos em satélite, revisar o que o purge_dups remove como REPEAT.
5. Conferir as emendas criadas pelo `get_seqs`.
6. Não aceitar scaffolding Hi-C sem olhar o mapa.

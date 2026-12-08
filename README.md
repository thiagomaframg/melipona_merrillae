# *Melipona merrillae* genome

Scripts and documentation for the nuclear genome assembly, repeat annotation, gene annotation and mitogenome of the
Amazonian stingless bee *Melipona merrillae* (Hymenoptera: Apidae: Meliponini). The taxon was treated as a subspecies
of *M. seminigra* until [Santos-Silva et al. 2026](https://doi.org/10.3897/asp.84.e201039). Project folders and many
file names still use "seminigra".

> **Status:** manuscript in preparation; sequence data are not yet public.

![Adult Melipona merrillae, side view](photos/01_adult_bee.png)

*Adult bee, side view. Photo: GPA-INPA collection.*

## Photos

| | |
|:---:|:---:|
| ![Bee foraging on an orange flower](photos/02_on_flower.jpg)<br>Foraging on a flower | ![Nest entrance](photos/03_nest_entrance.jpg)<br>Characteristic nest entrance (“uruçu-boca-de-renda”) |
| ![Brood combs inside the hive](photos/04_brood_combs.jpg)<br>Inside the hive: brood combs and food pots | ![Honey pots inside the hive](photos/05_honey_pots.jpg)<br>Inside the hive: honey pots in the super |

All photos: GPA-INPA collection.

## Genome portal

**Portal:** under construction, not online yet.

It will provide gene search, assembly and annotation summaries, and downloads of the genome, gene models (GFF3),
proteins, functional annotation, ncRNAs, repeats and the mitogenome. Sequence files are not stored in this repository.

## Genome size and haplotypes

### Genome size

The genome size used throughout is **833 Mb** (0.85 pg), estimated by flow cytometry by
Tavares et al. (2010); the final assembly (870.9 Mb) is about 105% of it. The value was published under the name
*M. seminigra*, and the bees measured are not the individuals sequenced here.

> Tavares MG, Carvalho CR, Soares FAF (2010) Genome size variation in *Melipona* species (Hymenoptera: Apidae) and
> sub-grouping by their DNA content. *Apidologie* 41: 636–642.
> [doi:10.1051/apido/20010023](https://doi.org/10.1051/apido/20010023)

![K-mer spectrum of the nanopore reads](figures/kmer_spectrum.png)

*K-mer spectrum (KMC) of the nanopore reads with quality ≥ Q25 (38.0 Gb).*

K-mers do not independently confirm that size:

- The single-copy peak is near 62×. The total number of k-mers divided by it gives about 560 Mb (k = 21) to 580 Mb
  (k = 31), well below flow cytometry. The cause was not tested; under-sampling of satellite DNA is one hypothesis.
- GenomeScope2 gave no usable estimate. It failed to converge on the Hi-C k-mers (k = 21 and 31, ploidy 1 to 4), and
  an earlier run on all nanopore reads (ntCard, k = 17 and 19) returned about 120 Mb, which is incompatible with flow
  cytometry and with the assembly. Those model fits are not shown.

### Number of haplotypes in the nanopore DNA

![Allele frequencies at single-copy genes](figures/haplotype_allele_frequencies.png)

*Frequency of the alternative allele in nanopore reads (≥ Q25) mapped to an intermediate purged assembly: SNPs within
single-copy BUSCO genes, at sites with 55–75× depth (MAPQ ≥ 20, base quality ≥ 15, at least 2 reads with the
alternative allele). The first bar is mostly read error.*

- A single diploid individual would give one peak near 0.5. Instead there are clear peaks near 0.16 and 0.33, and
  weaker ones near 0.50, 0.67 and 0.83, close to multiples of 1/6.
- The small k-mer peaks near 9× and 21× (roughly 1/6 and 2/6 of 62×) are compatible with this.
- **Interpretation:** the nanopore DNA probably mixes about six haplotypes (for example, six haploid males or three
  diploid individuals). This is a hypothesis, not a proof: the number of individuals in the sample is not known.
- For this reason the assembly was built as a collapsed, unphased consensus.

Histogram values: [results/haplotypes](results/haplotypes/allele_frequencies_busco_depth55-75.tsv). Scripts:
[17_afs_pool.sh](scripts/17_afs_pool.sh) and [17_afs_plot.py](scripts/17_afs_plot.py).

## Assembly

| Metric | Value |
|---|---|
| Total length | 870,892,031 bp (flow cytometry: 833 Mb) |
| Scaffolds / contigs | 2,130 / 2,131 |
| N50 / L50 | 2.45 Mb / 51 |
| Largest scaffold | 25.4 Mb |
| GC | 34.86% |
| BUSCO, genome (hymenoptera_odb12, n = 5,920) | C 99.6% [S 99.1, D 0.5], F 0.0, M 0.4 |
| QV, ONT / Hi-C k-mers (k = 21) | 62.6 / 28.9 |
| Repetitive / satellite DNA | 75.11% / 66.43% |

About the two QV values: the ONT reads are the ones used to build the consensus, so 62.6 is optimistic; the Hi-C reads
come from a different individual, so 28.9 mixes assembly error with variation between individuals.

![Snail plot](figures/snail_plot.png)

## Repeats

**75.11%** of the assembly (654.1 Mb) is repetitive, mostly satellite DNA.

### Method

1. RepeatMasker 4.1.4 (rmblast 2.11.0) with the two main satellites, followed by hard-masking. MmerSat02-196 is a
   consensus of tandem monomers found with TRF; MmerSat01-2453 is a consensus of near-complete copies in this genome,
   located with the related satellite of *M. capixaba* as query.
2. RepeatModeler 2.0.3 (`-LTRStruct`) on the masked genome: 1,066 families.
3. Screening of the families for further satellites and mitochondrial origin; 10 were relabelled
   ([list](resources/repeat_library/Mmer_passo2_alteracoes.tsv)).
4. RepeatMasker with the final library of 1,070 sequences ([Mmer_passo2_v2.fa](resources/repeat_library/Mmer_passo2_v2.fa)):
   the RepeatModeler families plus MmerSat03 and MmerSat04. The file provided here has 1,069: one 32-bp family
   (`rnd-6_family-2748`), which is the nanopore ligation adapter, was removed afterwards. It had no match in the
   current assembly.
5. Each base counted once. Dispersed families found almost entirely inside satellite arrays were counted there as
   "intra-array", and divergence from the consensus was measured as Kimura distance.

The RepeatModeler library was built on an earlier version of the assembly and applied again to the current one.

### Composition

| Category | Mb | % of genome |
|---|---:|---:|
| Satellite | 578.51 | 66.43 |
| Intra-array (associated with satellites; 92 families) | 10.20 | 1.17 |
| Mitochondrial origin (NUMT) | 11.68 | 1.34 |
| DNA transposons | 9.87 | 1.13 |
| LTR retrotransposons | 5.00 | 0.57 |
| LINE | 3.35 | 0.39 |
| SINE | 0.34 | 0.04 |
| Rolling circle (Helitron) | 0.07 | 0.01 |
| Unclassified | 24.03 | 2.76 |
| rRNA | 0.90 | 0.10 |
| Simple repeats | 8.44 | 0.97 |
| Low complexity | 1.75 | 0.20 |
| **Total repetitive** | **654.14** | **75.11** |

The most abundant transposable-element superfamilies are TcMar-Tc1 (0.45% of the genome), PiggyBac (0.23%), LTR/Gypsy
(0.16%) and TcMar-Mariner (0.15%). Full tables are in [results/repeats/](results/repeats/); in `categorias.tsv`, the
values above are those of columns `B_pb` and `B_pct`.

### Satellites

| Satellite | Monomer | Mb | % of genome |
|---|---|---:|---:|
| MmerSat02 | 196 bp | 328.09 | 37.67 |
| MmerSat01 | 2,453 bp | 249.47 | 28.65 |
| MmerSat03 | 146 bp (and 290 bp dimer) | 0.64 | 0.07 |
| MmerSat04 | 115 bp | 0.30 | 0.03 |

MmerSat04 is probably a repeat of the rDNA intergenic spacer.

![Composition and satellite architecture](figures/composition_architecture.png)

### Divergence landscape

![Repeat divergence landscape](figures/repeat_landscape.png)

MmerSat02 has one broad peak, while MmerSat01 has several, partly because a single 2,453 bp consensus represents it.
NUMT copies cluster close to their consensus, which suggests that they were amplified after insertion (an inference,
not a test).

### Caveats

- RepeatModeler consensus sequences were not curated by hand, apart from trimming one rRNA family that overlapped
  MmerSat04.
- The intra-array reclassification applies to the tables and figures; RepeatMasker output files keep the original
  class.
- The landscape is computed from alignments that can overlap, so its sums differ slightly from the tables.
- MmerSat03, MmerSat04 and the NUMTs have no experimental validation (FISH or PCR).

## Gene annotation

### Prediction

Genes were predicted on the final assembly with **NCBI EGAPx 1.0.1** (support data 20260709, taxid 596980), using the
three RNA-seq libraries (unstranded), protein alignments with miniprot, Gnomon, tRNAscan-SE and cmsearch. The
mitogenome was added to the input as a bait, so that mitochondrial reads would not map to nuclear mitochondrial
insertions (NUMTs); it received no nuclear gene model. HISAT2 aligned 97.2–97.6% of the RNA-seq reads to this input.

### Curation

| Step | Genes | Protein-coding |
|---|---:|---:|
| EGAPx output | 12,175 | 10,635 |
| Removed: 1 NUMT fragment and 24 genes with transposable-element domains | −25 | −25 |
| Removed after review: 44 probable transposable elements and 1 satellite artefact | −45 | −45 |
| Partial models reclassified: 9 as pseudogenes, 3 as lncRNA | −9 | −12 |
| **Final set** | **12,096** | **10,553** |

Pseudogenes are counted separately. Two coding sequences were also extended. No retained gene has half or more of its
coding sequence in satellite DNA. EGAPx flagged 51 genes as possibly prokaryotic; the review found all of them to be
bee nuclear genes (introns, RNA-seq support, insect homologues).

### Gene set

| Feature | Count |
|---|---:|
| Protein-coding genes | 10,553 |
| lncRNA genes | 1,092 |
| tRNA / snRNA / rRNA / snoRNA genes | 174 / 159 / 92 / 21 |
| Other ncRNA genes | 5 |
| **Total genes** | **12,096** |
| Pseudogenes (including 126 of non-coding RNAs) | 360 |
| mRNAs | 20,990 |
| Protein-coding genes with two or more mRNAs | 4,476 |

| Structure of protein-coding genes | Value |
|---|---:|
| Mean / median gene length | 17,270 / 3,886 bp |
| Mean exons per mRNA | 8.7 |
| Mean CDS length per mRNA | 1,974 bp |
| Single-exon genes | 327 |

BUSCO 5.8.2 on the proteins (longest isoform per gene, hymenoptera_odb12, n = 5,920):
**C 99.6% [S 99.1, D 0.5], F 0.1, M 0.3**.

### Functional annotation

| Source | Genes | % of protein-coding |
|---|---:|---:|
| eggNOG-mapper 2.1.12 (eukaryotes) | 9,861 | 93.4 |
| InterPro (InterProScan 6.0.0, InterPro 109.0) | 9,199 | 87.2 |
| Pfam | 8,807 | 83.5 |
| GO (InterPro and eggNOG) | 8,713 | 82.6 |
| KEGG orthologue | 6,374 | 60.4 |
| Swiss-Prot, insects (DIAMOND, identity ≥ 40%, coverage ≥ 50%) | 4,550 | 43.1 |
| Signal peptide (SignalP 6.0, fast mode) | 1,324 | 12.5 |
| Transmembrane helix (Phobius 1.01) | 2,858 | 27.1 |
| **eggNOG, InterPro or Swiss-Prot** | **9,902** | **93.8** |

![Functional annotation](figures/functional_overview.png)

<!-- functional-charts -->
#### Charts by database

Click a database to open its chart.

<details>
<summary><b>InterPro</b>: 9,199 genes (87.2%)</summary>

![Most frequent InterPro entries](figures/functional/interpro.png)

Top 20 of 11,884 entries.

</details>

<details>
<summary><b>Pfam</b>: 8,807 genes (83.5%)</summary>

![Most frequent Pfam domains](figures/functional/pfam.png)

Top 20 of 5,969 domains.

</details>

<details>
<summary><b>GO</b>: 8,713 genes (82.6%)</summary>

![Most frequent GO terms](figures/functional/go.png)

Top 7 per ontology (BP: biological process; MF: molecular function; CC: cellular component). Root and obsolete terms are left out; broad terms still rank high because annotations include parent terms.

</details>

<details>
<summary><b>KEGG KO</b>: 6,374 genes (60.4%)</summary>

![Most frequent KEGG pathways](figures/functional/kegg.png)

Top 20 pathways, global and overview maps excluded. Disease maps appear because KEGG pathways are shared across organisms.

</details>

<details>
<summary><b>eggNOG</b>: 9,861 genes (93.4%)</summary>

![COG categories (eggNOG)](figures/functional/eggnog_cog.png)

9,080 genes have a COG category; a gene may have more than one.

</details>

<details>
<summary><b>Swiss-Prot (insects)</b>: 4,550 genes (43.1%)</summary>

![Species of the best Swiss-Prot hit](figures/functional/swissprot.png)

Reflects which insects are best represented in Swiss-Prot, not only relatedness.

</details>

<details>
<summary><b>SignalP</b>: 1,324 genes (12.5%)</summary>

![Signal peptide length (SignalP 6.0)](figures/functional/signalp.png)

All 1,324 predictions are Sec/SPI; 838 of them have no transmembrane helix (Phobius).

</details>

<details>
<summary><b>Transmembrane helix (Phobius)</b>: 2,858 genes (27.1%)</summary>

![Number of transmembrane helices (Phobius)](figures/functional/phobius.png)

Genes with at least one predicted helix.

</details>

**[Open the interactive version](https://thiagomaframg.github.io/melipona_merrillae/functional_annotation.html)**: click a database in panel (a) and its chart appears in panel (b).
<!-- /functional-charts -->

### Caveats

- 20 genes overlapping transposable elements could not be classified and were kept.
- 20 gene models remain partial.
- For the two extended coding sequences, the InterPro, eggNOG, GO and Swiss-Prot results are those of the shorter
  versions, and SignalP and Phobius were not rerun.

## Mitogenome

A circular molecule of **18,359 bp** (isolate CQ946, GC 11.9%) with **13 protein-coding genes, 22 tRNAs, 2 rRNAs**
and an A+T-rich control region of 3,506 bp.

![Mitogenome map](figures/mitogenome_map.png)

### Method

1. **Reads.** The nuclear genome carries many mitochondrial-derived copies (see [Repeats](#repeats)), so organellar ONT
   reads were selected against *M. scutellaris* (KP202303) by aligned fraction (≥ 70%) and divergence (≤ 5.2%).
2. **Sequence.** One turn of a hifiasm concatemer was polished with racon. Frameshifts in `nad1` and `nad4` were
   corrected, and the segments flanking the control region were rebuilt with an anchored consensus (abPOA).
3. **RNA-seq check.** The 13 coding sequences have at least 8× coverage (except 5 positions of `nad2`), with no
   position where the RNA-seq majority differs.
4. **Annotation.** MitoFinder, MITOS2, MiTFi, ARWEN and tRNAscan-SE, with boundaries curated by hand. A final run of
   MitoCurator (in-house tool, not yet released) proposed no repair.

Median ONT coverage of the organelle outside the control region is about 13,000×.

### Protein-coding genes

| Gene | Position | Strand | Amino acids | Start / stop | Identity to *M. scutellaris* (%) |
|---|---|:---:|---:|---|---:|
| `nad2` | 364–1345 | + | 327 | ATA / T | 95.7 |
| `cox1` | 1601–3163 | + | 520 | ATT / TAA | 99.4 |
| `cox2` | 3234–3908 | + | 224 | ATA / TAA | 98.7 |
| `atp8` | 3991–4149 | + | 52 | ATA / TAA | 96.2 |
| `atp6` | 4140–4823 | + | 227 | ATG / TAA | 99.1 |
| `cox3` | 4839–5618 | + | 259 | ATG / TAA | 98.1 |
| `nad3` | 5693–6046 | + | 117 | ATA / TAA | 96.6 |
| `nad5` | 6399–8018 | − | 539 | ATA / TAA | 94.8 |
| `nad4` | 8108–9413 | − | 435 | ATG / T | 96.1 |
| `nad4L` | 9417–9692 | − | 91 | ATA / TAA | 94.5 |
| `nad6` | 9872–10396 | + | 174 | ATG / TAA | 94.8 |
| `cytb` | 10397–11540 | + | 381 | ATG / T | 98.2 |
| `nad1` | 11605–12531 | − | 308 | ATA / TAA | 96.1 |

A stop shown as "T" is completed by polyadenylation. The rRNAs are `rrnL` (1,338 bp) and `rrnS` (746 bp). The full
table, including tRNAs, is [genes_v4.tsv](results/mitogenome/genes_v4.tsv).

### Control region

317 ONT reads span the whole region. Their length there varies (median 3.5 kb; 90% between 2.9 and 4.4 kb), and the
structure is:

1. a poly-T of variable length;
2. a block of 12 repeat units of about 52 bp (641 bp), identical in most reads;
3. (TA)n arrays interrupted by G, with a median of 2.2 kb and **no consensus**;
4. a variable number of short TGTATATG(TA)5 blocks;
5. a conserved 139 bp tail.

The sequence reported for this region is that of **one representative read** (only the poly-T length was adjusted).
Whether the variation reflects heteroplasmy, a mixture of individuals or sequencing error was not tested.

### Caveats

- This is not an independent *de novo* assembly, and no Illumina DNA reads were available for polishing.
- Several tRNAs and the control region are supported by ONT reads only.
- The `trnL1` 3′ end (69 nt) was set from its cloverleaf structure, which also defines the `nad1` start; RNA-seq does
  not decide between the alternatives. `trnL1` and `trnE` are low-scoring predictions.
- rRNA boundaries were inferred from neighbouring genes and homology; the 5′ end of `rrnS` is unresolved.

## Contaminant screening

The final assembly was screened and **no adaptor and no evidence of contamination** were found; nothing was removed.

| Step | Input | Result |
|---|---|---|
| FCS-adaptor (`--euk`) | all scaffolds | no hits |
| BLASTN megablast, `core_nt` (2026-11-21) | 25,760 windows of 10 kb, 215 Mb unmasked | 9 candidate windows, on 2 scaffolds |
| BLASTX, `clustered_nr` (2026-11-20) | the 9 candidates | bee or wasp proteins (3), a probable transposable element (1), no match (5) |
| BLASTN without repeat masking | 8 scaffolds with unusual GC or coverage | arthropod hits only |

Short matches outside Arthropoda (6.7 kb in total, on 9 scaffolds) include the candidate windows; those on scaffolds
below the 1 kb flagging threshold were not reviewed at protein level. **Scope:** 2,098 scaffolds (567 Mb, 65% of the
assembly), all at least 95.7% repeat-masked, had no hit and are essentially unassessed. FCS-GX was not run.

## Data

| Library | Platform | Use |
|---|---|---|
| ONT | PromethION, R10.4.1, Dorado SUP 5.0.0 | contig assembly |
| Hi-C (DpnII) | NovaSeq X, PE150 | scaffolding |
| RNA-seq (3 libraries) | NovaSeq X, PE150 | gene annotation |

| NCBI record | Accession (not yet released) |
|---|---|
| BioProject | PRJNA1571835 |
| BioSample (isolate CQ946) | SAMN65903033 |
| `locus_tag` prefix | ADC1G2 |

## Workflow

1. QC and trimming; ONT reads filtered at Q ≥ 25 and re-trimmed for adapters (the vendor's "clean" reads still had
   them).
2. hifiasm 0.25.0: `--ont -l 3 --hom-cov 62 --n-hap 6 -s 0.4`.
3. purge_dups 1.2.6, ignoring satellite-to-satellite self-alignments.
4. Contigs broken at the joins created by `get_seqs`; organelle contigs removed.
5. Hi-C: bwa-mem2, samblaster, YaHS 1.2.2 (`--no-contig-ec`), then conservative manual curation.
6. Repeats: satellite masking, RepeatModeler 2.0.3, RepeatMasker 4.1.4.
7. Genes: EGAPx 1.0.1, filtered for NUMT, transposable-element and partial models.
8. Function: eggNOG-mapper 2.1.12, InterProScan 6.0.0 (InterPro 109.0), DIAMOND against insect Swiss-Prot, SignalP 6.0,
   Phobius 1.01.
9. Quality: BUSCO (6.0.0 on the genome, 5.8.2 on the proteins), Merqury, CRAQ, read mapping; contaminant screening with FCS-adaptor and BLAST.

Details of the assembly steps (in Portuguese) are in [docs/metodologia_montagem.md](docs/metodologia_montagem.md).
[scripts/README.md](scripts/README.md) shows which scripts produced the final version and which were tests.

![Hi-C contact map](figures/hic_contact_map.png)

## Limitations

- Scaffold-level assembly: Hi-C could not validate joins across satellite DNA, so scaffold and contig N50 are the same.
- ONT, Hi-C and RNA-seq come from different individuals. Allele frequencies suggest that the ONT DNA mixes several
  haplotypes (about six), so the assembly is collapsed and unphased.
- Median ONT coverage is lower in satellite arrays (26.6×) than elsewhere (64.2×); the cause is unresolved.
- Contaminant screening could not assess much of the repetitive sequence (see above).
- BUSCO 6.0.0 with miniprot 0.18 misreports the internal stop codon ("E") field in genome mode.

## Repository layout

```
scripts/     analysis scripts, numbered in the order they were written
docs/        assembly methods, interactive functional annotation page
resources/   satellite consensus sequences and the repeat library
results/     BUSCO summaries, repeat tables, mitogenome gene table, allele frequencies
figures/     figures used by the portal and this page
photos/      photos of the species (GPA-INPA collection)
```

## Reusing the scripts

They are a record of the analyses run on one shared server (80 threads, about 250 GB of RAM), not a packaged pipeline.
Paths are hard-coded, comments are in Portuguese, and the software (conda environments, containers, databases) must be
installed separately. SignalP and Phobius require their own licences.

## License

The scripts in `scripts/` are released under the [MIT License](LICENSE). The figures, results, resources and text
describe a manuscript in preparation and are not covered by it. The photos in `photos/` belong to the GPA-INPA
collection and are not covered by it either; ask the GPA-INPA before reusing them.

## Contact

Thiago Mafra Batista ([@thiagomaframg](https://github.com/thiagomaframg))

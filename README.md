# *Melipona merrillae* genome

Scripts and documentation for the nuclear genome assembly, repeat annotation, gene annotation and mitogenome of the
Amazonian stingless bee *Melipona merrillae* (Hymenoptera: Apidae: Meliponini). The taxon was treated as a subspecies
of *M. seminigra* until [Santos-Silva et al. 2026](https://doi.org/10.3897/asp.84.e201039). Project folders and many
file names still use "seminigra".

> **Status:** manuscript in preparation; sequence data are not yet public.

## Genome portal

**Portal:** under construction, not online yet.

It will provide gene search, assembly and annotation summaries, and downloads of the genome, gene models (GFF3),
proteins, functional annotation, ncRNAs, repeats and the mitogenome. Sequence files are not stored in this repository.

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

Two satellites make up most of the repetitive fraction: **MmerSat02-196** (196 bp monomer, 37.7% of the genome) and
**MmerSat01-2453** (2,453 bp, 28.7%).

![Composition and satellite architecture](figures/composition_architecture.png)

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

### Caveats

- 20 genes overlapping transposable elements could not be classified and were kept.
- 20 gene models remain partial.
- For the two extended coding sequences, the InterPro, eggNOG, GO and Swiss-Prot results are those of the shorter
  versions, and SignalP and Phobius were not rerun.

## Mitogenome

18,359 bp, 13 protein-coding genes, 22 tRNAs and 2 rRNAs. The core of the control region varies
between molecules and has no consensus; the sequence there follows one real read.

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
docs/        assembly methods
resources/   satellite consensus sequences and the repeat library
results/     BUSCO summaries, repeat tables, mitogenome gene table
figures/     figures used by the portal
```

## Reusing the scripts

They are a record of the analyses run on one shared server (80 threads, about 250 GB of RAM), not a packaged pipeline.
Paths are hard-coded, comments are in Portuguese, and the software (conda environments, containers, databases) must be
installed separately. SignalP and Phobius require their own licences.

## License

The scripts in `scripts/` are released under the [MIT License](LICENSE). The figures, results, resources and text
describe a manuscript in preparation and are not covered by it.

## Contact

Thiago Mafra Batista ([@thiagomaframg](https://github.com/thiagomaframg))

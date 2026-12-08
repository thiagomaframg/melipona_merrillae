# Índice dos scripts

A numeração segue a ordem em que as análises foram feitas. Boa parte são testes que não entraram na versão final.
Os caminhos apontam para `~/projetos/asf/seminigra/` no servidor original.

## Caminho até a versão final

| Etapa | Scripts |
|---|---|
| Conferência, QC e trimagem | `00_*` a `03_*` |
| Corte de adaptadores ONT e montagem (hifiasm) | `56_porechop_hifiasm.sh`, `56_corta_restos.py`, `57_compara.py` a `59_*` |
| purge_dups com filtro de satélite | `60_purge_sat_adaptado.sh`, `37_filter_sat_paf.py`, `36_consenso_sat197.py` |
| Emendas do purge_dups, organela e pontas | `61_*`, `62_organela.py`, `64_corta_pontas.py` |
| Hi-C e curadoria | `65_*`, `66_hic_blocos.sh`, `67_*`, `68_*`, `69_*` |
| Edição do `scaffold_7` e montagem final | `73_*`, `74_*`, `75_*` |
| Repetições | `repeats/`, `63_repeats.sh`, `68_trf.sh`, `75_repeats.sh` |
| Qualidade e contaminantes | `70_*` a `72_*`, `76_*`, `77_*` |
| Figura dos satélites | `78_*` |
| Anotação gênica e funcional | `annotation/` |
| Mitogenoma | `49_mito_*`, `annotation/mitocurator/` |
| Preparo do depósito (table2asn) | `81_*` a `85_*` |
| Dados e figuras do portal | `86_portal_dados.py`, `87_portal_figuras.py` |
| Gráficos da anotação funcional por banco | `91_portal_funcional.py`, `92_funcional_repositorio.py` |
| Sensibilidade do purge_dups aos cortes de cobertura (a purga final não mudou) | `88_purge_cortes.sh`, `88_hist.py`, `88_metricas.py` |
| Figuras e estatísticas do manuscrito | `89_fig_*`, `89_funcional_final.py`, `89_modelos_qualidade.py`, `89_satelites_fase.py` |

## Testes e versões anteriores

| Scripts | Assunto |
|---|---|
| `04_*`, `05_*`, `17_afs_pool.sh`, `17_afs_plot.py` | tamanho do genoma por k-mers e mistura de haplótipos |
| `06_*` a `16_*` | hifiasm preliminar, purge_dups, Hi-C no hifiasm |
| `16_flye.sh`, `18_*` a `23_*` | Flye |
| `24_*` a `27_*` | NextDenovo |
| `28_*` a `33_*` | Raven, investigação da fração ausente, Medaka |
| `34_*` a `40_*` | grade de parâmetros do hifiasm e purga |
| `41_*` a `48_*`, `hic_sites/` | primeira rodada de Hi-C |
| `50_*` a `55_*`, `satellite_search/` | versão anterior à descoberta dos adaptadores; busca de satélites |

Nesta pasta não entraram os auxiliares de monitoramento e de encadeamento de jobs.

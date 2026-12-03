# Supplementary material {.unnumbered}

## I. Code and reproducibility {.unnumbered}

The code, the SDRF file and the result tables are available in the GitHub repository <https://github.com/nickyfabre/tesis-nicole-fabre-barbero>. Paths are relative to the root of the repository.

| Folder or file | Content |
|----------------|---------|
| `taxoshare/` | The library: taxonomy tree and LCA (`tree.py`), the five allocation arms, including EM (`allocate.py`), PEP estimation by target--decoy competition (`pep.py`), metrics, data loaders and the simulator (`simulate.py`) |
| `tests/` | Unit tests of the library |
| `analysis/kleiner_benchmark/` | Analysis of the mock communities: tree building, the five arms, statistics and figures |
| `analysis/simulations/` | Simulation studies A--D |
| `files/` | Input data: SDRF file, mock-community recipe and reference database (the large quantMS tables are not stored in the repository) |

The results are reproduced with the following steps:

1.  Build the species tree from NCBI: `analysis/kleiner_benchmark/build_taxonomy.py` (writes `taxonomy.json`; manual name assignments in Table S1).
2.  Main analysis on the unfiltered quantMS table: `analysis/kleiner_benchmark/thesis_benchmark.py --mode unfiltered`.
3.  Sensitivity analysis on the standard 1 % FDR table: `thesis_benchmark.py --mode filtered`.
4.  Figures: Figures 1–3, `thesis/make_figures_r5.py`; Figures 4–6, `thesis/make_figures_en.py` (Spanish versions: `thesis/thesis es/make_figures_es.py`).
5.  Simulations: `analysis/simulations/run_simulations.py` (about 10 minutes; fixed seeds).

## II. quantMS parameters {.unnumbered}

quantMS 1.7.0 was run with `--add_decoys true` and `--add_triqler_output true`. For the unfiltered table, all FDR control points were set to 1.0: `--fdr_threshold`, `--run_fdr_cutoff`, `--psm_level_fdr_cutoff` and `--protein_level_fdr_cutoff`.

## III. Supplementary tables {.unnumbered}

Supplementary tables S1 to S12 are tab-separated files in the repository (Supplementary material I). Kleiner tables come from the unfiltered table; the same tables for the standard table (FDR ≤ 1 %) are in `analysis/kleiner_benchmark/results/filtered/`. Table S13 is in section IV.

| Table | Content | File |
|-------|---------|------|
| S1 | Strains whose name could not be matched to NCBI automatically, with the manual assignment and its source | `analysis/kleiner_benchmark/strain_names.tsv` |
| S2 | Fraction of each strain's intensity that is shared with other strains, and classification as sharing strain | `analysis/kleiner_benchmark/results/unfiltered/strain_sharing.tsv` |
| S3 | Headline metrics per arm and design: median x-fold error and IQR, L1 distance, signal on absent strains, log Pearson *r*, Spearman ρ, number of imputed estimates | `analysis/kleiner_benchmark/results/unfiltered/summary.tsv` |
| S4 | Expected and estimated share, log error and x-fold error for every strain, arm and design | `analysis/kleiner_benchmark/results/unfiltered/per_species.tsv` |
| S5 | Planned comparisons between arms: strata, medians, strains improved and worsened, Wilcoxon *p*, bootstrap confidence intervals, equivalence and non-inferiority | `analysis/kleiner_benchmark/results/unfiltered/stats.tsv` |
| S6 | Estimated share at every node of the species tree, per arm and design | `analysis/kleiner_benchmark/results/unfiltered/nodes.tsv` |
| S7 | Threshold analysis: EM at seven PEP thresholds, with and without 1 − PEP weighting | `analysis/kleiner_benchmark/results/unfiltered/threshold_sweep.tsv` |
| S8 | Signal on the strains absent from Constant and Protein, per arm (mean and range over biological replicates) | `analysis/kleiner_benchmark/results/unfiltered/absent.tsv` |
| S9 | Fold-change recovery between designs, per arm | `analysis/kleiner_benchmark/results/unfiltered/foldchange.tsv` |
| S10 | Simulation studies A--C: mean metrics per arm and setting | `analysis/simulations/results/summary.tsv` |
| S11 | Simulation studies A--C: paired tests between arms | `analysis/simulations/results/stats.tsv` |
| S12 | Simulation study D: leaves-only versus all-ranks model | `analysis/simulations/results/studyD_summary.tsv` |

## IV. Composition of the mock community {.unnumbered}

::: {custom-style="Leyenda"}
**Table S13.** Strains of the mock community: code of @kleiner2017, organism, group, class and expected protein proportion in each design (%). --: strain not added in that design. The three *Salmonella* strains are treated as one (LT2).
:::

| Code | Organism | Group | Class | Constant | Protein | Uneven |
|------|----------|-------|-------|---------:|--------:|-------:|
| ATN | *Agrobacterium tumefaciens* | Bacteria | Alphaproteobacteria | 2.47 | 4.26 | 5.65 |
| Am2 | *Alteromonas macleodii* | Bacteria | Gammaproteobacteria | 1.46 | 4.26 | 0.95 |
| BS | *Bacillus subtilis* | Bacteria | Bacilli | 4.90 | 4.26 | 0.79 |
| CV | *Chromobacterium violaceum* | Bacteria | Betaproteobacteria | 5.07 | 4.26 | 1.26 |
| Cup | *Cupriavidus metallidurans* | Bacteria | Betaproteobacteria | 1.48 | 4.26 | 15.52 |
| DVH | *Desulfovibrio vulgaris* | Bacteria | Desulfovibrionia | -- | -- | 0.95 |
| KF7 | *Ectopseudomonas oleovorans* | Bacteria | Gammaproteobacteria | 4.89 | 4.26 | 1.17 |
| K12 | *Escherichia coli* | Bacteria | Gammaproteobacteria | 2.18 | 4.26 | 5.79 |
| Ne1 | *Nitrosomonas europaea* | Bacteria | Betaproteobacteria | -- | -- | 0.08 |
| Nu1 | *Nitrosomonas ureae* | Bacteria | Betaproteobacteria | -- | -- | 0.54 |
| Nm1 | *Nitrosospira multiformis* | Bacteria | Betaproteobacteria | -- | -- | 0.21 |
| BXL | *Paraburkholderia xenovorans* | Bacteria | Betaproteobacteria | 0.48 | 4.26 | 0.43 |
| PaD | *Paracoccus denitrificans* | Bacteria | Alphaproteobacteria | 1.36 | 4.26 | 0.92 |
| PD | *Pseudomonas denitrificans* | Bacteria | Gammaproteobacteria | 3.77 | 4.26 | 2.87 |
| Pfl | *Pseudomonas fluorescens* | Bacteria | Gammaproteobacteria | 5.05 | 4.26 | 6.70 |
| 841 | *Rhizobium johnstonii* 3841 | Bacteria | Alphaproteobacteria | 2.38 | 4.26 | 0.92 |
| VF | *Rhizobium leguminosarum* bv. viciae VF39 | Bacteria | Alphaproteobacteria | 1.27 | 4.26 | 2.25 |
| AK199 | *Roseobacter* sp. | Bacteria | Alphaproteobacteria | 2.79 | 4.26 | 1.60 |
| LT2 | *Salmonella enterica* | Bacteria | Gammaproteobacteria | 7.67 | 12.78 | 33.77 |
| 137 | *Staphylococcus aureus* | Bacteria | Bacilli | 0.21 | 4.26 | 0.96 |
| 259 | *Staphylococcus aureus* | Bacteria | Bacilli | 0.16 | 4.26 | 1.64 |
| SMS | *Stenotrophomonas maltophilia* | Bacteria | Gammaproteobacteria | 3.06 | 4.26 | 8.02 |
| HB2 | *Thermus thermophilus* | Bacteria | Deinococci | 2.64 | 4.26 | 1.68 |
| NV | *Nitrososphaera viennensis* | Archaea | Nitrososphaeria | 0.19 | 4.26 | 0.82 |
| CRH | *Chlamydomonas reinhardtii* | Eukaryote | Chlorophyceae | 44.99 | 4.26 | 4.00 |
| ES18 | Enterobacteria phage ES18 | Bacteriophage | Caudoviricetes | 0.31 | 0.41 | 0.09 |
| F2 | Enterobacteria phage f2 | Bacteriophage | Leviviricetes | 0.42 | 0.41 | 0.08 |
| M13 | Inovirus M13 | Bacteriophage | Faserviricetes | 0.74 | 0.41 | 0.15 |
| F0 | Salmonella phage Felix O1 VT1 | Bacteriophage | Caudoviricetes | 0.04 | 0.41 | 0.09 |
| P22 | Salmonella phage P22 | Bacteriophage | Caudoviricetes | 0.01 | 0.41 | 0.11 |

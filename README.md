# Secretory signal peptide prediction — Group 9

Laboratory of Bioinformatics II · MSc in Bioinformatics · University of Bologna · 2026–2027

We compared a **von Heijne position-specific weight matrix** and a **radial basis function (RBF) support vector machine** for detecting cleavable secretory signal peptides in eukaryotic proteins. On the same held-out benchmark of 2,038 proteins, the SVM achieved an MCC of **0.853**, compared with **0.657** for von Heijne. Both methods made more false positives among proteins with an early transmembrane helix.

[Dataset](#dataset) · [Methods](#methods) · [Results](#results) · [Limitations](#limitations) · [Reproduce the analysis](#reproduce-the-analysis) · [Contributions](#contributions)

## Dataset

A secretory signal peptide directs a protein into the secretory pathway and is typically cleaved during or after translocation into the endoplasmic reticulum. Its hydrophobic region can resemble a transmembrane helix. The task here is to detect whether a signal peptide is present from the protein sequence alone. Annotated cleavage sites are used during training; cleavage-site prediction itself was not evaluated.

We collected reviewed, non-fragment eukaryotic UniProtKB entries (release 2026_03), with protein-level evidence of existence and at least 40 residues. Positives required experimental evidence of a signal peptide, a known cleavage site, and a signal peptide at least 14 residues long. Negatives had no signal peptide annotation and required experimental localization to the cytosol, nucleus, mitochondrion, plastid, peroxisome, or cell membrane. The [negative dataset collection record](data/raw/negative_collection.json) contains the query, release, and checksums.

| Stage | Positives | Negatives | Total |
|---|---:|---:|---:|
| Downloaded candidates | 2,972 | 20,974 | 23,946 |
| After filtering | 2,956 | 20,974 | 23,930 |
| MMseqs2 representatives | 1,104 | 9,082 | 10,186 |
| Training set | 883 | 7,265 | 8,148 |
| Held-out benchmark | 221 | 1,817 | 2,038 |

We clustered positives and negatives separately with MMseqs2 and retained one representative per cluster. We split the representatives into training (80%) and benchmark (20%) sets and divided the training set into five stratified folds, using seed 42. The sequence logo below summarizes residue preferences around the annotated cleavage sites in the training positives. The [benchmark cleavage-site logo](figures/cleavage_site_logo_benchmark.png) shows the same positions for the held-out positives.

![Training sequence logo spanning positions −13 to +2 around the signal peptide cleavage site](figures/cleavage_site_logo.png)

**Figure 1. Cleavage-site sequence logo for the training positives.** Cleavage occurs between positions −1 and +1. The heights of the residue letters show which amino acids are favored at each position. The von Heijne matrix uses this position-specific information to score candidate windows.

## Methods

```mermaid
flowchart TD
    A["UniProtKB collection and filtering"] --> B["Clustering and stratified split"]
    B --> C["Five training folds"]
    B --> D["Held-out benchmark"]
    C --> E["von Heijne matrix"]
    C --> F["RBF SVM"]
    E --> G["Model comparison"]
    F --> G
    D --> G
```

**Von Heijne.** We used 15-residue windows around known cleavage sites in the training positives to estimate a position-specific weight matrix. Residue counts at each position used a pseudocount of 1 and were converted to log-odds scores against Swiss-Prot amino acid frequencies. At prediction time, the model scans the first 90 residues and uses the highest valid window score. In each cross-validation run, three folds fit the matrix, one selected the MCC-maximizing cutoff, and one measured performance. The final cutoff (6.49) was selected using out-of-fold scores from the training set, and the final matrix was fitted on all training positives.

**SVM.** The features were N-terminal amino acid composition, the maximum, mean, and peak position of a Kyte–Doolittle profile (a five-residue window over the first 40 residues), and net charge over residues 1–10. The length of the composition window was the median signal peptide length in the corresponding training fold. Nested cross-validation used four inner folds to tune the feature count, `C`, and `gamma` by MCC, and five outer folds to estimate performance. Features were ranked by random-forest importance and standardized within each training split. The SVM used balanced class weights. After a final grid search on all five training folds, the model retained all 24 features (`C = 1`, `gamma ≈ 0.0833`) and was refitted on the full training set.

## Results

MCC was the primary metric because only 221 of the 2,038 benchmark proteins were positive. An all-negative classifier would score about 89% accuracy while detecting no signal peptides. The two models used different cross-validation procedures, so their direct comparison is on the shared held-out benchmark.

| Method | Training CV MCC (mean ± SE) | Benchmark MCC | Precision | Recall | F1 | Accuracy | ROC AUC | Average precision |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| von Heijne | 0.665 ± 0.016 | 0.657 | 0.708 | 0.679 | 0.693 | 0.935 | 0.953 | 0.780 |
| SVM | 0.806 ± 0.003 | 0.853 | 0.840 | 0.900 | 0.869 | 0.971 | 0.981 | 0.914 |

![ROC and precision–recall curves for both methods on the held-out benchmark](results/benchmark_curves.png)

**Figure 2. ROC and precision–recall curves on the held-out benchmark.** Both curves use the same 2,038 proteins for each model. Average precision summarizes the precision–recall curve.

See the [benchmark metrics and confusion counts](results/benchmark_metrics.tsv), [von Heijne cross-validation results](results/von_heijne_cv.csv), and [SVM nested cross-validation results](results/svm/svm_nested_cv_per_fold.csv).

**Where the models made errors.** Among 185 negatives with a transmembrane helix starting within the first 90 residues, von Heijne produced 28 false positives (15.1%) and the SVM produced 19 (10.3%). Among 1,632 negatives without an early helix, the rates were 2.1% and 1.2%, respectively. The [transmembrane comparison table](results/benchmark_tm_false_positives.tsv) gives the full breakdown. The [kingdom-level error table](results/benchmark_kingdom_errors.tsv) reports false positives and false negatives for both models. Some groups contain very few positives (for example, 5 in the “Other” group), so these rates are descriptive.

### Additional figures

| Dataset characterization | Training | Held-out benchmark |
|---|---|---|
| Protein length | [Training plot](figures/training_protein_length_comparison.png) | [Benchmark plot](figures/benchmarking_protein_length_comparison.png) |
| Signal peptide length | [Training plot](figures/training_sp_length_distribution.png) | [Benchmark plot](figures/benchmarking_sp_length_distribution.png) |
| Signal peptide amino acid composition | [Training plot](figures/training_sp_amino_acid_composition.png) | [Benchmark plot](figures/benchmarking_sp_amino_acid_composition.png) |
| Taxonomic distribution | [Kingdoms](figures/training_kingdom_distribution.png) · [Species](figures/training_species_distribution.png) | [Kingdoms](figures/benchmarking_kingdom_distribution.png) · [Species](figures/benchmarking_species_distribution.png) |

For the SVM, see the [feature distributions](results/svm/svm_feature_boxplots.png), the [feature comparison for missed positives](results/svm/svm_fn_features.png), and their [signal peptide length distribution](results/svm/svm_fn_sp_length.png).

## Limitations

The committed training and benchmark sets share no UniProt accession or identical full-length sequence, but clustering within each class does not eliminate all similarity across the split. A follow-up MMseqs2 search detected training matches for **55 of 2,038 benchmark proteins (2.7%)** at ≥30% sequence identity and ≥40% alignment coverage of both sequences. On the remaining 1,983 proteins, MCC was **0.661 for von Heijne** and **0.848 for SVM**, using the existing predictions without retraining. This is a sensitivity check on the original benchmark, not a second independent test. The [training–benchmark match table](results/benchmark_training_matches.tsv) records all 65 matches, with one row per benchmark–training pair and 55 unique benchmark accessions.

The class proportions and taxonomy reflect the UniProt selection criteria, and the negative labels are based on available annotations and localization evidence. The benchmark therefore supports a comparison on this dataset; the results do not establish performance on a different proteome or a benchmark separated by protein family.

## Reproduce the analysis

Use Python 3.12 and run these commands from the repository root:

```bash
python -m pip install -r requirements.txt

python filter_positives.py
python filter_negatives.py
python -m src.preprocessing

python -m src.visualization
python -m src.models
python -m src.svm
python -m src.benchmark
```

The preprocessing script regenerates the split and fold assignments from the committed cluster representatives. The MMseqs2 clustering used `--min-seq-id 0.3 -c 0.4 --cov-mode 0 --cluster-mode 1`. To regenerate the sequence logos, install [Ghostscript](https://ghostscript.com/), run `python -m pip install weblogo==3.7.12 setuptools==80.9.0`, then run `python -m src.visualization --logos`. The live UniProt query in `collect_negative_candidates.py` can return different records as UniProt releases change; use the committed inputs to reproduce the results above.

<details>
<summary>Reproduce the training–benchmark similarity check</summary>

This check used MMseqs2 build `ae60ef6964f3de689139bcfe290d9fad18f70b06` with the benchmark as the query, the training set as the target, and the default E-value cutoff of 0.001. From the repository root in a Bash shell:

```bash
audit_dir=$(mktemp -d)
cat data/splits/train_pos.fasta data/splits/train_neg.fasta > "$audit_dir/train.fa"
cat data/splits/benchmark_pos.fasta data/splits/benchmark_neg.fasta > "$audit_dir/bench.fa"

mmseqs easy-search "$audit_dir/bench.fa" "$audit_dir/train.fa" \
  "$audit_dir/hits.tsv" "$audit_dir/tmp" \
  --min-seq-id 0.3 -c 0.4 --cov-mode 0 --threads 4 -s 7.5 \
  --format-output query,target,pident,qcov,tcov,evalue

cut -f1 "$audit_dir/hits.tsv" | sort -u > "$audit_dir/excluded_accessions.txt"
wc -l "$audit_dir/excluded_accessions.txt"
```

The count is 55. To reproduce the sensitivity analysis, remove these accessions from both [von Heijne predictions](results/von_heijne_benchmark_predictions.tsv) and [SVM predictions](results/svm/svm_benchmark_predictions.tsv), then compute MCC from the `label` and `pred` columns of each remaining table.

</details>

## Contributions

| Group member | Main contribution |
|---|---|
| Mir Ako Ali | UniProt data collection and annotation filtering |
| Kiarash Arjmand | Data preprocessing, clustering, training and benchmark splits, and dataset visualization |
| Pandiselvam Naveen | von Heijne implementation and cross-validation |
| Samarth Patrike | SVM implementation, feature extraction, and nested cross-validation |

## References

- von Heijne G. (1986). [A new method for predicting signal sequence cleavage sites](https://doi.org/10.1093/nar/14.11.4683). *Nucleic Acids Research*, 14, 4683–4690.
- Steinegger M, Söding J. (2017). [MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets](https://doi.org/10.1038/nbt.3988). *Nature Biotechnology*, 35, 1026–1028.

# Mouse tumour models and human molecular subtypes

Locked gene-order diagnostic panels, cross-species scoring software, source CSV tables and standalone interactive offline atlas for **"A pan-cancer dual-reference framework and interactive atlas for matching mouse tumour models to human molecular subtypes across six cancers"**.

## Live web app & quick start

- **Online interactive atlas & zero-install browser scorer:** https://jianh-huang.github.io/PanCancer_MouseSubtype_Benchmark/
  - Browse all 129 core mouse groups across six cancers and 19 molecular subtypes, inspect matched normal-tissue baselines, or open **Tab 5 (`Score New Data`)** to upload/paste any mouse expression matrix (`CSV`/`TSV`, Mouse or Human gene symbols) and compute subtype scores, pair-coverage QC and dual-reference calibration locally in your browser.
- **Offline use:** Open `offline_atlas/PanCancer_MouseSubtype_Atlas.html` directly in any browser (no internet connection or server required) to explore the six-cancer model finder, dual-reference calibration plots and uncertainty intervals offline. Run the commands below from this folder to verify scoring, test the model finder and redraw Figure 1:

```bash
Rscript tests/test_end_to_end_scoring.R
python3 -m unittest discover -s tests -v
mkdir -p figures
LANG=en_US.UTF-8 Rscript six_cancer_pipeline/make_figures_v8.R . Figure_1
```

If Node.js is installed, `node tests/test_offline_finder.cjs` also exercises the interactive HTML filters and CSV export. The flat CSV files in `supplementary_data/` correspond 1-to-1 with the worksheets in `VIEW_Source_Tables.xlsx` (`Tables S1–S14`; `Tables S14` and `S14b` are stored as `Supplementary_Data_0_*.csv` and `0b_*.csv` for pipeline compatibility).

## Score new data

No other files are needed.

| Path | Contents |
|---|---|
| `R/gene_order_benchmark.R` | Loads a locked panel and scores an expression matrix. Ties count as 0.5. It can also train a panel from **one** human discovery cohort. The CRC panel used two, so use `six_cancer_pipeline/verify_panel_rebuild.R` to rebuild it. |
| `locked_panels/` | Ten panels: one for each of the six cancers, and four for other HCC taxonomies (Hoshida, HuMo, Lee and Woo). |
| `python/within_study_contrast.py` | Within-study permutation and bootstrap functions. |
| `examples/`, `tests/` | GSE84447 example and tests. |
| `six_cancer_pipeline/` | Analysis, figure and atlas scripts. |
| `upstream_scripts/` | Scripts that made the inputs to the pipeline. See its README. |

Run the tests from this folder:

```bash
Rscript tests/test_end_to_end_scoring.R
```

```bash
python3 -m unittest discover -s tests -v
```

The R test reproduces the reported TRU medians: 66.25 for tumours and 58.75 for normal lung (difference +7.50). It also tests missing values and genes. The Python tests check the within-study functions and confirm that HCC labels are read in only one place and, in the full project, match the separate Python reader.

### Check coverage before using a score

`score_gene_order_panel()` counts the usable gene pairs in each sample. A pair is usable only if both genes are in the matrix and neither value is missing. Four columns report coverage:

| Column | Meaning |
|---|---|
| `pairs_evaluated` | Usable pairs in this sample |
| `pairs_in_panel` | Pairs in the panel |
| `min_pairs_per_contrast` | Usable pairs in the contrast that has the fewest |
| `coverage_status` | `complete`, `partial` (some pairs are missing) or `missing_contrast` |

If a sample has no usable pairs in a contrast, both subtypes in that contrast get `NA`, and so does the preferred subtype. Scores are never averaged over the remaining contrasts. `min_pairs` sets a higher minimum for each contrast. **No minimum has been validated**, so treat `partial` scores with caution: with one usable pair, a two-class panel can still give a score of 0 or 100.

One gene pair changes a score by `100 / (20 * (K - 1))` points for `K` subtypes: 5 points for two subtypes, 2.5 for three and about 1.7 for four. Keep this in mind when comparing small differences. Compare each tumour group with matched non-tumour tissue as well as with patients.

## Redraw the figures

`six_cancer_pipeline/make_figures_v8.R` draws Figs. 1-7 and Supplementary Figs. 1-6 from the tables in `supplementary_data/`. Pass the folder that contains `supplementary_data/` and `figures/`:

```bash
Rscript six_cancer_pipeline/make_figures_v8.R /path/to/package
```

Add one or more names, such as `Figure_6`, to draw only those figures. The script stops if a data point falls outside a plot, or if selected values and sample numbers do not match the source tables.

`six_cancer_pipeline/build_interactive_web_atlas.py` rebuilds the offline atlas from the same tables. It must stay in its original place inside the package. The default finder includes eligible candidates and retains full-pool competition ranks when users search. The full-tissue view and CSV retain eligibility reasons and expression units. The build checks every first-place group against Table S1c.

## Repeat the full analysis

This requires public TCGA and GEO data, plus the 36 author-generated liver profiles listed in the analysis manifest. `Supplementary_Data_7b_All_GSE_Registry.csv` lists the 46 GEO series (45 mouse and one human). Each script finds the analysis folder from its own location, five folders above `six_cancer_pipeline/`. Set `PANCANCER_BASE` to use another folder. Input files within that folder may still need their paths edited. Some scripts also use intermediate files that are not included here. Run the scripts in this order:

0. Before running other analyses, export this release’s labels with `python3 six_cancer_pipeline/core_helpers/export_hcc_labels.py /path/to/HCC_MOUSE_MODEL`, then run `Rscript six_cancer_pipeline/prepare_hcc_inputs.R`. The exporter uses `geo_labels.py` and the 36-sample in-house manifest. The R script subsets raw counts before scoring and validates every HCC iCluster sample score and all five classifications against the released data. The scripts in `upstream_scripts/` provide the underlying analyses. The exported labels (`core_helpers/hcc_labels/`) and the scores that `prepare_hcc_inputs.R` writes to `core_helpers/hcc_inputs/` are included, so users without the full project can skip this step. The exporter needs the authors' project, including `geo_labels.py`, which is not part of this release.
1. `run_luad_prad_gene_order.R`
2. `run_gse304115_therapy.R`
3. `recompute_revised_analyses.R`
4. `run_hcc_multitaxonomy_benchmark.R`
5. `run_v3_comprehensive_revision.R`
6. `run_v4_final_polish_audits.R`
7. `run_v5_final_closure.R`
8. `run_v6_submission_closure.R`
9. `run_v7_final_audit.R`
10. `apply_hcc_updates.R`
11. `run_genotype_analysis.R`
12. `run_human_calibration.R`
13. `run_human_driver_frequencies.R`
14. `run_expression_programmes.R`
15. `run_v8_review_revision.R`
16. `run_reference_sensitivity.R`
17. `make_figures_v8.R`
18. `build_interactive_web_atlas.py`

Steps 1–9 implement earlier definitions of labels, patient sets, driver denominators and length normalisation, and can overwrite tables changed by steps 10-16. Always rerun steps 10-18 afterwards.

**Step 10 applies the release HCC labels and corrects patient percentiles** and recalculates every table that used the samples. It also writes Table S14b, which lists every HCC label that differs from the source workbook and the GEO evidence:

- It corrects two patient percentiles in Table S11, which had missed a patient with the same score as the mouse group: TCGA iC3 (52.6, now 57.9) and Hoshida S3 (25.0, now 29.2).
- It splits the GSE273806 label `Ctnnb1_MYC_p53` into two genotypes that GEO lists separately: p53fl heterozygous (DP19-DP25) and p53fl homozygous (DP26-DP32).

**Step 11 analyses the GSE273806 genotypes.** Among *Ctnnb1*-positive, *MYC*-positive genotypes, *Pten* deletion and AAV-Cre dose match exactly, so their effects cannot be separated. The permutation tests do not account for dose and are descriptive. Table S10h gives the GEO genotype, dose and sex of each tumour, and 10i gives the comparisons by dose.

This step also checks the recorded sex of all 153 tumours against Y-linked genes. Two genotypes include both sexes. In one of them, the median iC1 score is 72.5 in males and 43.75 in females. The males and females come from different cohorts, so this does not show an effect of sex. The groups were not split, because the difference was found after the main analysis. Table S10j compares the sexes, and 10k repeats the *Pten* comparison with males only.

**Step 12 calculates the patient tumour-minus-normal differences (Fig. 1c).** It scores patients with the locked panels and updates the human columns of Table S1 and of the TCGA iCluster rows in Table S11. Except in CRC, the patients are the ones the classifiers used. This step stops if any Table S1 value outside PAAD and HCC changes.

- **Expression matrix.** Patients and normal tissue must be scored in the matrix the classifier used, because the patient median and Q25 come from its held-out scores. Except in CRC, where the held-out patients come from a different cohort, the step stops if it cannot reproduce those scores. PRAD may differ by up to 2.5 points, because *OCLN* is missing and one pair cannot be used.
- **HCC** uses STAR counts, like its classifier. Earlier versions used RSEM for Fig. 1c. The RSEM results are now a sensitivity analysis (Table S1f), and 1h gives both sets of scores for each labelled patient and normal liver. With RSEM, the patient iC1 median falls from 80 to 77.5. Five of the 25 groups with same-study liver then meet both iC1 criteria, instead of three (Table S6j).
- **Units.** The files in the `TCGAplot` folder hold log2(RSEM + 0.1), scaled so that the upper quartile of each sample is about 1,000. They are not TPM. No patient matrix is normalised for gene length.
- **PAAD** uses all 142 ductal adenocarcinomas. The earlier set of 76 high-purity tumours included seven with other histologies. Three of these were adenosquamous and Basal-like, and they moved the Basal-like difference from +16.25 to +21.25. Purity does not explain the change: the 69 high-purity ductal adenocarcinomas also give +16.25.
- **CRC** uses CMScaller calls for 359 TCGA tumours. Published labels were available for only 63, and all of those were used for training. In the 62 tumours with both labels, CMS3 is +29.2 (published labels) or +31.7 (CMScaller). With CMScaller labels, it is +15.0 in the tumours that were not used for training. Overfitting or differences between the patients could explain this, and these data cannot separate the two.
- **Table S1f** repeats the calculation in other patient sets, including held-out patients. For CRC, these are held-out GSE39582 patients, compared with 19 non-tumour mucosae. Table S1g lists the labels of 150 PAAD patients and all 380 screened CRC patients, and whether Figs. 1c, 4a and 7a,b used them. Step 13 adds `mutation_data` and `in_driver_frequencies`, so always run it after step 12.
- **A difference below +20 does not show that a subtype is differentiated.** In Table S1, `human_passes_20` records the threshold and `described_as_differentiated` records the interpretation.

**Step 13 calculates the human driver and pathway frequencies.** A patient is counted only if they have the data needed to find the alteration. Earlier tables used every patient with a subtype label as the denominator for HCC and BRCA. This step corrects that and, outside PAAD, stops if the number of altered patients differs from the earlier table. PAAD uses only the 69 high-purity ductal adenocarcinomas, because mutations can be missed in low-purity tumours. With all 142, the *KRAS* frequency in Basal-like tumours falls from 93% to 71%. The script first checks that the earlier 76 patients still give the earlier counts. PAAD and CRC patients come from Table S1g (`eligible_for_driver_frequencies`), so run step 12 first. This step then marks the patients who also have mutation data and are counted in Fig. 4a (`in_driver_frequencies`): 69 in PAAD and 339 of 359 in CRC. This step needs an internet connection, because it reads BRCA and PAAD data from the public cBioPortal API. It writes one row per patient to Table S3c and calculates everything else from that table. To recalculate the frequencies from 3c without the source data, run:

```bash
Rscript six_cancer_pipeline/run_human_driver_frequencies.R --from-patient-table
```

In PRAD, *PTEN* and *RB1* loss includes single-copy loss, and *MYC* gain includes low-level gain. Table S3 also gives narrower definitions.

**Step 14 scores the expression programmes (Fig. 7a,b).** In earlier versions, only the mouse data were length-normalised. The patient matrices hold counts or RSEM values that are not length-normalised, so the two species were not comparable. Now both are normalised, each with its own median spliced transcript lengths (Ensembl 113 for human, GENCODE VM25 for mouse). This step stops if the scores in the original units, or the random gene sets in those units, differ from the existing tables.

Table S4e repeats the analysis in five ways: as deposited, counts in both species, length-normalised (the main analysis), coding transcripts only, and mouse lengths in both species. The CAF programme is lower in mouse tumours in six cancers in two of these versions and in five in the other three. PRAD is the only cancer where the CAF, CD8-related or IFN-γ score is ever not lower.

These environment variables help check steps 10-16:

| Variable | Effect |
|---|---|
| `PANCANCER_SD_DIR` | Updates another folder of tables, such as a copy, instead of the package tables (steps 10-16) |
| `PANCANCER_BASE` | Uses another analysis folder instead of the one found from the script's location |
| `HCC_P53FL=merged` | Keeps the earlier `Ctnnb1_MYC_p53` label (steps 10, 11 and 15) |

**Step 15 compares HCC models with non-tumour liver (Fig. 6)** and makes the other final changes to the tables.

Twenty-five groups from 14 studies have non-tumour liver from the same study. Eighteen of them have a reference in the original compilation. A check after the initial analysis found liver for the other seven groups, from six studies:

- **In the count matrix but not in the sample sheet:** GSE205130, GSE215753, GSE242953, GSE276089 and GSE67790. `EXTRA_LIVERS` in `core_helpers/hcc_sample_updates.R` lists these livers by sample and GSM. The sample sheet is not changed.
- **Already in the sample sheet (type P):** the 14 paired peritumour livers from GSE215098.

Before using the added livers, the script reproduces all 77 existing control scores and the scores of all 49 tumours in the six studies. It also checks the added livers' GEO titles against the local GEO files for GSE242953, GSE276089 and GSE67790. The titles for GSE205130 and GSE215753 were checked on the GEO website. Table S6i lists all 18 studies in the candidate pool, where their liver was recorded and how their tumour samples are described.

- **Without the seven added groups, *AKT;MYC* would be the only group to meet both iC1 criteria with matched liver.** With all 25 groups, two public groups from GSE242953 also meet them.
- **On iC2, only GSE67790 is above its matched liver, by one gene pair.** GEO describes these samples as liver extract and does not report tumour dissection. This group is kept, marked in Table S14 and 6i, and left out of one summary in Table S6h.
- **Three GSE276089 livers received a high AAV-Cre dose.** Many of their hepatocytes may carry the activated oncogenes, so these livers are used only in a sensitivity analysis.
- In Table S6c, `rank25_*` columns rank all 25 groups. `rank18_*` columns rank the 18 groups with a compiled reference.

The other changes are:

- how much the results depend on individual held-out patients. Table S6j leaves out one HCC patient at a time, resamples the patients, and repeats the analysis with RSEM scores. The panels, mouse groups and liver references stay fixed. **Leaving out one of the 17 iC2 patients gives 10-14 groups at Q25 instead of 14, and resampling them gives a 95% interval of 0-21.** Three groups meet both iC1 criteria in every leave-one-out run. Resampling the 20 iC1 patients gives 3-5. Table S1i repeats the leave-one-out check for the 19 top groups. Only PAAD Classical changes: its top group equals Q25, and falls below it in 7 of 24 runs
- every resample of the two GSE67790 groups. The 95% interval of the iC2 difference is -1.25 to +10.0 (Table S12)
- the chance that six random HCC groups include one that meets both iC1 criteria, under four reference rules (Table S1e). **Twenty-five of the 54 groups have same-study liver.** The other 29 always use the fixed reference, so this is a sensitivity analysis
- a check that adding the 16 unpaired livers does not change the medians of the pooled mouse liver reference (Table S12). The high-dose livers are left out
- the β-catenin correlation in each genotype class, and tests of PDAC cell of origin
- LUAD ranking with animals as the resampling unit. The two GSE84447 primary tumour groups share eight animals, so they are resampled together
- the adjusted CAF result and the proliferation correlation within cancers (Table S12)

To check that the HCC, CRC, BRCA and PAAD panels can be rebuilt from the discovery data, run:

```bash
Rscript six_cancer_pipeline/verify_panel_rebuild.R
```

It trains the panels in memory, checks the gene pairs and their order against `locked_panels/`, and writes nothing.

`core_helpers/` contains the shared functions for reading, training and scoring. `hcc_sample_updates.R` lists the two p53fl genotypes and additional reference livers by sample, and reads genotype and dose from the GEO file. The R scripts read the frozen canonical HCC label export in `core_helpers/hcc_labels/`. Refresh it with `python3 six_cancer_pipeline/core_helpers/export_hcc_labels.py /path/to/HCC_MOUSE_MODEL` from the code package. The exporter calls the project’s `SP2_PanMouse_HumanSubtype/tool/geo_labels.py`. The separate reference-only file retains the three wild-type livers (GSE229764) identified in Table S6f. They were omitted by SP2 when it excluded the cell-line series and are included only in the pan-cancer liver reference. The historical field values in Table S14b are checked against the canonical export. The p53fl split is applied afterwards by `relabel_p53fl()`.

## Software

- R 4.3 or later: `data.table`, `ggplot2`, `patchwork`, `ggrepel`, `ggtext`, `ragg`, `survival`, `nlme`, `openxlsx`. Some analysis scripts also need Bioconductor packages, including `TCGAbiolinks`.
- Python 3.9 or later: `numpy`, `pandas`, `scipy`
- Arial font for the figures

## Licence

MIT. See `LICENSE`.

### Reference sensitivity analyses and Supplementary Fig. 6

Run `Rscript six_cancer_pipeline/run_reference_sensitivity.R` from this release after the sample-level tables and LUAD expression bundle have been produced. It checks all deposited-unit LUAD scores against Table S2b before writing Data 1j, 2d–2h and 6k, to `PANCANCER_SD_DIR` if that is set. The script uses the existing LUAD bundle under `expansion_6cancer_2026-11-29/results`, the GSE164758 HOMER FPKM matrix (including its submitted Length column), the orthologue map, GENCODE VM25 and the Ensembl 113 human GTF. Data 2g gives individual leave-one-patient-out thresholds and the two symmetric length-normalised comparisons. Data 2h gives all three scores per held-out patient and unit definition. Data 6k includes each paired patient’s classifier split and STAR and RSEM differences. Run `Rscript six_cancer_pipeline/make_figures_v8.R /path/to/this-release Supplementary_Figure_6` to draw Supplementary Fig. 6 from those tables. Set `LANG=en_US.UTF-8` for R.


### Human holdout centroid comparison

Run `Rscript six_cancer_pipeline/run_centroid_score_audit.R` with the same input cohorts as the original validation. It checks the original AUROCs, sample counts and accuracies before writing the class-specific comparison (9e) and the held-out patient scores (9f). For subtype k, the competitor margin is the correlation to centroid k minus the highest correlation to another centroid. The predictions from the two readouts must agree for every patient.


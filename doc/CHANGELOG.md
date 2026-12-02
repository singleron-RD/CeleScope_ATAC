## [2.0.2] - 2026-12-01
 - atac: Add umap coordinate file in outs directory.

## [2.0.1] - 2026-11-25
 - atac: Add `--force_rna_barcode` to convert ATAC barcode to RNA barcode.

## [2.0.0] - 2026-10-23
 - spatac: Add snap.pp.filter_cells step.
 - atac, spatac: Optimize dimension reduction parameters.
 - atac: Use `snapatac2` to improve dimension reduction and cluster analysis.
 - arc: Add `RNA demultiplexing` metric.

## [1.9.2] - 2026-10-20
 - atac, spatac: Fix `Confidently mapped read pairs` metric that include mt reads.
 - atac, spatac: Add `Non-nuclear read pairs` metric.
 - spatac: Adjust the resolution to 0.3.

## [1.9.1] - 2026-10-09
 - spatac: Use `snapatac2` to improve dimension reduction and cluster analysis.
 - spatac: Import fragment file as adata instead of peak matrix.
 - atac, spatac: Fix `Median high-quality fragments per cell` metric.
 - atac, spatac: Add `readSupport` column in cell qc file.

## [1.9.0] - 2026-09-07
 - atac, spatac: Use `bedtools` to count fragments in peaks.
 - spatac: Add raw fragment count png.
 - spatac: Use in-tissue barcode to run LSI.
 - spatac: Swap barcode order.
 - arc: Read raw matrix instead of filtered matrix.
 - arc: Replace `cells` with `match` step.
 - arc: Do not run rna cells step.
 - arc: Remove merge report, Modify report format.
 - conda install `pybedtools`

## [1.8.6] - 2026-07-30
 - Add multi arc report while providing match_dir.
 - Use in_tissue_barcodes to collect `Spots` metrics.
 - Fix `count_overlap_peak` function that cause partial overlaps were missed.
 - Fix `Fraction of Fragments Overlap with Peaks in Cells` metric.

## [1.8.5] - 2026-06-29
 - Change the 4th column of mapfile to spatial directory.
 - Change log_fragment_count_png and cluster_png based on tissue image and position list.
 - Add StaticPlot in plotly_plot.
 - Convert tissue image to RGB channel.
 - Fix hires_nocrop_spatial using in_tissue barcode.
 - Replace `log_fragments` with `fragment_counts` in hires_nocrop_spatial.
 - Add Spatial directory output

## [1.8.4] - 2026-05-12
 - Add spatial atac pipeline.
 - Change the default genome version from Ensembl 99 to Ensembl 109.
 - Update spatac bclist.

## [1.8.3] - 2026-03-24
 - Replace `TSS enrichment score` with `Median of TSS enrichment score`.

## [1.8.2] - 2026-01-24
 - Add cells step to keep the cell numbers of RNA and ATAC consistent.
 - Filter ATAC cells while providing match_dir.
 - Add `--out_sam` parameter to output SAM file.

## [1.8.1] - 2025-12-17
 - Add `--keep_mt` parameter to keep mitochondrial gene in fragments.
 - Modify the default values of some parameters to avoid mismatch cell numbers when providing scRNA match_dir.
 - Replace `Median of TSS enrichment score` with `TSS enrichment score`.
 - Fix abnormal color of the barcode rank plot.

## [1.8.0] - 2025-11-14
 - Remove episcanpy package.
 - Delete mitochondrial gene in fragments.
 - Replace LSI-method with PCA.

## [1.7.1] - 2025-08-25
 - Update python version to 3.9.
 - Update some packages version.
 - Add `run_snapatac2` function to compute TSSe.
 - Add `Median of TSS enrichment score` metric to evaluate ATAC-seq.

## [1.7.0] - 2025-08-22
 - Replace Seurat and Signac with epiScanpy.
 - Remove redundant conda and R packages.
 - Replace umap-plot with tSNE-plot.
 - Add `--removed_barcodes` parameter.

## [1.6.0] - 2025-08-05
 - Bug fix: Negative count value in peak count file.

## [1.5.2] - 2025-07-23
 - Remove barcode-whitelist when mapping.
 - Replace with scRNA barcode in barcode step.

## [1.5.1] - 2025-07-04
 - update atac-V3.1 pattern.

## [1.5.0] - 2025-05-20
 - Match scRNA barcodes if provide 4th column in mapfile.
 - Delete GGTGGGTGGGTG in 884K-2025 barcode list file.

## [1.4.0] - 2025-01-10
 - add atac-V3 pattern.

## [1.3.0] - 2025-01-10
 - Bug fix: Cannot install gtfToGenePred.
 - Fix plotly version==5.24.1.

## [1.2.0] - 2024-12-10
 - Add mkref step.

## [1.1.0] - 2024-11-29
 - Add --coef for auto peak-cutoff.

## 2024-09-27
 - Add Fragment distribution plot in html.

## 2024-09-06
 - Change the default value of --peak_cutoff to auto to improve cell filter.
 - Add parameter --expected_target_cell_num.
 - Fix error in checkna(X): Missing values found in 'X'.

## 2024-08-07
 - Auto detect chemistry from R1-read.
 - Remove bclist parameter.

## 2024-05-22
 - Use chromap-0.2.6 to avoid mapping fragments error.

## 2024-04-09
 - Add scatac peakcount and scatac filter script to generate h5 matrix file.
 - Replace separator to (":", "-") in h5 file to avoid error of downstream analysis.
 - No longer use Maestro package.

## 2024-02-28
 - Fix `Fraction of fragments overlap with promoter in cells` Metric.
 - Add gtfToGenePred script to generate promoter file.
 - Support customized species analysis.

 ## 2023-12-01
 - Add Saturation Metric `Percent duplicates` .
 - Avoid load ensdb error: Replace Maestro with Seurat to run dim reduction.
 - Modify outs dir.
 
 ## 2023-10-20
 - Do not use giggle to annotate cell type.
 - Use multiprocessing to count overlap peaks.
 - Improve speed and Reduce memory usage.

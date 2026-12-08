# datasets v0.2.0 (unreleased)

* NEW FUNCTIONALITY: `loaders/spatial/stpuppeteer` and `workflows/spatial/load_stpuppeteer` load a simulation of STPuppeteer (a simulator of transcript-level spatial data) as a raw spatial dataset, with the truth of the simulation (cell types, cell and nucleus polygons, the cell that produced each transcript, which transcripts leaked) as ground truth. `counts` count the transcripts by the cell polygon they lie in, `counts_true` by the cell that made them. The store says it is simulated, with the simulator's commit, seed and settings, in its attrs. An optional, provisional `protein` table pairs the simulated RNA with the measured protein of the real cells a layout came from. Process it with `process_spatial`.

* DEPRECATION: The openproblems v1 loaders and workflows (`openproblems_v1`, `openproblems_v1_multimodal`, `process_openproblems_v1`, `process_openproblems_v1_multimodal`) are deprecated. Published benchmark results that use the v1 datasets remain, but no new v1 datasets are built.

* MINOR CHANGE: Bump Viash to 0.9.7.

* MAJOR CHANGE: Split the scRNA-seq workflows into loading and processing. `load_cellxgene_census` and `load_openproblems_op3` (optionally subsample and) write a raw dataset, and `process_scrnaseq` turns any raw dataset into a common dataset with a single normalisation (log CP10k). They replace `process_cellxgene_census` and `process_openproblems_op3`.

* NEW FUNCTIONALITY: `validation/validate_dataset` checks a raw or common dataset against its format in `src/api`. The load and process workflows run it before publishing, so an invalid dataset fails the run.

* MINOR CHANGE: `load_cellxgene_census` requires a dated Census release, since `latest` and `stable` give different datasets over time.

* MAJOR CHANGE: Move to anndata 0.13 (base images v1.3.0), which writes zarr v3 with sharded arrays, so a dataset has far fewer files. `ANNDATA_AUTO_SHARD_ZARR_V3=1` makes the sharding explicit, and the deprecated `ANNDATA_ZARR_WRITE_FORMAT` is dropped. Test resources regenerated.

* BUG FIX: The Census and NeurIPS loaders no longer name the `var` index after the `feature_id` column, which anndata 0.13 refuses to write back after reading. `log_scran_pooling` no longer needs the `anndata` R package, and `atac_tfidf` no longer pins `numpy<2`, which held it on anndata 0.12.

* MINOR CHANGE: Pin BLAS, OpenMP and numba to 4 threads in every Docker image. The PCA (and with it the kNN graph) depended on the number of cores of the machine.

* MAJOR CHANGE: The NeurIPS 2021 and 2022 multimodal datasets are MuData stores (`raw.mudata.zarr`, `dataset.mudata.zarr`) with modalities `rna`, `prot` and `atac`, and the cell metadata once, in the global `obs`. `load_openproblems_neurips2021_bmmc` and `load_openproblems_neurips2022_pbmc` (optionally subsample and) write a raw dataset, and `process_multimodal` normalises each modality, computes an SVD embedding and selects highly variable features. They replace `process_openproblems_neurips2021_bmmc` and `process_openproblems_neurips2022_pbmc`. The file formats `file_multimodal_raw` and `file_multimodal_dataset` are now `mudata_zarr`; the deprecated v1 multimodal workflow keeps its two AnnData stores (`file_multimodal_v1_*`).

* NEW FUNCTIONALITY: `processors/split_mudata` and `processors/combine_mudata` split a MuData store into one AnnData per modality and back, so the single-modality components can process multimodal datasets. `validate_dataset` gains `--input_multimodal_raw` and `--input_multimodal_dataset`.

* BUG FIX: `processors/subsample` picks `--n_vars` features in each modality separately, so the gene expression of a CITE-seq dataset is no longer cut down to the number of proteins. The NeurIPS 2022 loader uses the Ensembl id as feature name when the source has no gene symbol, as in the Multiome data.

* MAJOR CHANGE: Raw scRNA-seq datasets must have CELLxGENE-style ontology term ids for the assay, cell type, developmental stage, disease, self-reported ethnicity, sex and tissue. The multimodal loaders use a new `file_multimodal_raw` spec, in which these stay optional.

* MAJOR CHANGE: Raw scRNA-seq datasets store the organism per cell in `obs['organism_ontology_term_id']` (required, NCBI Taxonomy) and `obs['organism']`, instead of `uns['dataset_organism']`. The CELLxGENE Census loaders fill it in from `--species` or the source h5ad, and the OP3 loader sets `NCBITaxon:9606`. The NeurIPS multimodal datasets do the same in their global `obs`, and spatial datasets in the `obs` of their table.

* BUG FIX: The loaders store `uns['dataset_reference']` and `uns['dataset_organism']` as lists, as declared in `src/api`, since a dataset can have several references and organisms. The OP3 loader takes both as arguments instead of hardcoding them.

* BUG FIX: `uns['pca_variance']` is declared as an `object` in `file_pca`, since `processors/pca` writes a dict.

* MINOR CHANGE: The OP3 loader adds these ontology term ids, based on its cell type annotation and the donor metadata in GEO.

* MINOR CHANGE: Component tests use the `cxg_mouse_pancreas_atlas` test resources instead of the deprecated `pancreas` ones. Its script now keeps every processing step.

* BUG FIX: `processors/pca` stored the explained variance and the variance ratio under each other's name in `uns['pca_variance']`.

* BUG FIX: `processors/svd` gains a `--seed` argument. Its randomized solver gave a different embedding in every run.

* BUG FIX: `processors/subsample` no longer fails when the `--keep_*` filters leave fewer cells than `--n_obs`.

* MINOR CHANGE: Failed Nextflow processes are no longer ignored, so a failing dataset fails the run.

* MAJOR CHANGE: All loaders, components and workflows write AnnData zarr stores instead of h5ad files, and the file formats in `src/api` are now `anndata_zarr`. Every Docker image sets `ANNDATA_ZARR_WRITE_FORMAT=3`.

* NEW FUNCTIONALITY: `scripts/lamin/annotate_artifacts.py` annotates dataset artifacts (AnnData and MuData stores) in LaminDB with what the OpenProblems website shows about a dataset: a schema with every slot of the `src/api` file format, the ontology terms in `obs`, the `dataset_*` metadata, the structure of the store, cell counts per category, processing parameters, the modality and references with their DOI. Run it after a workflow published datasets; the test resource scripts call it for their artifacts and record the workflow parameters on their run.

* MAJOR CHANGE: Test resources are generated by Python scripts in `scripts/create_test_resources` and stored as one collection per script in the public LaminDB instance `openproblems-bio/openproblems-staging`. CI syncs them with `edaro/viash-actions`. `pancreas.py` replaces `pancreas.sh`.

* MINOR CHANGE: The CELLxGENE immune cell atlas, CELLxGENE mouse pancreas atlas, NeurIPS 2021 bone marrow and sci-CAR cell lines test resources are generated by scripts too. Their subsampling is now seeded, and the CELLxGENE ones no longer pass cell cycle gene symbols as `keep_features`, which never matched their Ensembl gene ids.

* MINOR CHANGE: The NeurIPS 2022 test resources are generated by a script too, from source files now stored in the private LaminDB instance `openproblems-bio/private`. Their descriptions no longer describe the NeurIPS 2021 bone marrow data: they are CD34+ hematopoietic stem and progenitor cells from 4 donors over a 10-day time course.

* MAJOR CHANGE: Remove the `extract_uns_metadata` step and `--output_meta*` outputs from the workflows, as well as the `extract_dataset_info` and `extract_dataset_meta` workflows. Dataset metadata will be stored in LaminDB.

* MINOR CHANGE: Remove the h5ad-only `--output_compression` argument.

* MINOR CHANGE: The openproblems v1 loaders install openproblems v0.8.0 without its pinned 2022-era dependencies and run on `openproblems/base_python:1`, so they write the same zarr format as the other loaders.

* BUG FIX: `processors/subsample` draws with a seeded numpy generator; `--seed` had no effect before.

* BUG FIX: `processors/pca` runs on the features selected by `--input_var_features` (HVGs by default), which it previously ignored. `processors/pca` and `processors/knn` gain a `--seed` argument.

* MINOR CHANGE: Update the `common` submodule, which adds `labels_denbi.config`.

* MINOR CHANGE: Drop the custom `multiple_sep` from the CELLxGENE census loaders and workflow; pass multiple values with `;`.

* MINOR CHANGE: Remove the unused `scripts/run_benchmark` scripts.

* DOCUMENTATION: Cite the published OpenProblems paper.

* BUG FIX: `normalization/l1_sqrt` computes the normalization with scipy instead of the unmaintained `scprep`, which no longer installs.

* BUG FIX: `processors/svd` uses `anndata.read_h5ad()` instead of the removed `anndata.read()`.

* BUG FIX: The openproblems v1 loaders build on Python 3.10 and download without `scprep`'s spoofed user agent, which figshare and GEO refuse.

* MAJOR CHANGE: The scRNA-seq and multimodal resource scripts in `scripts/create_resources` are Python scripts that build the datasets on the de.NBI cluster and publish them to LaminDB with nf-lamin, instead of to `s3://openproblems-data`. `process_datasets.py` processes the latest raw datasets in LaminDB. The v1 resource scripts are removed.

* MINOR CHANGE: The CELLxGENE Census datasets come from the LTS release of 2025-11-08 instead of 2023-07-25, which adds the Human Retina Cell Atlas (missing in the old release) and grows Tabula Sapiens from 483k to 1.1M cells. The Diabetic Kidney Disease dataset only selects the snRNA-seq dataset, the only one of the two in the Census. Test resources regenerated.

* MINOR CHANGE: The Census loader runs on Python 3.12 with pinned `cellxgene-census`, `tiledbsoma`, `anndata` and `scanpy`, with the same anndata as the other components.

* NEW FUNCTIONALITY: OP3 test resources (`scripts/create_test_resources/openproblems_op3.py`).

* BUG FIX: `scripts/lamin/annotate_artifacts.py` accepts `unknown` as cell type, as CELLxGENE does, and can describe dataframes whose index anndata wrote as a nullable string array.

* BUG FIX: `scripts/lamin/annotate_artifacts.py` names the schema of a slot after its features (e.g. `layers: counts, normalized`) instead of after its file format. LaminDB shares one schema between formats and modalities with the same slot, and renamed it to whichever format was annotated last.

* NEW FUNCTIONALITY: `scripts/lamin/annotate_artifacts.py` stores the `repr()` of an AnnData or MuData dataset as the `repr` feature of its artifact, built from the metadata of the store without loading its data. Artifacts annotated earlier only get their `repr`.

* BUG FIX: `scripts/lamin/annotate_artifacts.py` imports `mudata` only to describe a MuData dataset, so the test resource scripts of AnnData datasets, which don't install it, run again.

* MINOR CHANGE: The OP3 loader keeps the counts and the cell and gene metadata only, not the results of the analysis in the GEO h5ad (`.raw`, embeddings, the kNN graph, HTO and protein counts, highly variable genes, clusters, marker genes). Its test runs on a small synthetic h5ad instead of downloading the full dataset.

* MAJOR CHANGE: Spatial datasets are SpatialData zarr stores (`raw.spatialdata.zarr`, `dataset.spatialdata.zarr`) instead of AnnData: an image, the segmentation as labels and polygons, the transcripts and a table of counts per cell or spot, each element in its own units with one transformation to the `global` coordinate system. The `attrs` of the store hold the dataset metadata, `micrometers_per_unit` (the size of one unit of `global`) and where each item comes from (the images, transcripts, nucleus and cell segmentation, assignment of transcripts, positions, counts, cell types and spatial domains): `<item>_source` is `author` (provided or verified by people: the authors of the dataset, or the curators of a vendor) or, for anything but cell types and spatial domains, `vendor` (the output of an automated vendor pipeline, or of the instrument), and `<item>_source_description` says who made it and how. Only cell types, segmentations and spatial domains are ground truth, only when they are from `author`, and a dataset must have at least one of them. A transcript's `cell_id` is the obs name of the cell it is assigned to in the table, or missing when it is not assigned to a cell. A `load_*` workflow per source writes a raw store, which can be cropped to a box, and `process_spatial` processes its table like a scRNA-seq dataset and copies every other element. They replace `process_tenx_visium`, `process_zenodo` and `process_zenodo_slidetags`, which are removed; the spatial scripts in `scripts/create_resources` still call them until their sources get a `load_*` workflow. The spatial components run on `openproblems/base_python_spatial:1`, which adds SpatialData to `base_python`.

* NEW FUNCTIONALITY: `loaders/spatial/tenx_xenium` and `workflows/spatial/load_tenx_xenium` load the output of 10x Xenium Onboard Analysis: the morphology image, the vendor cell and nucleus segmentation, the transcripts with their assignment to cells and the counts per cell. The cell types come from a CSV file with annotations that people provided (`--input_annotations`), since the vendor output has no ground truth, and `--cell_type_source_description` says who made them and how. The other items get a description with the version of the software, unless an argument replaces it. An empty value or `NA` (in any case) in it is missing, and computed clusterings (`leiden`, `louvain`) are refused. The output is a zip, a `.tar.gz` or a directory; one with outlines imported by Xenium Ranger is refused. `processors/crop_spatial` crops a store to a box: the cells and spots whose polygon or label intersects the box, or whose centre lies in it for circles, stay whole in the table; images, labels and transcripts are cut at the box, polygons are kept whole when they intersect it, and transcripts of cells that are not kept lose their `cell_id`. `processors/extract_table` and `processors/replace_table` take the table out of a store as an AnnData and put a processed one back. `validate_dataset` gains `--input_spatial_raw` and `--input_spatial_dataset`, which also check that the sources in the `attrs` match what is in the store, that the dataset has ground truth and that every transcript `cell_id` is a cell of the table.

* NEW FUNCTIONALITY: `loaders/spatial/vannan2025_annotations` and `workflows/spatial/load_vannan2025_xenium` load one sample of the Xenium lung data of Vannan et al. (2025, GEO GSE250346): the cell types of the authors come from the Seurat object in GEO, the rest from `load_tenx_xenium`.

* MINOR CHANGE: On a gene panel smaller than the number of highly variable genes `process_spatial` selects (1000), every gene is selected.

* MINOR CHANGE: Remove the Visium mouse brain test resources (`scripts/create_test_resources/mouse_brain_coronal.py`), which have no annotations. The Xenium human lung ones (`scripts/create_test_resources/vannan2025_lung_xenium.py`) replace them.

# datasets v0.1.0

* Port dataset loaders and processors from `openproblems-bio/openproblems`.

* Port OP3 data loader (PR #2).

* Apply fixes to scripts and components (PR #3).

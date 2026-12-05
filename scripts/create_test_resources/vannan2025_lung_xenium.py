# /// script
# requires-python = ">=3.12"
# dependencies = ["lamindb[aws,bionty]==2.12.2", "anndata==0.13.2", "spatialdata==0.8.0", "pyyaml"]
# ///
"""Test resources: Xenium human lung.

Sample VUHD116A, lung tissue of an unaffected donor, of Vannan et al. (2025,
https://doi.org/10.1038/s41588-025-02080-x, GEO GSE250346), profiled with 10x Genomics Xenium and
a panel of 343 genes. The output of Xenium Onboard Analysis 1.1.0.2 comes with a DAPI morphology
image, the vendor cell and nucleus segmentation and the decoded transcripts with their assignment
to cells. The cell types are those of the authors, from the Seurat object in GEO.

Some gene names were swapped in the data of the preprint. According to the README in GEO this is
corrected in the current files, and according to its own log the Xenium output was relabelled with an
updated gene panel (Xenium Ranger 1.7.0.2).

The test resources are a crop of 671 cells, as a raw and a processed SpatialData store.

Run from the root of the repository:

    uv run scripts/create_test_resources/vannan2025_lung_xenium.py
"""

import sys

import lamindb as ln
import spatialdata as sd

import helpers

sys.path.insert(0, str(helpers.REPO_ROOT / "src/utils"))
import spatialdata_utils  # noqa: E402
from spatial_ground_truth import TABLE, flags  # noqa: E402

DATASET_ID = "vannan2025/xenium/human_lung_vuhd116a"

helpers.check_instance()
ln.track("zhZqSfptoKZR", project=helpers.PROJECT)
helpers.link_to_github("scripts/create_test_resources/vannan2025_lung_xenium.py")

# load the morphology image, the segmentation, the transcripts, the counts per cell and the cell
# types of the authors, and crop them to a box. Global is in pixels of the morphology image
# (0.2125 µm). The box is 425 x 340 µm, and was chosen for its number of cell types with at least 15
# cells: it keeps 671 of the 12,915 cells, 635 of them with one of 33 cell types. Reading the Seurat
# object peaks at about 16 GB of memory, the loader at about 6 GB.
output_dir = helpers.run_workflow("spatial/load_vannan2025_xenium", {
  "id": DATASET_ID,
  "input": (
    "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7990nnn/GSM7990540/suppl/"
    "GSM7990540_output-XETG00048__0003817__VUHD116A__20230308__003730.tar.gz"
  ),
  "input_rds": (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE250nnn/GSE250346/suppl/"
    "GSE250346_Seurat_GSE250346_CORRECTED_SEE_RDS_README_082024.rds"
  ),
  "sample": "VUHD116A",
  "dataset_name": "Xenium human lung VUHD116A",
  "dataset_url": "https://doi.org/10.1038/s41588-025-02080-x",
  "dataset_summary": (
    "Lung tissue of an unaffected donor (sample VUHD116A), profiled with Xenium, with the cell types of the authors."
  ),
  "dataset_description": (
    "Sample VUHD116A of 'Spatial transcriptomics identifies molecular niche dysregulation associated with distal lung "
    "remodeling in pulmonary fibrosis' (Vannan et al., Nature Genetics, 2025): lung tissue of an unaffected donor, "
    "profiled with 10x Genomics Xenium and a panel of 343 genes (GEO GSE250346, sample GSM7990540). The authors made "
    "the cell type labels, for nuclei. They removed nuclei that did not pass their quality filters, and low-quality "
    "clusters; cells that are not in their final object have no label. The counts are those of whole cells, so they "
    "are not the counts of nuclei that the labels are based on. Some gene names were swapped in the data of the "
    "preprint: according to the README in GEO this is corrected in the current files. No licence for the data was found."
  ),
  # who made each item and how; the one of the cell types is the default of the workflow
  "image_source_description": "DAPI morphology image (`morphology_mip`) in the output of the Xenium instrument.",
  "transcripts_source_description": (
    "Detected by Xenium Onboard Analysis 1.1.0.2, and relabelled with an updated gene panel with Xenium Ranger 1.7.0.2."
  ),
  "nucleus_segmentation_source_description": (
    "Xenium Onboard Analysis 1.1.0.2 outlined the nuclei in the DAPI image."
  ),
  "cell_segmentation_source_description": (
    "Xenium Onboard Analysis 1.1.0.2 expanded the outlines of the nuclei by up to 15 µm, to approximate the cells."
  ),
  "transcript_assignment_source_description": (
    "Xenium Ranger 1.7.0.2 assigned the relabelled transcripts to cells, using the cell outlines of Xenium Onboard "
    "Analysis 1.1.0.2."
  ),
  "counts_source_description": (
    "Xenium Ranger 1.7.0.2 counted the transcripts with a quality of 20 or more in each whole cell. The counts depend "
    "on the cell outlines of Xenium Onboard Analysis 1.1.0.2."
  ),
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "tissue": "lung",
  "tissue_ontology_term_id": "UBERON:0002048",
  "assay": "10x Xenium",
  "assay_ontology_term_id": "EFO:0022615",
  "do_crop": True,
  "crop_min_x": 7600,
  "crop_max_x": 9600,
  "crop_min_y": 10600,
  "crop_max_y": 12200,
  "output_raw": "$id/raw.spatialdata.zarr",
}, highmem="32.GB", lowmem="20.GB")

# normalise the counts to log CP10k, select highly variable genes (all 343 of the panel),
# compute a PCA on them and a kNN graph on the PCA, and copy every other element
output_dir = helpers.run_workflow("spatial/process_spatial", {
  "id": DATASET_ID,
  "input": str(output_dir / DATASET_ID / "raw.spatialdata.zarr"),
  "output_dataset": "$id/dataset.spatialdata.zarr",
}, output_dir=output_dir)

for file in ["raw", "dataset"]:
  sdata = sd.read_zarr(output_dir / DATASET_ID / f"{file}.spatialdata.zarr")
  print(file, sdata, sdata.tables[TABLE], sep="\n")
  print(flags(spatialdata_utils.inventory(sdata)))

# store the raw and the processed dataset as artifacts, in a collection
helpers.save_collection(
  output_dir / DATASET_ID,
  ["raw.spatialdata.zarr", "dataset.spatialdata.zarr"],
  key="resources_test/datasets/vannan2025_lung_xenium",
  description="10x Xenium human lung (Vannan et al. 2025, sample VUHD116A), cropped to 671 cells",
  modality="spatial",
  # the annotation script gets a SpatialData reader in a follow-up
  annotate=False,
)

ln.finish()

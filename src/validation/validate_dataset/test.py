import shutil
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp

## VIASH START
meta = {
  "executable": "target/executable/validation/validate_dataset/validate_dataset",
  "resources_dir": "resources_test/common",
  "temp_dir": "/tmp",
}
## VIASH END

resources = Path(meta["resources_dir"]) / "cxg_mouse_pancreas_atlas"
raw = resources / "raw.anndata.zarr"
dataset = resources / "dataset.anndata.zarr"

multimodal = Path(meta["resources_dir"]) / "openproblems_neurips2021"

sys.path.append(meta["resources_dir"])
import spatial_ground_truth
import spatialdata_test_data
import spatialdata_utils


def validate(*args):
  return subprocess.run([meta["executable"], *args], capture_output=True, text=True)


def write_store(sdata, name):
  return spatialdata_test_data.write_store(sdata, meta["temp_dir"], name)


def with_transcripts(sdata, transcripts):
  """`sdata` with `transcripts` (a pandas frame) as its transcripts, in the units of the ones it has."""
  sdata.points["transcripts"] = spatialdata_utils.replace_points(sdata.points["transcripts"], transcripts)
  return sdata


def processed(sdata):
  """`sdata` with the slots that `process_spatial` adds to the table."""
  table = sdata.tables["table"]
  rng = np.random.default_rng(0)
  table.layers["normalized"] = table.layers["counts"].astype(np.float64).log1p()
  table.var["hvg"] = True
  table.var["hvg_score"] = rng.random(table.n_vars)
  table.obsm["X_pca"] = rng.normal(size=(table.n_obs, 5))
  table.varm["pca_loadings"] = rng.normal(size=(table.n_vars, 5))
  for key in ["knn_distances", "knn_connectivities"]:
    table.obsp[key] = sp.eye(table.n_obs, format="csr")
  table.uns["normalization_id"] = "log_cp10k"
  table.uns["pca_variance"] = {"variance": np.ones(5)}
  table.uns["knn"] = {"method": "umap"}
  return sdata


VENDOR = "nucleus_segmentation_source is 'vendor', cell_segmentation_source is 'vendor'"

print(">> Valid raw and processed datasets pass", flush=True)
for args in [
  ["--input_raw", raw],
  ["--input_dataset", dataset],
  ["--input_raw", raw, "--input_dataset", dataset],
]:
  out = validate(*map(str, args))
  assert out.returncode == 0, out.stdout + out.stderr

print(">> A raw dataset is not a processed dataset", flush=True)
out = validate("--input_dataset", str(raw))
assert out.returncode != 0
assert "is missing slot" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A raw dataset without a required obs column fails", flush=True)
adata = ad.read_zarr(raw)
del adata.obs["cell_type_ontology_term_id"]
broken = Path(meta["temp_dir"]) / "broken.anndata.zarr"
shutil.rmtree(broken, ignore_errors=True)
adata.write_zarr(broken)
out = validate("--input_raw", str(broken))
assert out.returncode != 0
assert "cell_type_ontology_term_id" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> Valid raw and processed multimodal datasets pass", flush=True)
for dataset_id in ["bmmc_cite", "bmmc_multiome"]:
  out = validate(
    "--input_multimodal_raw", str(multimodal / dataset_id / "raw.mudata.zarr"),
    "--input_multimodal_dataset", str(multimodal / dataset_id / "dataset.mudata.zarr"),
  )
  assert out.returncode == 0, out.stdout + out.stderr

print(">> A raw multimodal dataset is not a processed one", flush=True)
out = validate("--input_multimodal_dataset", str(multimodal / "bmmc_cite" / "raw.mudata.zarr"))
assert out.returncode != 0
assert ".mod['rna'] is missing slot" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> Valid raw spatial datasets pass", flush=True)
for make in [spatialdata_test_data.imaging, spatialdata_test_data.spots, spatialdata_test_data.cells]:
  out = validate("--input_spatial_raw", write_store(make(), make.__name__))
  assert out.returncode == 0, out.stdout + out.stderr

print(">> A valid processed spatial dataset passes", flush=True)
out = validate("--input_spatial_dataset", write_store(processed(spatialdata_test_data.imaging()), "processed"))
assert out.returncode == 0, out.stdout + out.stderr

print(">> A spatial dataset with an author segmentation and no other annotations passes", flush=True)
for item in ["cell_segmentation", "nucleus_segmentation"]:
  sdata = spatialdata_test_data.vendor_only()
  sdata.attrs[f"{item}_source"] = "author"
  out = validate("--input_spatial_raw", write_store(sdata, f"author_{item}"))
  assert out.returncode == 0, out.stdout + out.stderr

print(">> A spatial dataset without annotations provided by people fails", flush=True)
for args, segmentation in [
  (["--input_spatial_raw", write_store(spatialdata_test_data.unannotated(), "unannotated")], "there is none"),
  (["--input_spatial_raw", write_store(spatialdata_test_data.vendor_only(), "vendor_only")], VENDOR),
  (["--input_spatial_dataset", write_store(processed(spatialdata_test_data.vendor_only()), "vendor_dataset")], VENDOR),
]:
  out = validate(*args)
  assert out.returncode != 0, args
  # the store has the right format, this is the only problem
  problems = [line for line in out.stderr.splitlines() if line.startswith("  - ")]
  assert len(problems) == 1 and "the dataset has no ground truth" in problems[0], out.stdout + out.stderr
  assert f"a cell or nucleus segmentation ({segmentation})" in problems[0], problems

print(">> A raw spatial dataset is not a processed one", flush=True)
out = validate("--input_spatial_dataset", write_store(spatialdata_test_data.imaging(), "imaging"))
assert out.returncode != 0
assert "is missing slot" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A spatial dataset without a required attr fails", flush=True)
sdata = spatialdata_test_data.spots()
del sdata.attrs["dataset_name"]
out = validate("--input_spatial_raw", write_store(sdata, "no_dataset_name"))
assert out.returncode != 0
assert "attrs['dataset_name']" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A spatial dataset without a table fails", flush=True)
sdata = spatialdata_test_data.spots()
del sdata.tables["table"]
out = validate("--input_spatial_raw", write_store(sdata, "no_table"))
assert out.returncode != 0
assert "tables['table']" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A cell type source without cell types fails", flush=True)
sdata = spatialdata_test_data.cells()
del sdata.tables["table"].obs["cell_type"]
out = validate("--input_spatial_raw", write_store(sdata, "no_cell_type"))
assert out.returncode != 0
assert "cell_type_source" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> Something without a source or a description of it fails", flush=True)
for key in ["counts_source", "counts_source_description", "image_source_description", "cell_segmentation_source"]:
  sdata = spatialdata_test_data.imaging()
  del sdata.attrs[key]
  out = validate("--input_spatial_raw", write_store(sdata, f"no_{key}"))
  assert out.returncode != 0
  assert f"attrs['{key}']" in out.stdout + out.stderr, out.stdout + out.stderr

print(">> A blank description of a source fails", flush=True)
sdata = spatialdata_test_data.imaging()
sdata.attrs["transcripts_source_description"] = " "
out = validate("--input_spatial_raw", write_store(sdata, "blank_description"))
assert out.returncode != 0
assert "attrs['transcripts_source_description'] is ' '" in out.stderr, out.stdout + out.stderr

print(">> Every problem with the sources of a spatial dataset is reported", flush=True)
sdata = spatialdata_test_data.imaging()
del sdata.attrs["cell_segmentation_source"]
sdata.attrs["spatial_domain_source"] = "author"
out = validate("--input_spatial_raw", write_store(sdata, "two_problems"))
assert out.returncode != 0
for key in ["(input_spatial_raw) does not pass the ground truth checks", "attrs['cell_segmentation_source']", "attrs['spatial_domain_source']"]:
  assert key in out.stderr, out.stdout + out.stderr

print(">> Transcripts assigned to a cell that is not in the table fail", flush=True)
sdata = spatialdata_test_data.imaging()
transcripts = sdata.points["transcripts"].compute()
# the imaging store, which passes above, has transcripts with a missing cell_id
assert transcripts["cell_id"].isna().any()
transcripts.loc[transcripts["cell_id"].notna().idxmax(), "cell_id"] = "not_a_cell"
out = validate("--input_spatial_raw", write_store(with_transcripts(sdata, transcripts), "unknown_cell"))
assert out.returncode != 0
for key in ["(input_spatial_raw) does not pass the ground truth checks", "1 transcript assigned to 1 cell", "not_a_cell"]:
  assert key in out.stderr, out.stdout + out.stderr

print(">> Transcripts without a cell_id pass", flush=True)
sdata = spatialdata_test_data.imaging()
transcripts = sdata.points["transcripts"].compute().drop(columns="cell_id")
for key in spatial_ground_truth.source_attrs("transcript_assignment"):
  del sdata.attrs[key]
out = validate("--input_spatial_raw", write_store(with_transcripts(sdata, transcripts), "no_cell_id"))
assert out.returncode == 0, out.stdout + out.stderr

print(">> Passing no input fails", flush=True)
assert validate().returncode != 0

print(">> All tests passed", flush=True)

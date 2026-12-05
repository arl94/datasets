import hashlib
import json
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import spatialdata as sd
import zarr

## VIASH START
meta = {
  "executable": "target/executable/processors/replace_table/replace_table",
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_test_data
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])


def replace(input_raw, input_table, output):
  args = [meta["executable"], "--input_raw", str(input_raw), "--input_table", str(input_table), "--output", str(output)]
  return subprocess.run(args, capture_output=True, text=True)


def hashes(path, kinds=None):
  """The sha256 of every file of a store by relative path, optionally only under the directories `kinds`."""
  files = sorted(file for file in path.rglob("*") if file.is_file())
  result = {str(file.relative_to(path)): hashlib.sha256(file.read_bytes()).hexdigest() for file in files}
  if kinds is not None:
    result = {name: digest for name, digest in result.items() if name.split("/")[0] in kinds}
  return result


def consolidated(path):
  """The consolidated metadata of the root of a store, as written on disk."""
  return json.loads((path / "zarr.json").read_text())["consolidated_metadata"]["metadata"]


def write_table(table, name):
  path = temp_dir / f"{name}.anndata.zarr"
  table.write_zarr(path)
  return path


rng = np.random.default_rng(0)
raw = temp_dir / "raw.spatialdata.zarr"
spatialdata_utils.write(spatialdata_test_data.imaging(), raw)
raw_hashes = hashes(raw)
non_table = ["images", "labels", "points", "shapes"]

# what log_cp, hvg and pca add to the table that extract_table writes
processed = spatialdata_utils.read_table(raw)
processed.layers["normalized"] = processed.layers["counts"].astype(np.float64).log1p()
processed.var["hvg"] = rng.random(processed.n_vars) < 0.5
processed.obsm["X_pca"] = rng.normal(size=(processed.n_obs, 5))
processed.uns["normalization_id"] = "log_cp10k"
processed_path = write_table(processed, "processed")

# nextflow stages a directory input as a symlink to it
staged = temp_dir / "staged"
staged.mkdir()
(staged / "raw.spatialdata.zarr").symlink_to(raw)

print(">> Replacing the table", flush=True)
output = temp_dir / "dataset.spatialdata.zarr"
out = replace(staged / "raw.spatialdata.zarr", processed_path, output)
assert out.returncode == 0, out.stdout + out.stderr

print(">> The output is a copy, not a link to the raw store", flush=True)
assert output.is_dir() and not output.is_symlink()
links = [str(file) for file in output.rglob("*") if file.is_symlink()]
assert links == [], links

print(">> The output has the elements and attrs of the raw store and the processed table", flush=True)
with warnings.catch_warnings(record=True) as caught:
  warnings.simplefilter("always")
  sdata_out = sd.read_zarr(output)
sdata_raw = sd.read_zarr(raw)
assert spatialdata_test_data.element_names(sdata_out) == spatialdata_test_data.element_names(sdata_raw)
assert sdata_out.attrs == sdata_raw.attrs, (sdata_out.attrs, sdata_raw.attrs)
table = sdata_out.tables["table"]
assert table.uns["spatialdata_attrs"] == sdata_raw.tables["table"].uns["spatialdata_attrs"]
assert table.uns["normalization_id"] == "log_cp10k"
assert np.array_equal(table.var["hvg"], processed.var["hvg"])
assert np.array_equal(table.obsm["X_pca"], processed.obsm["X_pca"])
assert np.array_equal(table.obsm["spatial"], processed.obsm["spatial"])
assert (table.layers["normalized"] != processed.layers["normalized"]).nnz == 0
assert list(table.obs_names) == list(processed.obs_names)

print(">> Reading the output raises no warning about consolidated metadata", flush=True)
messages = [str(warning.message) for warning in caught if "consolidat" in str(warning.message).lower()]
assert messages == [], messages

print(">> The consolidated metadata lists the new table and is up to date", flush=True)
metadata = consolidated(output)
for key in ["tables/table/layers/normalized", "tables/table/obsm/X_pca", "tables/table/var/hvg", "tables/table/uns/normalization_id"]:
  assert key in metadata, key
fresh = temp_dir / "fresh.spatialdata.zarr"
shutil.copytree(output, fresh)
zarr.consolidate_metadata(str(fresh))
assert consolidated(output) == consolidated(fresh), "consolidated metadata is stale"
listed = {name for name in metadata if name.split("/")[0] == "tables"}
on_disk = {str(file.parent.relative_to(output)) for file in (output / "tables").rglob("zarr.json")} - {"tables"}
assert listed - {"tables"} == on_disk, ("listed, not on disk", listed - on_disk, "on disk, not listed", on_disk - listed)

print(">> The images, labels, points and shapes are byte for byte those of the raw store", flush=True)
out_non_table, raw_non_table = hashes(output, non_table), hashes(raw, non_table)
assert out_non_table.keys() == raw_non_table.keys(), set(out_non_table) ^ set(raw_non_table)
different = [name for name in out_non_table if out_non_table[name] != raw_non_table[name]]
assert different == [], different

print(">> No file of the old table is left behind", flush=True)
reference = temp_dir / "reference.spatialdata.zarr"
sdata_raw.tables["table"] = processed
spatialdata_utils.write(sdata_raw, reference)
out_tables, reference_tables = hashes(output, ["tables"]), hashes(reference, ["tables"])
assert out_tables.keys() == reference_tables.keys(), set(out_tables) ^ set(reference_tables)
different = [name for name in out_tables if out_tables[name] != reference_tables[name]]
assert different == [], different
# a slot of the raw table that the processed table doesn't have
fewer_slots = processed.copy()
del fewer_slots.obs["tissue"]
fewer_slots_output = temp_dir / "fewer_slots.spatialdata.zarr"
out = replace(raw, write_table(fewer_slots, "fewer_slots"), fewer_slots_output)
assert out.returncode == 0, out.stdout + out.stderr
left = [name for name in hashes(fewer_slots_output, ["tables"]) if name.startswith("tables/table/obs/tissue/")]
assert left == [], left
assert "tables/table/obs/tissue" not in consolidated(fewer_slots_output)

print(">> Running twice gives identical outputs", flush=True)
again = temp_dir / "again.spatialdata.zarr"
out = replace(raw, processed_path, again)
assert out.returncode == 0, out.stdout + out.stderr
out_hashes, again_hashes = hashes(output), hashes(again)
assert out_hashes.keys() == again_hashes.keys(), set(out_hashes) ^ set(again_hashes)
different = [name for name in out_hashes if out_hashes[name] != again_hashes[name]]
assert different == [], different

print(">> Only the table is read", flush=True)
garbled = temp_dir / "garbled.spatialdata.zarr"
shutil.copytree(raw, garbled)
spatialdata_test_data.garble(garbled)
try:
  sd.read_zarr(garbled)
except Exception:
  pass
else:
  raise AssertionError("reading the garbled store should fail")
output_garbled = temp_dir / "garbled_dataset.spatialdata.zarr"
out = replace(garbled, processed_path, output_garbled)
assert out.returncode == 0, out.stdout + out.stderr
assert hashes(output_garbled, non_table) == hashes(garbled, non_table)
assert hashes(output_garbled, ["tables"]) == hashes(output, ["tables"])

print(">> A processed table without spatialdata_attrs fails", flush=True)
no_attrs = processed.copy()
del no_attrs.uns["spatialdata_attrs"]
failed = temp_dir / "no_attrs.spatialdata.zarr"
out = replace(raw, write_table(no_attrs, "no_attrs"), failed)
assert out.returncode != 0
assert "spatialdata_attrs" in out.stderr, out.stdout + out.stderr
assert not failed.exists()

print(">> A processed table with a dropped observation fails", flush=True)
out = replace(raw, write_table(processed[1:].copy(), "dropped"), temp_dir / "dropped.spatialdata.zarr")
assert out.returncode != 0
assert "obs names" in out.stderr and "1 missing" in out.stderr, out.stdout + out.stderr

print(">> A processed table with the observations in another order fails", flush=True)
out = replace(raw, write_table(processed[::-1].copy(), "reordered"), temp_dir / "reordered.spatialdata.zarr")
assert out.returncode != 0
assert "obs names" in out.stderr and "order" in out.stderr, out.stdout + out.stderr

print(">> A processed table annotating another element fails", flush=True)
other_region = processed.copy()
other_region.uns["spatialdata_attrs"]["region"] = "nucleus_labels"
other_region.obs["region"] = other_region.obs["region"].cat.rename_categories(["nucleus_labels"])
out = replace(raw, write_table(other_region, "other_region"), temp_dir / "other_region.spatialdata.zarr")
assert out.returncode != 0
assert "region" in out.stderr and "nucleus_labels" in out.stderr, out.stdout + out.stderr

print(">> The raw store is unchanged by any of the runs", flush=True)
assert hashes(raw) == raw_hashes

print(">> All tests passed", flush=True)

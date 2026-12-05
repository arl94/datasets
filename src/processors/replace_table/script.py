import shutil
import sys
import warnings
from pathlib import Path

import anndata as ad
import spatialdata as sd
import zarr
from spatialdata.models import TableModel

### VIASH START
par = {
  "input_raw": "raw.spatialdata.zarr",
  "input_table": "table.anndata.zarr",
  "output": "dataset.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
### VIASH END

sys.path.append(meta["resources_dir"])
from spatial_ground_truth import TABLE
from spatialdata_utils import region_as_list, remove_store

TABLE_KEYS = ["region", "region_key", "instance_key"]

# nextflow stages the input as a symlink to the store
raw_store = Path(par["input_raw"]).resolve()
raw_table = raw_store / "tables" / TABLE

print(">> Reading the obs and uns of the raw table, and the processed table", flush=True)
group = zarr.open_group(raw_table, mode="r")
raw = region_as_list(ad.AnnData(obs=ad.io.read_elem(group["obs"]), uns=ad.io.read_elem(group["uns"])))
table = region_as_list(ad.read_zarr(par["input_table"]))
print(table, flush=True)

attrs = table.uns.get(TableModel.ATTRS_KEY)
if attrs is None:
  raise ValueError(f"The processed table has no uns['{TableModel.ATTRS_KEY}']")
for key in TABLE_KEYS:
  if attrs.get(key) != raw.uns[TableModel.ATTRS_KEY].get(key):
    raise ValueError(
      f"The {key} of the processed table ({attrs.get(key)!r}) differs from the raw table's "
      f"({raw.uns[TableModel.ATTRS_KEY].get(key)!r})"
    )
if not table.obs_names.equals(raw.obs_names):
  missing, extra = raw.obs_names.difference(table.obs_names), table.obs_names.difference(raw.obs_names)
  if len(missing) == 0 and len(extra) == 0 and len(table.obs_names) == len(raw.obs_names):
    raise ValueError("The obs names of the processed table are those of the raw table in a different order")
  raise ValueError(
    f"The obs names of the processed table differ from the raw table's: {len(missing)} missing, {len(extra)} extra, "
    f"{table.n_obs} instead of {raw.n_obs} observations"
  )

print(">> Copying the raw store, without its table", flush=True)
output = Path(par["output"])
remove_store(output)
shutil.copytree(raw_store, output, ignore=lambda directory, names: [TABLE] if Path(directory) == raw_table.parent else [])

print(f">> Writing table '{TABLE}'", flush=True)
# a store with only the table, backed by the copy: the other elements stay on disk as they are
with warnings.catch_warnings():
  # the annotated element is on disk, it just isn't in this object
  warnings.filterwarnings("ignore", message="The table is annotating", category=UserWarning)
  sdata = sd.SpatialData(tables={TABLE: table})
sdata.path = output
sdata.write_element(TABLE)
# the copied consolidated metadata lists the old table, and writing an element only refreshes it when it is there
sdata.write_consolidated_metadata()

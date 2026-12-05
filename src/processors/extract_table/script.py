import sys

### VIASH START
par = {
  "input": "raw.spatialdata.zarr",
  "output": "table.anndata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
### VIASH END

sys.path.append(meta["resources_dir"])
from spatial_ground_truth import TABLE
from spatialdata_utils import read_table

# only the table is read: images and transcripts can be tens of GB
print(f">> Reading table '{TABLE}'", flush=True)
table = read_table(par["input"], TABLE)
print(table, flush=True)

print(">> Writing table", flush=True)
table.write_zarr(par["output"])

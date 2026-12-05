import shutil
import subprocess
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import spatialdata as sd

## VIASH START
meta = {
  "executable": "target/executable/processors/extract_table/extract_table",
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_test_data
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])


def extract(input, output):
  return subprocess.run([meta["executable"], "--input", str(input), "--output", str(output)], capture_output=True, text=True)


def assert_tables_equal(actual, expected):
  assert list(actual.obs_names) == list(expected.obs_names)
  assert list(actual.var_names) == list(expected.var_names)
  pd.testing.assert_frame_equal(actual.obs, expected.obs)
  pd.testing.assert_frame_equal(actual.var, expected.var)
  assert actual.layers.keys() == expected.layers.keys(), (actual.layers.keys(), expected.layers.keys())
  for key in expected.layers:
    assert actual.layers[key].dtype == expected.layers[key].dtype, key
    assert (actual.layers[key] != expected.layers[key]).nnz == 0, key
  assert actual.obsm.keys() == expected.obsm.keys(), (actual.obsm.keys(), expected.obsm.keys())
  for key in expected.obsm:
    assert np.array_equal(actual.obsm[key], expected.obsm[key]), key
  assert actual.uns.keys() == expected.uns.keys(), (actual.uns.keys(), expected.uns.keys())
  assert actual.uns["spatialdata_attrs"] == expected.uns["spatialdata_attrs"], (
    actual.uns["spatialdata_attrs"], expected.uns["spatialdata_attrs"]
  )


input = temp_dir / "imaging.spatialdata.zarr"
spatialdata_utils.write(spatialdata_test_data.imaging(), input)

print(">> Extracting the table", flush=True)
output = temp_dir / "table.anndata.zarr"
out = extract(input, output)
assert out.returncode == 0, out.stdout + out.stderr

print(">> The extracted table is the table of the store", flush=True)
expected = sd.read_zarr(input).tables["table"]
actual = ad.read_zarr(output)
assert "spatialdata_attrs" in actual.uns and "spatial" in actual.obsm and "counts" in actual.layers
assert_tables_equal(actual, expected)

print(">> Only the table is read", flush=True)
garbled = temp_dir / "garbled.spatialdata.zarr"
shutil.copytree(input, garbled)
spatialdata_test_data.garble(garbled)
try:
  sd.read_zarr(garbled)
except Exception:
  pass
else:
  raise AssertionError("reading the garbled store should fail")
output_garbled = temp_dir / "table_garbled.anndata.zarr"
out = extract(garbled, output_garbled)
assert out.returncode == 0, out.stdout + out.stderr
assert_tables_equal(ad.read_zarr(output_garbled), expected)

print(">> All tests passed", flush=True)

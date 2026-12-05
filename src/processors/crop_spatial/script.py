import sys

import dask.dataframe as dd
import numpy as np
import spatialdata as sd
from spatialdata import get_element_instances
from spatialdata.models import TableModel

### VIASH START
par = {
  "input": "raw.spatialdata.zarr",
  "output": "crop.spatialdata.zarr",
  "min_x": 1000.0,
  "max_x": 1500.0,
  "min_y": 1000.0,
  "max_y": 1400.0,
}
meta = {
  "resources_dir": "src/utils",
}
### VIASH END

sys.path.append(meta["resources_dir"])
from spatial_ground_truth import COORDINATE_SYSTEM, TABLE, check
from spatialdata_utils import check_store, inventory, raise_problems, replace_points, write

TRANSCRIPTS = "transcripts"
CELL_ID = "cell_id"
EMPTY = "Cropping leaves an empty table, choose a box that overlaps with the observations"

for axis in ["x", "y"]:
  if par[f"min_{axis}"] >= par[f"max_{axis}"]:
    raise ValueError(f"min_{axis} ({par[f'min_{axis}']}) must be smaller than max_{axis} ({par[f'max_{axis}']})")


def unassign(points, cells, original):
  """`points` with every `cell_id` that is not one of `cells` set to missing, and with the feature and instance keys
  of the `original` points (the query drops the instance key); and the number of transcripts and of distinct cells
  that affected."""
  df = points.compute()
  lost = df[CELL_ID].notna() & ~df[CELL_ID].isin(cells)
  n_cells = df.loc[lost, CELL_ID].nunique()
  df[CELL_ID] = df[CELL_ID].mask(lost)
  return replace_points(original, dd.from_pandas(df, npartitions=points.npartitions)), int(lost.sum()), n_cells


print(">> Reading input", flush=True)
sdata = sd.read_zarr(par["input"])
print(sdata, flush=True)

# so that what is wrong with the input is not blamed on the crop
raise_problems(check(inventory(sdata)), "The input does not follow the rules for a spatial dataset:")

print(
  f">> Cropping to x in [{par['min_x']}, {par['max_x']}] and y in [{par['min_y']}, {par['max_y']}] of '{COORDINATE_SYSTEM}'",
  flush=True,
)
try:
  cropped = sdata.query.bounding_box(
    axes=["x", "y"],
    min_coordinate=[par["min_x"], par["min_y"]],
    max_coordinate=[par["max_x"], par["max_y"]],
    target_coordinate_system=COORDINATE_SYSTEM,
    filter_table=True,
  )
except IndexError as error:
  # spatialdata 0.8.0 raises an IndexError instead of dropping the table when the box holds only background of the
  # labels the table annotates
  raise ValueError(EMPTY) from error

# the query keeps the shapes that intersect the box, in the order of a spatial index
for name, shapes in cropped.shapes.items():
  order = np.argsort(sdata.shapes[name].index.get_indexer(shapes.index))
  cropped.shapes[name] = shapes.iloc[order]

for name, points in list(cropped.points.items()):
  if len(points) == 0:
    print(f">> Dropping '{name}', which is empty after the crop", flush=True)
    del cropped.points[name]

# the table keeps the observations whose annotated instance intersects the box (the query
# drops the table when none of them remains)
table = cropped.tables.get(TABLE)
if table is None or table.n_obs == 0:
  raise ValueError(EMPTY)
attrs = table.uns[TableModel.ATTRS_KEY]
cells = set(table.obs_names)

# transcripts in the box can be assigned to a cell whose segmentation misses it
transcripts = cropped.points.get(TRANSCRIPTS)
if transcripts is not None and CELL_ID in transcripts.columns:
  transcripts, n_transcripts, n_cells = unassign(transcripts, cells, sdata.points[TRANSCRIPTS])
  print(f">> Unassigning {n_transcripts} transcripts of {n_cells} cells that are not in the table", flush=True)
  cropped.points[TRANSCRIPTS] = transcripts

instances = table.obs[attrs["instance_key"]]
element_instances = get_element_instances(cropped[attrs["region"]])
if not (instances.is_unique and len(instances) == len(element_instances) and instances.isin(element_instances).all()):
  raise ValueError(
    f"The {table.n_obs} rows of the table and the {len(element_instances)} instances of '{attrs['region']}' "
    "do not correspond one to one"
  )

print(">> Updating dataset_id", flush=True)
cropped.attrs = {**sdata.attrs, "dataset_id": sdata.attrs["dataset_id"] + "_crop"}

check_store(cropped, "Cropping leaves an inconsistent dataset:")

print(cropped, flush=True)

print(f">> Writing output to '{par['output']}'", flush=True)
write(cropped, par["output"])

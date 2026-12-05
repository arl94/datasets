import subprocess
import sys
from pathlib import Path

import numpy as np
import shapely
import spatialdata as sd
from spatialdata.models import PointsModel
from spatialdata.transformations import Translation, get_transformation, set_transformation

## VIASH START
meta = {
  "executable": "target/executable/processors/crop_spatial/crop_spatial",
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatial_ground_truth
import spatialdata_test_data
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])

# boxes inside the extent of each store, with x and y ranges of different size and offset
BOXES = {
  "imaging": {"min_x": 100, "max_x": 300, "min_y": 150, "max_y": 250},
  "imaging_boundaries": {"min_x": 100, "max_x": 300, "min_y": 150, "max_y": 250},
  "spots": {"min_x": 50, "max_x": 250, "min_y": 100, "max_y": 200},
  "cells": {"min_x": 100, "max_x": 600, "min_y": 200, "max_y": 450},
}


def write_store(sdata, name):
  return spatialdata_test_data.write_store(sdata, temp_dir, name)


def crop(input, output, box):
  args = [meta["executable"], "--input", str(input), "--output", str(output)]
  for key, value in box.items():
    args += [f"--{key}", str(value)]
  return subprocess.run(args, capture_output=True, text=True)


def inside(coords, box):
  x, y = coords[:, 0], coords[:, 1]
  return (x >= box["min_x"]) & (x <= box["max_x"]) & (y >= box["min_y"]) & (y <= box["max_y"])


def instances(sdata, region):
  """The instance ids of the element `region`: the index of a shapes element, the nonzero labels of a labels element."""
  if region in sdata.shapes:
    return list(sdata.shapes[region].index)
  labels = np.asarray(sdata.labels[region]["scale0"]["image"])
  return np.unique(labels[labels > 0]).tolist()


def intersecting(sdata, region, box):
  """The instances of `region` that intersect the box in `global`: polygons, circle centres or label pixels."""
  if region in sdata.shapes:
    shapes = sd.transform(sdata.shapes[region], to_coordinate_system="global")
    hits = shapes.geometry.intersects(shapely.box(box["min_x"], box["min_y"], box["max_x"], box["max_y"]))
    return set(shapes.index[hits])
  # the rasters of the test data have the identity to global
  labels = np.asarray(sdata.labels[region]["scale0"]["image"])[box["min_y"]:box["max_y"], box["min_x"]:box["max_x"]]
  return set(np.unique(labels[labels > 0]).tolist())


def imaging_boundaries():
  """The imaging store as the Xenium loader writes it before Xenium Onboard Analysis 1.3.0: the table annotates the
  polygons by cell id, which is the instance key of the transcripts. One transcript inside the box is assigned to a
  cell whose polygon lies outside it."""
  sdata = spatialdata_test_data.imaging()
  table = sdata.tables["table"]
  del table.uns["spatialdata_attrs"]
  table.obs["cell_id"] = table.obs_names
  sdata.tables["table"] = spatialdata_utils.annotate(table, "cell_boundaries", instance_key="cell_id")

  box = BOXES["imaging_boundaries"]
  outside = sorted(set(table.obs_names) - intersecting(sdata, "cell_boundaries", box), key=int)[0]
  points = sdata.points["transcripts"]
  transcripts = points.compute()
  in_box = inside(spatialdata_utils.coords_to_global(points, transcripts[["x", "y"]].to_numpy()), box)
  unassigned = transcripts.index[in_box & transcripts["cell_id"].isna().to_numpy()]
  transcripts.loc[unassigned[0], "cell_id"] = outside
  sdata.points["transcripts"] = PointsModel.parse(
    transcripts,
    coordinates={"x": "x", "y": "y"},
    feature_key="feature_name",
    instance_key="cell_id",
    transformations=get_transformation(points, get_all=True),
  )
  return sdata


STORES = [spatialdata_test_data.imaging, imaging_boundaries, spatialdata_test_data.spots, spatialdata_test_data.cells]

for make in STORES:
  name, box = make.__name__, BOXES[make.__name__]
  input = write_store(make(), name)
  output = temp_dir / f"{name}_crop.spatialdata.zarr"

  print(f">> Cropping {name}", flush=True)
  out = crop(input, output, box)
  assert out.returncode == 0, out.stdout + out.stderr
  sdata_in, sdata_out = sd.read_zarr(input), sd.read_zarr(output)

  print(">> The crop is a consistent store with the same elements", flush=True)
  problems = spatial_ground_truth.check(spatialdata_utils.inventory(sdata_out))
  assert problems == [], problems
  assert spatialdata_test_data.element_names(sdata_out) == spatialdata_test_data.element_names(sdata_in)

  print(">> The table keeps the observations whose annotated instance intersects the box", flush=True)
  table_in, table_out = sdata_in.tables["table"], sdata_out.tables["table"]
  attrs = table_out.uns["spatialdata_attrs"]
  region, instance_key = attrs["region"], attrs["instance_key"]
  assert 0 < table_out.n_obs < table_in.n_obs, (table_out.n_obs, table_in.n_obs)
  expected = intersecting(sdata_in, region, box)
  kept = table_in.obs[instance_key].isin(expected).to_numpy()
  if name.startswith("imaging"):
    # border cells are kept whole, their centroid can lie outside the box (circles are kept by their centre)
    assert not inside(table_in.obsm["spatial"][kept], box).all(), "expected border cells in the test data"
  assert list(table_out.obs_names) == list(table_in.obs_names[kept])
  assert np.array_equal(table_out.obsm["spatial"], table_in[kept].obsm["spatial"])

  print(">> The table and the annotated element correspond one to one", flush=True)
  element_instances = instances(sdata_out, region)
  assert len(element_instances) == len(set(element_instances)) == table_out.n_obs, len(element_instances)
  assert set(element_instances) == set(table_out.obs[instance_key].tolist())

  print(">> Shapes keep the order of the input", flush=True)
  for shapes, element in sdata_out.shapes.items():
    order = sdata_in.shapes[shapes].index.get_indexer(element.index)
    assert (order >= 0).all() and (np.diff(order) > 0).all(), shapes

  print(">> attrs are kept and the dataset id gets a suffix", flush=True)
  assert sdata_out.attrs["dataset_id"] == sdata_in.attrs["dataset_id"] + "_crop"
  assert {**sdata_out.attrs, "dataset_id": sdata_in.attrs["dataset_id"]} == sdata_in.attrs

  if name.startswith("imaging"):
    print(">> Transcripts are cropped on the right axes, in global", flush=True)
    points_in, points_out = sdata_in.points["transcripts"], sdata_out.points["transcripts"]
    transcripts_in, transcripts_out = points_in.compute(), points_out.compute()
    in_box = inside(spatialdata_utils.coords_to_global(points_in, transcripts_in[["x", "y"]].to_numpy()), box)
    assert len(transcripts_out) > 0
    assert inside(spatialdata_utils.coords_to_global(points_out, transcripts_out[["x", "y"]].to_numpy()), box).all()
    assert list(transcripts_out.index) == list(transcripts_in.index[in_box])
    assert np.array_equal(transcripts_out[["x", "y"]], transcripts_in.loc[in_box, ["x", "y"]])
    assert get_transformation(points_out, get_all=True) == get_transformation(points_in, get_all=True)
    assert points_out.attrs["spatialdata_attrs"] == points_in.attrs["spatialdata_attrs"], points_out.attrs
    assert list(points_out.columns) == list(points_in.columns)

    print(">> Transcripts keep their cell when it is kept, and are unassigned otherwise", flush=True)
    cell_in, cell_out = transcripts_in.loc[in_box, "cell_id"], transcripts_out["cell_id"]
    assert str(cell_out.dtype) == "string", cell_out.dtype
    assert cell_out.dropna().isin(table_out.obs_names).all()
    assert cell_out[cell_in.isna()].isna().all(), "a missing cell_id became assigned"
    lost = cell_in.notna() & ~cell_in.isin(table_out.obs_names)
    assert cell_out[lost].isna().all()
    assert cell_out[~lost].equals(cell_in[~lost])
    if name == "imaging_boundaries":
      assert lost.sum() > 0, "expected a transcript in the box assigned to a cell that is not kept"
      assert f"{lost.sum()} transcripts" in out.stdout, out.stdout

    print(">> Rasters are cut at the box and stay in place in global", flush=True)
    rows, cols = slice(box["min_y"], box["max_y"]), slice(box["min_x"], box["max_x"])
    for kind, raster in [("images", "image"), ("labels", "cell_labels"), ("labels", "nucleus_labels")]:
      element_in, element_out = getattr(sdata_in, kind)[raster], getattr(sdata_out, kind)[raster]
      pixels_in = np.asarray(element_in["scale0"]["image"])[..., rows, cols]
      pixels_out = np.asarray(element_out["scale0"]["image"])
      assert np.array_equal(pixels_out, pixels_in), (raster, pixels_out.shape, pixels_in.shape)
      affine = get_transformation(element_out, "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
      assert np.allclose(affine, [[1, 0, box["min_x"]], [0, 1, box["min_y"]], [0, 0, 1]]), affine

  print(">> Cropping twice gives identical stores", flush=True)
  again = temp_dir / f"{name}_crop_again.spatialdata.zarr"
  out = crop(input, again, box)
  assert out.returncode == 0, out.stdout + out.stderr
  files_out, files_again = spatialdata_test_data.files(output), spatialdata_test_data.files(again)
  assert files_out.keys() == files_again.keys(), set(files_out) ^ set(files_again)
  different = [file for file in files_out if files_out[file] != files_again[file]]
  assert different == [], different

input = temp_dir / "imaging.spatialdata.zarr"

print(">> A box outside the data fails", flush=True)
out = crop(input, temp_dir / "outside.spatialdata.zarr", {"min_x": 1000, "max_x": 1100, "min_y": 1000, "max_y": 1200})
assert out.returncode != 0
assert "empty table" in out.stderr, out.stdout + out.stderr

print(">> A box in which the annotated labels are only background fails", flush=True)
# right of the last column of cells, inside the extent of the rasters
out = crop(input, temp_dir / "background.spatialdata.zarr", {"min_x": 507, "max_x": 511, "min_y": 100, "max_y": 200})
assert out.returncode != 0
assert "empty table" in out.stderr, out.stdout + out.stderr

print(">> An empty box fails", flush=True)
for box in [
  {"min_x": 300, "max_x": 100, "min_y": 150, "max_y": 250},
  {"min_x": 100, "max_x": 300, "min_y": 250, "max_y": 250},
]:
  out = crop(input, temp_dir / "empty_box.spatialdata.zarr", box)
  assert out.returncode != 0
  assert "must be smaller than" in out.stderr, out.stdout + out.stderr

print(">> A crop that removes an item entirely fails, and names the attrs of what is gone", flush=True)
sdata = spatialdata_test_data.imaging()
points = sdata.points["transcripts"]
transcripts = points.compute()
transcripts = transcripts[spatialdata_utils.coords_to_global(points, transcripts[["x", "y"]].to_numpy())[:, 0] < 50]
sdata.points["transcripts"] = spatialdata_utils.replace_points(points, transcripts.reset_index(drop=True))
no_image = spatialdata_test_data.imaging()
set_transformation(no_image.images["image"], {"global": Translation([2000, 2000], axes=("x", "y"))}, set_all=True)
for name, store, items in [("no_transcripts", sdata, ["transcripts", "transcript_assignment"]), ("no_image", no_image, ["image"])]:
  output = temp_dir / f"{name}_crop.spatialdata.zarr"
  out = crop(write_store(store, name), output, BOXES["imaging"])
  assert out.returncode != 0 and not output.exists()
  assert "Cropping leaves an inconsistent dataset:" in out.stderr, out.stdout + out.stderr
  problems = [line for line in out.stderr.splitlines() if line.startswith("  - ")]
  expected = [key for item in items for key in spatial_ground_truth.source_attrs(item)]
  assert len(problems) == len(expected), out.stdout + out.stderr
  for problem, key in zip(problems, expected):
    assert problem.startswith(f"  - attrs['{key}'] is set, but the dataset has no "), problem

print(">> Cropping a store without ground truth fails, and does not blame the crop", flush=True)
sdata = spatialdata_test_data.vendor_only()
out = crop(write_store(sdata, "vendor_only"), temp_dir / "vendor_only_crop.spatialdata.zarr", BOXES["imaging"])
assert out.returncode != 0
assert "the dataset has no ground truth" in out.stderr, out.stdout + out.stderr
assert "The input does not follow the rules for a spatial dataset:" in out.stderr, out.stdout + out.stderr
assert "Cropping leaves" not in out.stderr, out.stdout + out.stderr

print(">> Cropping a store with another problem than its ground truth has the same header", flush=True)
sdata = spatialdata_test_data.imaging()
sdata.attrs |= {"spatial_domain_source": "author", "spatial_domain_source_description": "Made by someone."}
out = crop(write_store(sdata, "no_domains"), temp_dir / "no_domains_crop.spatialdata.zarr", BOXES["imaging"])
assert out.returncode != 0
assert "The input does not follow the rules for a spatial dataset:" in out.stderr, out.stdout + out.stderr
assert "spatial_domain_source" in out.stderr and "ground truth" not in out.stderr, out.stdout + out.stderr

print(">> A crop that removes all ground truth fails, and blames the crop", flush=True)
sdata = spatialdata_test_data.imaging()
table = sdata.tables["table"]
in_box = table.obs["instance_id"].isin(intersecting(sdata, "cell_labels", BOXES["imaging"]))
table.obs["cell_type"] = table.obs["cell_type"].where(~in_box)
out = crop(write_store(sdata, "labels_left"), temp_dir / "no_labels.spatialdata.zarr", BOXES["imaging"])
assert out.returncode != 0
assert "the dataset has no ground truth" in out.stderr, out.stdout + out.stderr
assert "Cropping leaves an inconsistent dataset" in out.stderr, out.stdout + out.stderr
assert "The input does not follow" not in out.stderr, out.stdout + out.stderr

print(">> A table without a row for an instance in the box fails", flush=True)
sdata = spatialdata_test_data.imaging()
table = sdata.tables["table"]
label = min(intersecting(sdata, "cell_labels", BOXES["imaging"]))
sdata.tables["table"] = table[table.obs["instance_id"] != label].copy()
out = crop(write_store(sdata, "missing_row"), temp_dir / "missing_row_crop.spatialdata.zarr", BOXES["imaging"])
assert out.returncode != 0
assert "ValueError: The" in out.stderr and "do not correspond one to one" in out.stderr, out.stdout + out.stderr

print(">> Transcripts without spatialdata attrs are cropped", flush=True)
sdata = spatialdata_test_data.imaging()
points = sdata.points["transcripts"]
sdata.points["transcripts"] = PointsModel.parse(
  points.compute(), coordinates={"x": "x", "y": "y"}, transformations=get_transformation(points, get_all=True)
)
output = temp_dir / "no_points_attrs_crop.spatialdata.zarr"
out = crop(write_store(sdata, "no_points_attrs"), output, BOXES["imaging"])
assert out.returncode == 0, out.stdout + out.stderr
cell_id = sd.read_zarr(output).points["transcripts"]["cell_id"].compute()
assert cell_id.dropna().isin(sd.read_zarr(output).tables["table"].obs_names).all()

print(">> Transcripts with a categorical cell_id are cropped", flush=True)
sdata = spatialdata_test_data.imaging()
points = sdata.points["transcripts"]
transcripts = points.compute()
transcripts["cell_id"] = transcripts["cell_id"].astype("category")
sdata.points["transcripts"] = PointsModel.parse(
  transcripts, coordinates={"x": "x", "y": "y"}, transformations=get_transformation(points, get_all=True)
)
output = temp_dir / "categorical_cell_id_crop.spatialdata.zarr"
out = crop(write_store(sdata, "categorical_cell_id"), output, BOXES["imaging"])
assert out.returncode == 0, out.stdout + out.stderr
cell_id = sd.read_zarr(output).points["transcripts"]["cell_id"].compute()
assert cell_id.dropna().isin(sd.read_zarr(output).tables["table"].obs_names).all()

print(">> All tests passed", flush=True)

import json
import shutil

import anndata as ad
import dask.dataframe as dd
import geopandas as gpd
import numpy as np
import pandas as pd
import pytest
import spatialdata as sd
from spatialdata.models import PointsModel, ShapesModel
from spatialdata.transformations import Identity, Scale, Sequence, Translation, get_transformation

from spatial_ground_truth import check, flags, source_attrs
from spatialdata_test_data import cells, imaging, spots, unannotated, vendor_only
from spatialdata_utils import (
  add_obs_constants,
  annotate,
  check_store,
  circles,
  coords_to_global,
  count,
  dataset_attrs,
  inventory,
  read_table,
  region_as_list,
  remove_store,
  replace_points,
  to_global,
  write,
)

CATEGORIES = ["images", "labels", "points", "shapes", "tables"]

PAR = {
  "input": "source.zarr",
  "dataset_id": "x",
  "dataset_name": "X",
  "dataset_url": None,
  "dataset_reference": ["@article{a}", "@article{b}"],
  "dataset_summary": "Summary.",
  "dataset_description": "Description.",
  "organism": "Mus musculus",
  "organism_ontology_term_id": "NCBITaxon:10090",
  "assay": None,
  "assay_ontology_term_id": "EFO:0022615",
  "tissue": "brain",
  "tissue_ontology_term_id": "UBERON:0000955",
}


def _table(n_obs=3):
  return ad.AnnData(obs=pd.DataFrame(index=[f"c{i}" for i in range(n_obs)]))


@pytest.mark.parametrize(("make", "level"), [(imaging, "moderate"), (spots, "moderate"), (cells, "moderate")])
def test_test_data_is_consistent(make, level):
  contents = inventory(make())
  assert check(contents) == []
  assert flags(contents)["ground_truth_level"] == level


@pytest.mark.parametrize("make", [vendor_only, unannotated])
def test_test_data_without_ground_truth(make):
  sdata = make()
  assert flags(inventory(sdata))["ground_truth_level"] is None
  with pytest.raises(ValueError, match="no ground truth"):
    check_store(sdata, "The store is inconsistent:")


def test_imaging_transcripts_are_assigned_to_cells_of_the_table():
  sdata = imaging()
  cell_id = sdata["transcripts"]["cell_id"].compute()

  assert str(cell_id.dtype) == "string"
  # some transcripts are not assigned to a cell, every other one to a cell of the table
  assert 0 < cell_id.isna().sum() < len(cell_id)
  assert cell_id.dropna().isin(sdata["table"].obs_names).all()


def test_imaging_polygons_and_transcripts_are_scaled_to_global():
  sdata = imaging()
  scale = 1 / sdata.attrs["micrometers_per_unit"]
  for name in ["transcripts", "cell_boundaries"]:
    affine = get_transformation(sdata[name], "global").to_affine_matrix(input_axes=("x", "y"), output_axes=("x", "y"))
    assert np.allclose(affine, np.diag([scale, scale, 1])), (name, affine)

  # in global, each polygon holds its cell's centroid and each assigned transcript lies in its cell's mask
  table = sdata["table"]
  polygons = sd.transform(sdata["cell_boundaries"], to_coordinate_system="global")
  centroids = gpd.GeoSeries(gpd.points_from_xy(*table.obsm["spatial"].T), index=table.obs_names)
  assert polygons.geometry.contains(centroids.loc[polygons.index]).all()
  transcripts = sdata["transcripts"].compute().dropna(subset=["cell_id"])
  x, y = (transcripts[["x", "y"]].to_numpy() * scale).T
  labels = np.asarray(sdata["cell_labels"]["scale0"]["image"])
  expected = table.obs["instance_id"].loc[transcripts["cell_id"]].to_numpy()
  assert np.array_equal(labels[y.astype(int), x.astype(int)], expected)


def _codecs(array_dir):
  with open(array_dir / "zarr.json") as f:
    return [codec["name"] for codec in json.load(f)["codecs"]]


def test_write_roundtrip(tmp_path):
  sdata = imaging()
  path = tmp_path / "raw.spatialdata.zarr"
  write(sdata, path)
  back = sd.read_zarr(path)

  for category in CATEGORIES:
    assert sorted(getattr(back, category)) == sorted(getattr(sdata, category)), category
  assert back.attrs == sdata.attrs
  assert back.coordinate_systems == ["global"]

  with open(path / "zarr.json") as f:
    root = json.load(f)
  assert root["zarr_format"] == 3
  assert "consolidated_metadata" in root

  # every array of the counts layer, which is sparse, is stored in shards
  counts = path / "tables" / "table" / "layers" / "counts"
  arrays = [meta.parent for meta in counts.rglob("zarr.json") if json.loads(meta.read_text())["node_type"] == "array"]
  assert arrays
  for array in arrays:
    assert _codecs(array) == ["sharding_indexed"], array


def test_write_replaces_existing_store(tmp_path):
  path = tmp_path / "raw.spatialdata.zarr"
  write(cells(), path)
  write(spots(), path)
  assert sorted(sd.read_zarr(path).shapes) == ["spots"]


def test_remove_store(tmp_path):
  path = tmp_path / "raw.spatialdata.zarr"
  write(cells(), path)
  remove_store(path)
  assert not path.exists()
  # a path that does not exist is fine, also as a string
  remove_store(str(path))
  assert list(tmp_path.iterdir()) == []


def test_coords_to_global():
  coords = np.array([[1.0, 1.0], [0.5, 2.0]])
  scale = _shapes(**{"global": Scale([2.0, 4.0], axes=("x", "y"))})
  assert np.allclose(coords_to_global(scale, coords), [[2.0, 4.0], [1.0, 8.0]])
  # first scaled, then moved
  both = Sequence([Scale([2.0, 4.0], axes=("x", "y")), Translation([10.0, 20.0], axes=("x", "y"))])
  assert np.allclose(coords_to_global(_shapes(**{"global": both}), coords), [[12.0, 24.0], [11.0, 28.0]])


def _points(df, **kwargs):
  return PointsModel.parse(
    dd.from_pandas(df, npartitions=2), transformations={"global": Scale([2.0, 2.0], axes=("x", "y"))}, **kwargs
  )


def test_replace_points():
  df = pd.DataFrame({
    "x": [1.0, 2.0, 3.0], "y": [4.0, 5.0, 6.0], "gene": pd.Categorical(["a", "b", "a"]),
    "cell_id": pd.array(["c1", None, "c2"], dtype="string"), "qv": [30.0, 20.0, 10.0],
  })
  points = _points(df, feature_key="gene", instance_key="cell_id")
  # another frame, with the columns in another order
  new = df.iloc[:2][["qv", "cell_id", "gene", "y", "x"]]
  replaced = replace_points(points, new)

  assert list(replaced.columns) == ["qv", "cell_id", "gene", "y", "x"]
  assert replaced.attrs["spatialdata_attrs"] == {"feature_key": "gene", "instance_key": "cell_id"}
  assert get_transformation(replaced, get_all=True) == get_transformation(points, get_all=True)
  assert replaced.npartitions == points.npartitions
  pd.testing.assert_frame_equal(replaced.compute(), new)


def test_replace_points_keeps_points_without_keys():
  df = pd.DataFrame({"x": [1.0, 2.0], "y": [3.0, 4.0], "qv": [1.0, 2.0]})
  points = _points(df)
  replaced = replace_points(points, dd.from_pandas(df, npartitions=1))
  assert "spatialdata_attrs" not in replaced.attrs
  assert replaced.npartitions == 1
  pd.testing.assert_frame_equal(replaced.compute(), df)


def test_read_table_reads_group(tmp_path):
  path = tmp_path / "raw.spatialdata.zarr"
  write(imaging(), path)
  expected = sd.read_zarr(path)["table"]

  _assert_same_table(read_table(path), expected)

  # the other elements are not needed to read the table
  for category in ["images", "labels", "points", "shapes"]:
    shutil.rmtree(path / category)
  _assert_same_table(read_table(path), expected)


def _assert_same_table(table, expected):
  pd.testing.assert_frame_equal(table.obs, expected.obs)
  pd.testing.assert_frame_equal(table.var, expected.var)
  assert list(table.layers) == list(expected.layers)
  assert (table.layers["counts"] != expected.layers["counts"]).nnz == 0
  assert list(table.obsm) == list(expected.obsm)
  assert np.array_equal(table.obsm["spatial"], expected.obsm["spatial"])
  assert table.uns == expected.uns
  assert table.uns["spatialdata_attrs"] == {
    "region": "cell_labels", "region_key": "region", "instance_key": "instance_id",
  }


def test_region_as_list():
  table = annotate(_table(), "cell_labels")
  table.uns["spatialdata_attrs"]["region"] = np.array(["cell_labels"])
  assert region_as_list(table).uns["spatialdata_attrs"]["region"] == ["cell_labels"]
  assert region_as_list(_table()).uns == {}


def _shapes(**transformations):
  return ShapesModel.parse(np.array([[1.0, 2.0]]), geometry=0, radius=np.ones(1), transformations=transformations)


def test_to_global():
  scale = Scale([2.0, 2.0], axes=("x", "y"))

  sdata = sd.SpatialData(shapes={"a": _shapes(aligned=scale)})
  to_global(sdata)
  assert sdata.coordinate_systems == ["global"]
  assert get_transformation(sdata["a"], "global") == scale

  sdata = sd.SpatialData(shapes={"a": _shapes(aligned=scale, pixels=Identity())})
  to_global(sdata, source="aligned")
  assert list(get_transformation(sdata["a"], get_all=True)) == ["global"]
  assert get_transformation(sdata["a"], "global") == scale


def test_to_global_requires_source():
  with pytest.raises(ValueError, match="aligned"):
    to_global(sd.SpatialData(shapes={"a": _shapes(pixels=Identity())}), source="aligned")
  with pytest.raises(ValueError, match="several coordinate systems \\(pixels, aligned\\)"):
    to_global(sd.SpatialData(shapes={"a": _shapes(pixels=Identity(), aligned=Identity())}))


def test_to_global_without_transformations():
  sdata = sd.SpatialData(shapes={"a": _shapes()})
  sdata["a"].attrs["transform"] = {}
  with pytest.raises(ValueError, match="'a' has no coordinate system"):
    to_global(sdata)


def test_add_obs_constants():
  table = _table()
  add_obs_constants(table, PAR)

  assert "assay" not in table.obs
  for key in ["organism", "organism_ontology_term_id", "assay_ontology_term_id", "tissue", "tissue_ontology_term_id"]:
    assert isinstance(table.obs[key].dtype, pd.CategoricalDtype), key
    assert list(table.obs[key]) == [PAR[key]] * 3, key


def test_add_obs_constants_requires_ontology_ids():
  with pytest.raises(ValueError, match="tissue_ontology_term_id"):
    add_obs_constants(_table(), {**PAR, "tissue_ontology_term_id": None})


def test_dataset_attrs():
  sources = {"counts": ("vendor", "Made by a pipeline."), "cell_type": ("author", "Made by people.")}
  attrs = dataset_attrs(PAR, sources, micrometers_per_unit=0.2125, other=None)
  assert attrs == {
    "dataset_id": "x",
    "dataset_name": "X",
    "dataset_reference": ["@article{a}", "@article{b}"],
    "dataset_summary": "Summary.",
    "dataset_description": "Description.",
    "counts_source": "vendor",
    "counts_source_description": "Made by a pipeline.",
    "cell_type_source": "author",
    "cell_type_source_description": "Made by people.",
    "micrometers_per_unit": 0.2125,
  }


def test_dataset_attrs_refuses_unknown_items():
  with pytest.raises(ValueError, match="'segmentation'.*expected .*cell_segmentation"):
    dataset_attrs(PAR, {"segmentation": ("vendor", "Made by a pipeline.")})


def test_circles():
  coords = np.array([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0]])
  shapes = circles(coords, ["a", "b", "c"], radius=2.5)

  assert list(shapes.index) == ["a", "b", "c"]
  assert np.array_equal(np.column_stack([shapes.geometry.x, shapes.geometry.y]), coords)
  assert list(shapes["radius"]) == [2.5] * 3
  assert list(get_transformation(shapes, get_all=True)) == ["global"]


def test_annotate():
  table = annotate(_table(), "cell_circles")

  assert table.uns["spatialdata_attrs"] == {
    "region": "cell_circles",
    "region_key": "region",
    "instance_key": "instance_id",
  }
  assert list(table.obs["region"]) == ["cell_circles"] * 3
  assert list(table.obs["instance_id"]) == ["c0", "c1", "c2"]


def test_annotate_keeps_instance_key():
  table = _table()
  table.obs["label"] = [3, 1, 2]
  table = annotate(table, "cell_labels", instance_key="label")

  assert table.uns["spatialdata_attrs"]["instance_key"] == "label"
  assert list(table.obs["label"]) == [3, 1, 2]
  assert "instance_id" not in table.obs


def test_inventory():
  contents = inventory(imaging())

  assert contents["images"] == ["image"]
  assert sorted(contents["labels"]) == ["cell_labels", "nucleus_labels"]
  assert contents["shapes"] == ["cell_boundaries"]
  assert contents["points"] == {"transcripts": ["x", "y", "feature_name", "cell_id"]}
  assert contents["table"]["regions"] == ["cell_labels"]
  assert contents["table"]["n_cell_types"] == 3
  assert contents["table"]["n_spatial_domains"] == 0
  assert contents["table"]["n_obs"] == imaging()["table"].n_obs
  assert "spatialdata_attrs" not in contents["attrs"]
  assert contents["attrs"]["cell_segmentation_source"] == "vendor"
  assert set(contents["coordinate_systems"]) == {
    "image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries",
  }
  assert all(systems == ["global"] for systems in contents["coordinate_systems"].values())
  assert json.loads(json.dumps(contents)) == contents


def test_inventory_counts_cell_types():
  contents = inventory(cells())
  assert contents["table"]["n_cell_types"] == 3
  assert "cell_type" in contents["table"]["obs_columns"]


@pytest.mark.parametrize(("terms", "expected"), [
  (["CL:0000540"], 1),
  (["CL:0000540", "unknown", "", None], 1),
  (["unknown", "", " ", "nan", None], 0),
  ([None], 0),
])
def test_inventory_counts_cell_type_ontology_terms(terms, expected):
  sdata = cells()
  table = sdata["table"]
  table.obs["cell_type_ontology_term_id"] = pd.Categorical([terms[i % len(terms)] for i in range(table.n_obs)])
  contents = inventory(sdata)
  assert contents["table"]["n_cell_type_ontology_terms"] == expected
  assert flags(contents)["has_cell_types"] is True
  assert flags(contents)["has_cell_type_ontology"] is (expected > 0)


def test_inventory_without_cell_type_ontology_terms():
  contents = inventory(spots())
  assert contents["table"]["n_cell_type_ontology_terms"] == 0


@pytest.mark.parametrize("label", ["", " ", "nan", "Unknown"])
def test_check_store_without_real_cell_types(label):
  sdata = cells()
  sdata["table"].obs["cell_type"] = pd.Categorical([label] * sdata["table"].n_obs)
  with pytest.raises(ValueError, match="no cell_type annotations in the table"):
    check_store(sdata, "The store is inconsistent:")


def test_inventory_counts_spatial_domains():
  contents = inventory(spots())
  assert contents["table"]["n_spatial_domains"] == 3
  assert contents["table"]["n_cell_types"] == 0


def _with_cell_id(sdata, cell_id):
  """`sdata` with `cell_id` as the cell ids of its transcripts, in 4 partitions."""
  points = sdata.points["transcripts"]
  transcripts = points.compute()
  transcripts["cell_id"] = cell_id
  sdata.points["transcripts"] = PointsModel.parse(
    dd.from_pandas(transcripts, npartitions=4),
    coordinates={"x": "x", "y": "y"},
    feature_key="feature_name",
    transformations=get_transformation(points, get_all=True),
  )
  return sdata


def _categorical(cell_id, extra):
  """`cell_id` as a categorical with every value and `extra` as categories."""
  return pd.Categorical(cell_id, categories=sorted({*cell_id.dropna(), *extra}))


def test_check_store():
  check_store(imaging(), "The store is inconsistent:")


def test_check_store_with_categorical_cell_ids():
  sdata = imaging()
  cell_id = sdata.points["transcripts"]["cell_id"].compute()
  # categories that no transcript has, as a subset of a categorical keeps them
  check_store(_with_cell_id(sdata, _categorical(cell_id, ["unused"])), "The store is inconsistent:")


def test_check_store_lists_every_problem():
  sdata = imaging()
  del sdata.attrs["cell_segmentation_source"]
  sdata.attrs["spatial_domain_source"] = "author"
  with pytest.raises(ValueError) as error:
    check_store(sdata, "The store is inconsistent:")
  assert str(error.value).splitlines() == [
    "The store is inconsistent:",
    *[f"  - {problem}" for problem in check(inventory(sdata))],
  ]
  assert len(str(error.value).splitlines()) == 3


@pytest.mark.parametrize("categorical", [False, True])
def test_check_store_finds_transcripts_of_cells_not_in_the_table(categorical):
  sdata = imaging()
  cell_id = sdata.points["transcripts"]["cell_id"].compute().reset_index(drop=True)
  assigned = cell_id.index[cell_id.notna()]
  cell_id[[assigned[0], assigned[-1]]] = "not_a_cell"
  if categorical:
    cell_id = _categorical(cell_id, ["unused"])
  message = r"2 transcripts assigned to 1 cell not in the table: \['not_a_cell'\]$"
  with pytest.raises(ValueError, match=message):
    check_store(_with_cell_id(sdata, cell_id), "The store is inconsistent:")


def test_count():
  assert [count(n, "cell") for n in [0, 1, 2]] == ["0 cells", "1 cell", "2 cells"]


def test_check_store_without_cell_ids():
  sdata = imaging()
  points = sdata.points["transcripts"]
  sdata.points["transcripts"] = PointsModel.parse(
    points.compute().drop(columns="cell_id"),
    coordinates={"x": "x", "y": "y"},
    feature_key="feature_name",
    transformations=get_transformation(points, get_all=True),
  )
  for key in source_attrs("transcript_assignment"):
    del sdata.attrs[key]
  check_store(sdata, "The store is inconsistent:")
  del sdata.points["transcripts"]
  for key in source_attrs("transcripts"):
    del sdata.attrs[key]
  check_store(sdata, "The store is inconsistent:")

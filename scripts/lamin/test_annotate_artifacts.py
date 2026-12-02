"""Tests for annotate_artifacts.py that don't need a LaminDB instance.

    uv run --with pytest --with "lamindb[aws,bionty]==2.12.2" --with anndata==0.13.2 \
      --with mudata==0.4.1 --with pyyaml pytest scripts/lamin/test_annotate_artifacts.py
"""

import sys
from pathlib import Path

import bionty as bt
import pytest

sys.path.insert(0, str(Path(__file__).parent))
import annotate_artifacts  # noqa: E402


def test_import_without_mudata():
  # the test resource scripts of AnnData datasets import this module without mudata installed
  import subprocess

  code = "import sys; sys.modules['mudata'] = None; import annotate_artifacts"
  subprocess.run([sys.executable, "-c", code], cwd=Path(__file__).parent, check=True)


def test_describe_dataframe_with_nullable_string_index(tmp_path):
  # with pandas 3, anndata writes string indexes as nullable string arrays (a group), as
  # the OP3 loader does
  import anndata as ad
  import numpy as np
  import pandas as pd
  import zarr

  obs = pd.DataFrame({"a": [1, 2, 3], "b": ["x", "y", "z"]}, index=pd.Index(["c1", "c2", None], dtype="string"))
  with ad.settings.override(allow_write_nullable_strings=True):
    ad.AnnData(X=np.zeros((3, 2)), obs=obs).write_zarr(tmp_path / "test.zarr")
  root = zarr.open_group(tmp_path / "test.zarr", mode="r")
  assert isinstance(root["obs"][root["obs"].attrs["_index"]], zarr.Group)

  assert annotate_artifacts._describe_element(root["obs"]) == {"type": "dataframe", "shape": [3, 2]}


@pytest.mark.parametrize("current", [
  None,
  # set by the output rules in src/config/lamin_denbi.config
  "Raw scRNA-seq dataset",
  "Common multimodal dataset",
  # nf-lamin's default
  "Output artifact for run 12",
])
def test_generic_description_becomes_summary(current):
  assert annotate_artifacts._description(current, "A summary") == "A summary"


def test_specific_description_is_kept():
  assert annotate_artifacts._description("Immune Cell Atlas, three donors", "A summary") == "Immune Cell Atlas, three donors"
  assert annotate_artifacts._description(None, None) is None


def test_slot_schema_name():
  items = [{"name": "normalized"}, {"name": "counts"}]
  assert annotate_artifacts.slot_schema_name("layers", items) == "layers: counts, normalized"
  items = [{"name": f"column_{i}"} for i in range(5)]
  assert annotate_artifacts.slot_schema_name("obs", items) == "obs: 5 features"


def _content(slots, keys=None):
  # what lamindb hashes a composite schema by: its slot keys and their features, not the names
  return frozenset(
    (key, slot, frozenset((i["name"], i["type"], i.get("multiple", False), i.get("required", True)) for i in items))
    for key, (slot, items) in slots.items()
    if keys is None or key in keys
  )


def test_formats_have_distinct_composite_schemas():
  # a composite schema is named after its format, so two formats with the same slots would
  # share one schema, renamed to whichever format was annotated last
  repo = Path(__file__).parents[2]
  full, curated = {}, {}
  for path in annotate_artifacts.SPECS.values():
    fmt = annotate_artifacts.load_spec(repo / path)["info"]["format"]
    slots = annotate_artifacts.slot_items(fmt)
    full.setdefault(_content(slots), []).append(path)
    for modalities in [["rna", "prot"], ["rna", "atac"]] if fmt["type"] == "mudata_zarr" else [None]:
      keys = annotate_artifacts.curated_slot_names(modalities)
      curated.setdefault(_content(slots, keys), []).append((path, modalities))
  assert [paths for paths in full.values() if len(paths) > 1] == []
  assert [paths for paths in curated.values() if len(paths) > 1] == []


def _anndata(n_obs=6, n_vars=4, slots=True):
  import anndata as ad
  import numpy as np
  import pandas as pd
  from scipy import sparse

  rng = np.random.default_rng(0)
  obs = pd.DataFrame(
    {
      "cell_type": pd.Categorical(rng.choice(["B", "T"], n_obs)),
      "donor_id": [f"d{i % 2}" for i in range(n_obs)],
      "size_factors": rng.random(n_obs),
    },
    index=[f"cell{i}" for i in range(n_obs)],
  )
  var = pd.DataFrame(
    {"feature_name": [f"g{i}" for i in range(n_vars)], "hvg": [True, False] * (n_vars // 2)},
    index=[f"gene{i}" for i in range(n_vars)],
  )
  counts = sparse.random(n_obs, n_vars, density=0.5, format="csr", random_state=0)
  # no X either without slots, as anndata 0.13 lists X in layers as `None (.X)`
  adata = ad.AnnData(X=counts.copy() if slots else None, obs=obs, var=var)
  if slots:
    adata.layers["counts"] = counts
    adata.layers["normalized"] = counts.toarray()
    adata.obsm["X_pca"] = rng.random((n_obs, 3))
    adata.obsm["X_umap"] = rng.random((n_obs, 2))
    # mixed case, which zarr sorts by casefold rather than by code point
    adata.obsm["spatial"] = rng.random((n_obs, 2))
    adata.obsp["knn_connectivities"] = sparse.random(n_obs, n_obs, density=0.3, format="csr", random_state=0)
    adata.varm["pca_loadings"] = rng.random((n_vars, 3))
    adata.uns["dataset_id"] = "test"
    adata.uns["dataset_reference"] = ["ref1", "ref2"]
    adata.uns["knn"] = {"params": {"n_neighbors": 15}}
    adata.uns["pca_variance"] = np.arange(3.0)
    adata.uns["n_cells"] = 6
    adata.uns["Organism"] = "human"
  return adata


def _write(data, path):
  # zarr lists the members of a group in the order their metadata arrives, so the library only
  # prints keys in a stable order for a store with consolidated metadata; the readers under
  # test open the store with and without it
  import zarr

  data.write_zarr(path)
  zarr.consolidate_metadata(path)


@pytest.mark.parametrize("consolidated", [True, False])
def test_anndata_repr_matches_library(tmp_path, consolidated):
  import anndata as ad
  import zarr

  _write(_anndata(), tmp_path / "test.zarr")
  expected = repr(ad.read_zarr(tmp_path / "test.zarr"))
  assert "layers: 'counts', 'normalized', None (.X)" in expected
  assert "obsm: 'spatial', 'X_pca', 'X_umap'" in expected

  root = zarr.open_group(tmp_path / "test.zarr", mode="r", use_consolidated=consolidated)
  assert annotate_artifacts._anndata_repr(root) == expected


def test_anndata_repr_follows_consolidated_order(tmp_path):
  # a store consolidated by another tool can list its members in another order
  import json

  import anndata as ad
  import zarr

  path = tmp_path / "test.zarr"
  _write(_anndata(), path)
  meta = json.loads((path / "zarr.json").read_text())
  members = meta["consolidated_metadata"]["metadata"]
  meta["consolidated_metadata"]["metadata"] = dict(reversed(members.items()))
  (path / "zarr.json").write_text(json.dumps(meta))
  expected = repr(ad.read_zarr(path))
  assert "obsm: 'X_umap', 'X_pca', 'spatial'" in expected

  assert annotate_artifacts._anndata_repr(zarr.open_group(path, mode="r")) == expected


def test_anndata_repr_without_optional_slots(tmp_path):
  import anndata as ad
  import zarr

  _write(_anndata(slots=False), tmp_path / "test.zarr")
  expected = repr(ad.read_zarr(tmp_path / "test.zarr"))
  assert "obsm" not in expected and "uns" not in expected and "layers" not in expected

  assert annotate_artifacts._anndata_repr(zarr.open_group(tmp_path / "test.zarr", mode="r", use_consolidated=False)) == expected


@pytest.mark.parametrize("consolidated", [True, False])
def test_mudata_repr_matches_library(tmp_path, consolidated):
  import mudata
  import numpy as np
  import zarr

  rna = _anndata()
  # mudata writes a missing X as an element with encoding type `null`
  rna.X = None
  prot = _anndata(n_vars=2, slots=False)
  prot.var_names = ["CD4", "CD8"]
  prot.X = np.ones((prot.n_obs, 2))
  prot.obsm["X_svd"] = np.zeros((prot.n_obs, 2))
  prot.obsm["gene_activity"] = np.zeros((prot.n_obs, 2))
  mdata = mudata.MuData({"rna": rna, "prot": prot})
  mdata.obs["batch"] = ["b1", "b2"] * 3
  mdata.obs["donor_id"] = rna.obs["donor_id"]
  mdata.uns["dataset_id"] = "test"
  mdata.uns["dataset_organism"] = ["homo_sapiens"]
  _write(mdata, tmp_path / "test.mudata.zarr")
  expected = repr(mudata.read_zarr(tmp_path / "test.mudata.zarr"))
  assert "2 modalities" in expected and "batch" in expected
  assert "obsm:\t'gene_activity', 'X_svd'" in expected

  root = zarr.open_group(tmp_path / "test.mudata.zarr", mode="r", use_consolidated=consolidated)
  assert annotate_artifacts._mudata_repr(root) == expected


def test_repr_does_not_read_data(tmp_path):
  import anndata as ad
  import zarr

  path = tmp_path / "test.zarr"
  _write(_anndata(), path)
  expected = repr(ad.read_zarr(path))
  # corrupt every chunk of X and the layers; missing chunks would silently read as fill values
  for slot in ["X", "layers"]:
    for chunk in (path / slot).rglob("*"):
      if chunk.is_file() and chunk.name != "zarr.json":
        chunk.write_bytes(b"not a chunk")
  with pytest.raises(Exception):
    ad.read_zarr(path)

  assert annotate_artifacts._anndata_repr(zarr.open_group(path, mode="r", use_consolidated=False)) == expected


@pytest.mark.parametrize("annotated, has_repr, force, step", [
  (False, False, False, "annotate"),
  (False, True, False, "annotate"),
  # annotated before the repr feature existed
  (True, False, False, "repr"),
  (True, True, False, None),
  (True, True, True, "annotate"),
  (True, False, True, "annotate"),
])
def test_annotation_step(annotated, has_repr, force, step):
  assert annotate_artifacts.annotation_step(annotated, has_repr, force) == step


def test_formats_have_repr():
  assert annotate_artifacts.FORMATS["anndata_zarr"]["repr"] is annotate_artifacts._anndata_repr
  assert annotate_artifacts.FORMATS["mudata_zarr"]["repr"] is annotate_artifacts._mudata_repr


def test_placeholder_registries_cover_cellxgene_unknowns():
  # CELLxGENE schema 5 allows "unknown" in these columns (and "na" for ethnicity), so they
  # need a placeholder term to validate; the Census release of 2025-11-08 has unknown cell types
  assert annotate_artifacts.PLACEHOLDER_REGISTRIES == {
    "cell_type_ontology_term_id": bt.CellType,
    "development_stage_ontology_term_id": bt.DevelopmentalStage,
    "self_reported_ethnicity_ontology_term_id": bt.Ethnicity,
    "sex_ontology_term_id": bt.Phenotype,
  }

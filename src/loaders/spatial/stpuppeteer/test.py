import json
import subprocess
import sys
from pathlib import Path

import anndata as ad
import dask.dataframe as dd
import geopandas as gpd
import numpy as np
import pandas as pd
import scipy.sparse as sp
import shapely
import spatialdata as sd
import yaml
from openproblems.project.component_tests.run_and_check_output import check_format
from spatialdata.models import PointsModel, ShapesModel, TableModel
from spatialdata.transformations import Identity, get_transformation

## VIASH START
meta = {
  "executable": "target/executable/loaders/spatial/stpuppeteer/stpuppeteer",
  "config": "target/executable/loaders/spatial/stpuppeteer/.config.vsh.yaml",
  "resources_dir": "src/utils",
  "temp_dir": "/tmp",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatial_ground_truth
import spatialdata_utils

temp_dir = Path(meta["temp_dir"])
rng = np.random.default_rng(0)

PAR = {
  "dataset_id": "stpuppeteer_test",
  "dataset_name": "STPuppeteer test",
  "dataset_summary": "A short summary.",
  "dataset_description": "A couple of paragraphs worth of text.",
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "assay": "in silico simulation of 10x Xenium (STPuppeteer)",
  "assay_ontology_term_id": "EFO:0022615",
  "tissue": "kidney",
  "tissue_ontology_term_id": "UBERON:0002113",
}

# a 3 x 3 grid of square cells of 10 µm, 2 µm apart; nuclei are the middle 4 µm
SIDE, GAP, N = 10.0, 2.0, 3
GENES = [f"gene_{i}" for i in range(6)]


def fake_simulation(path):
  """A store laid out as `STpuppet.save()` writes it, with the truth of every transcript known by construction.

  Returns the expected observed counts (by the polygon a transcript lies in) and true counts (by the cell that made it).
  """
  ids = [f"cell_{i + 1}" for i in range(N * N)]
  corners = [((i % N) * (SIDE + GAP), (i // N) * (SIDE + GAP)) for i in range(N * N)]
  cells = [shapely.box(x, y, x + SIDE, y + SIDE) for x, y in corners]
  nuclei = [shapely.box(x + 3, y + 3, x + 7, y + 7) for x, y in corners]
  types = np.array(["ct_a", "ct_b", "ct_c"] * N)

  rows, inside = [], np.zeros((N * N, len(GENES)), dtype=np.int32)
  observed, true = np.zeros_like(inside), np.zeros_like(inside)
  for c, (x, y) in enumerate(corners):
    for _ in range(int(rng.integers(20, 40))):
      g = int(rng.integers(len(GENES)))
      px, py = x + rng.uniform(0.5, SIDE - 0.5), y + rng.uniform(0.5, SIDE - 0.5)
      rows.append((px, py, GENES[g], ids[c], types[c], ids[c], 0))
      inside[c, g] += 1
      observed[c, g] += 1
      true[c, g] += 1
  # leaked: cell 1 into its neighbor cell 2 (counted there), cell 3 into the gap beside it (counted nowhere)
  for _ in range(5):
    rows.append((SIDE + GAP + 5, 5, GENES[0], ids[0], types[0], ids[1], 1))
    observed[1, 0] += 1
    true[0, 0] += 1
  for _ in range(4):
    rows.append((2 * SIDE + GAP + 1, 5, GENES[1], ids[2], types[2], None, 1))
    true[2, 1] += 1
  # background: made by no cell, in the gap between rows
  for _ in range(3):
    rows.append((5, SIDE + 1, GENES[2], "UNASSIGNED", None, None, 0))

  df = pd.DataFrame(rows, columns=["x", "y", "feature_name", "cell_id", "celltype_sim", "apparent_cell_id", "is_leaked"])
  df["z"] = rng.uniform(0, 1, len(df))
  df["overlaps_nucleus"] = [int(any(n.contains(shapely.Point(a, b)) for n in nuclei)) for a, b in zip(df.x, df.y)]
  df["transcript_id"] = [f"tr_{i}" for i in range(len(df))]
  df["is_leaked"] = df["is_leaked"].astype("int8")
  df["feature_name"] = df["feature_name"].astype("category")
  df["cell_id"] = df["cell_id"].astype("category")
  points = PointsModel.parse(dd.from_pandas(df, npartitions=1), coordinates={"x": "x", "y": "y", "z": "z"},
                             feature_key="feature_name", instance_key="cell_id")

  attrs = pd.DataFrame({"cell_id": ids, "celltype": types, "cell_area": [c.area for c in cells],
                        "leakage_percentage": 0.1}, index=pd.Index(ids, name="cell_id"))
  shapes = {name: ShapesModel.parse(gpd.GeoDataFrame(attrs.copy(), geometry=polys))
            for name, polys in [("cells", cells), ("nuclei", nuclei)]}

  # as STPuppeteer writes it: the index is named after the `cell_id` column
  obs = attrs.copy()
  obs["cell_centroid_x"] = [c.centroid.x for c in cells]
  obs["cell_centroid_y"] = [c.centroid.y for c in cells]
  obs["instance_id"] = ids
  obs["region"] = "cells"
  table = ad.AnnData(X=sp.csr_matrix(inside), obs=obs, var=pd.DataFrame({"baseline_mu": 0.1}, index=pd.Index(GENES)))
  table.obsm["program_activation"] = rng.uniform(0, 1, (N * N, 2))
  table.uns["simulation_config"] = {"seed": 7, "schema_version": "1.0"}
  table.uns["simulator"] = {"commit": "abc1234def", "settings": {"knob": "leakage", "level": 0.2}}
  table = TableModel.parse(table, region="cells", region_key="region", instance_key="instance_id")
  gene_params = TableModel.parse(ad.AnnData(X=np.zeros((len(GENES), 0), dtype=np.float32),
                                            obs=pd.DataFrame({"baseline_mu": 0.1}, index=pd.Index(GENES))))
  sd.SpatialData(points={"transcripts": points}, shapes=shapes,
                 tables={"counts": table, "gene_params": gene_params}).write(path, overwrite=True)
  return ids, observed, true


def run(*args):
  return subprocess.run([meta["executable"], *map(str, args)], capture_output=True, text=True)


def loader_args(input, output, *extra):
  args = ["--input", input, "--output", output, *extra]
  for key, value in PAR.items():
    args += [f"--{key}", value]
  return args


def assert_fails(message, input, *extra):
  output = temp_dir / "fails.spatialdata.zarr"
  out = run(*loader_args(input, output, *extra))
  assert out.returncode != 0, out.stdout + out.stderr
  assert message in out.stderr, out.stdout + out.stderr
  assert not output.exists()


with open(meta["config"]) as f:
  config = yaml.safe_load(f)
output_arg = next(arg for group in config["argument_groups"] for arg in group["arguments"] if arg["name"] == "--output")

simulation = temp_dir / "simulation.zarr"
ids, observed, true = fake_simulation(simulation)

obs_csv = temp_dir / "obs.csv"
pd.DataFrame({"cell_id": ids, "region_label": ["tumor"] * 6 + ["immune"] * 3, "x_um": np.arange(9.0)}).to_csv(obs_csv, index=False)
protein_path = temp_dir / "protein.h5ad"
ad.AnnData(X=rng.uniform(0, 100, (N * N + 1, 3)).astype(np.float32),
           obs=pd.DataFrame(index=pd.Index([*ids[::-1], "cell_99"])),
           var=pd.DataFrame(index=pd.Index(["CD3E", "PanCK", "CD68"]))).write_h5ad(protein_path)

print(">> Loading with every option", flush=True)
output = temp_dir / "full.spatialdata.zarr"
out = run(*loader_args(
  simulation, output, "--input_obs", obs_csv, "--spatial_domain_column", "region_label",
  "--spatial_domain_source_description", "Made up for this test.", "--input_protein", protein_path,
  "--protein_source_description", "Random numbers.",
))
assert out.returncode == 0, out.stdout + out.stderr
check_format({**output_arg, "clean_name": "output", "value": str(output)})
sdata = sd.read_zarr(output)
spatialdata_utils.check_store(sdata, "The output is inconsistent:")

assert set(sdata.points) == {"transcripts"}
assert set(sdata.shapes) == {"cell_boundaries", "nucleus_boundaries"}
assert set(sdata.tables) == {"table", "gene_params", "protein"}
for _, name, element in sdata.gen_spatial_elements():
  assert list(get_transformation(element, get_all=True)) == ["global"], name

table = sdata.tables["table"]
assert list(table.obs_names) == ids
assert np.array_equal(table.layers["counts"].toarray(), observed), "counts are not by the polygon a transcript lies in"
assert np.array_equal(table.layers["counts_true"].toarray(), true), "counts_true are not by the cell that made it"
assert table.layers["counts"].dtype.kind == "i"
assert table.obs["cell_type"].astype(str).tolist() == ["ct_a", "ct_b", "ct_c"] * N
assert table.obs["spatial_domain"].astype(str).tolist() == ["tumor"] * 6 + ["immune"] * 3
assert "x_um" in table.obs and "sim_cell_area" in table.obs and "sim_baseline_mu" in table.var
assert "sim_program_activation" in table.obsm
assert np.allclose(table.obsm["spatial"][0], [5, 5])
assert table.uns["spatialdata_attrs"]["region"] == "cell_boundaries"

tx = sdata.points["transcripts"].compute()
assert int(tx["is_leaked"].sum()) == 9 and int(tx["is_background"].sum()) == 3
assert tx["cell_id"].isna().sum() == 4 + 3, "transcripts outside every cell must have no cell_id"
leaked_in = tx[tx["is_leaked"] & tx["cell_id"].notna()]
assert (leaked_in["cell_id"] == "cell_2").all() and (leaked_in["true_cell_id"] == "cell_1").all()
assert tx.loc[tx["is_background"], "true_cell_id"].isna().all()

protein = sdata.tables["protein"]
assert list(protein.obs_names) == ids and protein.n_vars == 3 and "counts" in protein.layers

flags = spatial_ground_truth.flags(spatialdata_utils.inventory(sdata))
assert flags["has_cell_types"] and flags["has_cell_segmentation"] and flags["has_spatial_domains"], flags
assert sdata.attrs["is_simulated"] is True
assert sdata.attrs["simulator_commit"] == "abc1234def"
assert sdata.attrs["simulation_seed"] == 7
assert sdata.attrs["simulation_settings"] == {"knob": "leakage", "level": 0.2}
assert sdata.attrs["micrometers_per_unit"] == 1.0
assert sdata.attrs["cell_type_source"] == "author" and sdata.attrs["spatial_domain_source"] == "author"

print(">> Loading with only the required arguments, settings given as an argument", flush=True)
output = temp_dir / "minimal.spatialdata.zarr"
out = run(*loader_args(simulation, output, "--simulation_settings", '{"knob": "none"}'))
assert out.returncode == 0, out.stdout + out.stderr
check_format({**output_arg, "clean_name": "output", "value": str(output)})
sdata = sd.read_zarr(output)
assert set(sdata.tables) == {"table", "gene_params"}
assert "spatial_domain" not in sdata.tables["table"].obs and "spatial_domain_source" not in sdata.attrs
assert sdata.attrs["simulation_settings"] == {"knob": "none"}

print(">> Refusing bad input", flush=True)
broken = temp_dir / "no_counts.zarr"
s = sd.read_zarr(simulation)
del s.tables["counts"]
s.write(broken, overwrite=True)
assert_fails("is not an STPuppeteer simulation", broken)

future = temp_dir / "future_schema.zarr"
s = sd.read_zarr(simulation)
s.tables["counts"].uns["simulation_config"]["schema_version"] = "2.0"
s.write(future, overwrite=True)
assert_fails("this loader reads major versions 1", future)

unknown_csv = temp_dir / "unknown.csv"
pd.DataFrame({"cell_id": ["cell_1", "cell_99"], "label": ["a", "b"]}).to_csv(unknown_csv, index=False)
assert_fails("not in the simulation", simulation, "--input_obs", unknown_csv)
assert_fails("needs --spatial_domain_source_description", simulation, "--input_obs", obs_csv,
             "--spatial_domain_column", "region_label")
assert_fails("is not a column of --input_obs", simulation, "--input_obs", obs_csv, "--spatial_domain_column", "nope")
short_protein = temp_dir / "short_protein.h5ad"
ad.AnnData(X=np.ones((2, 1), dtype=np.float32), obs=pd.DataFrame(index=pd.Index(ids[:2]))).write_h5ad(short_protein)
assert_fails("have no row in --input_protein", simulation, "--input_protein", short_protein)

print(">> All tests passed", flush=True)

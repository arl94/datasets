import json
import sys
from pathlib import Path

import anndata as ad
import dask.dataframe as dd
import geopandas as gpd
import numpy as np
import pandas as pd
import scipy.sparse as sp
import spatialdata as sd
from spatialdata.models import PointsModel, ShapesModel
from spatialdata.transformations import Identity, get_transformation

## VIASH START
par = {
  "input": "simulation.zarr",
  "input_obs": None,
  "input_protein": None,
  "spatial_domain_column": None,
  "spatial_domain_source_description": None,
  "protein_source_description": None,
  "simulator_commit": None,
  "simulation_settings": None,
  "dataset_id": "stpuppeteer_test",
  "dataset_name": "STPuppeteer test",
  "dataset_url": None,
  "dataset_reference": None,
  "dataset_summary": "A simulated dataset.",
  "dataset_description": "A simulated dataset.",
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "assay": "in silico simulation of 10x Xenium (STPuppeteer)",
  "assay_ontology_term_id": "EFO:0022615",
  "tissue": "kidney",
  "tissue_ontology_term_id": "UBERON:0002113",
  "output": "raw.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_utils
from spatial_ground_truth import TABLE

# the major versions of STPuppeteer's config schema (`uns["simulation_config"]["schema_version"]` of `counts`) that
# this loader was tested on; STPuppeteer's output is still changing, so another major version is refused
SCHEMA_MAJOR_VERSIONS = ["1"]
# the cell id STPuppeteer gives background molecules, which no cell produced
UNASSIGNED = "UNASSIGNED"
SIMULATOR_URL = "https://github.com/Jieran-S/STpuppeteer"
# the elements of an STPuppeteer store, and the names they get in the raw spatial format
SHAPES = {"cells": "cell_boundaries", "nuclei": "nucleus_boundaries"}
CELLS = "cell_boundaries"
# columns of STPuppeteer's cell table that the table already has under another name, or that only link it
OBS_DROPPED = ["cell_id", "instance_id", "region", "celltype"]


def read_csv(path):
  with open(path, "rb") as f:
    compression = "gzip" if f.read(2) == b"\x1f\x8b" else None
  return pd.read_csv(path, compression=compression)


def read_anndata(path):
  return ad.read_zarr(path) if str(path).rstrip("/").endswith(".zarr") else ad.read_h5ad(path)


def check_input(src):
  """Refuse a store that is not an STPuppeteer simulation, or whose elements are not in micrometers in `global`."""
  missing = [
    f"{kind}/{name}" for kind, names in [("points", ["transcripts"]), ("shapes", list(SHAPES)), ("tables", ["counts"])]
    for name in names if name not in getattr(src, kind)
  ]
  if missing:
    raise ValueError(f"'{par['input']}' is not an STPuppeteer simulation: it has no {', '.join(missing)}")
  version = str(src.tables["counts"].uns.get("simulation_config", {}).get("schema_version", ""))
  if version.split(".")[0] not in SCHEMA_MAJOR_VERSIONS:
    raise ValueError(
      f"The simulation has config schema version '{version}'; this loader reads major versions "
      f"{', '.join(SCHEMA_MAJOR_VERSIONS)}"
    )
  for name, element in [("transcripts", src.points["transcripts"]), *[(k, src.shapes[k]) for k in SHAPES]]:
    transformations = get_transformation(element, get_all=True)
    if list(transformations) != ["global"] or not isinstance(transformations["global"], Identity):
      raise ValueError(f"Element '{name}' has transformations {transformations}, expected only an Identity to 'global'")


def aggregate(cell_ids, genes, obs_names, var_names):
  """Cells x genes counts of the transcripts by `cell_ids`; missing cell ids are not counted."""
  row = pd.Categorical(cell_ids, categories=obs_names).codes
  col = pd.Categorical(genes, categories=var_names).codes
  keep = (row >= 0) & (col >= 0)
  matrix = sp.coo_matrix(
    (np.ones(keep.sum(), dtype=np.int32), (row[keep], col[keep])), shape=(len(obs_names), len(var_names))
  ).tocsr()
  matrix.sum_duplicates()
  return matrix


def make_transcripts(points, genes):
  """The transcripts with the observed assignment as `cell_id`, and the truth of the simulation in other columns."""
  tx = points.compute()
  true_cell = tx["cell_id"].astype(str)
  observed = tx["apparent_cell_id"].astype(object)
  observed = observed.where(observed.notna() & (observed.astype(str) != "None"), None)
  df = pd.DataFrame({
    "x": tx["x"].astype("float64").to_numpy(),
    "y": tx["y"].astype("float64").to_numpy(),
    "z": tx["z"].astype("float64").to_numpy(),
    "feature_name": pd.Categorical(tx["feature_name"].astype(str), categories=list(genes)),
    "cell_id": pd.array(observed.to_numpy(), dtype="string"),
    "overlaps_nucleus": tx["overlaps_nucleus"].astype(bool).to_numpy(),
    "transcript_id": np.arange(len(tx), dtype="int64"),
    "true_cell_id": pd.array(true_cell.where(true_cell != UNASSIGNED).to_numpy(), dtype="string"),
    "true_cell_type": pd.array(tx["celltype_sim"].astype(object).to_numpy(), dtype="string"),
    "is_leaked": tx["is_leaked"].astype(bool).to_numpy(),
    "is_background": (true_cell == UNASSIGNED).to_numpy(),
  })
  if df["feature_name"].isna().any():
    raise ValueError("Transcripts have genes that are not in the counts table")
  print(
    f">> {len(df)} transcripts: {int(df['is_leaked'].sum())} leaked, {int(df['is_background'].sum())} background, "
    f"{int(df['cell_id'].isna().sum())} outside every cell",
    flush=True,
  )
  element = PointsModel.parse(
    dd.from_pandas(df, npartitions=max(1, len(df) // 2_000_000)),
    coordinates={"x": "x", "y": "y", "z": "z"},
    feature_key="feature_name",
    instance_key="cell_id",
    transformations={"global": Identity()},
    sort=True,
  )
  return df, element[list(df.columns)]


def make_shapes(src, cell_ids):
  shapes = {}
  for old, new in SHAPES.items():
    gdf = src.shapes[old]
    gdf = gpd.GeoDataFrame(geometry=gdf.geometry.to_numpy(), index=pd.Index(gdf.index.astype(str)))
    missing = cell_ids.difference(gdf.index)
    if len(missing) > 0:
      raise ValueError(f"{spatialdata_utils.count(len(missing), 'cell')} of the table have no polygon in '{old}'")
    shapes[new] = ShapesModel.parse(gdf.loc[cell_ids], transformations={"global": Identity()})
  return shapes


def add_input_obs(obs, cell_ids):
  extra = read_csv(par["input_obs"])
  if "cell_id" not in extra:
    raise ValueError(f"--input_obs has no column 'cell_id'; it has {list(extra.columns)}")
  extra["cell_id"] = extra["cell_id"].astype(str)
  unknown = sorted(set(extra["cell_id"]) - set(cell_ids))
  if unknown:
    raise ValueError(f"--input_obs has {spatialdata_utils.count(len(unknown), 'cell')} not in the simulation: {unknown[:5]}")
  extra = extra.set_index("cell_id").reindex(cell_ids)
  replaced = [column for column in extra.columns if column in obs]
  if replaced:
    raise ValueError(f"--input_obs columns {replaced} would replace columns the loader writes")
  for column in extra.columns:
    values = extra[column]
    obs[column] = pd.Categorical(values.astype(object).where(values.notna(), None)) if values.dtype == object else values.to_numpy()
  column = par["spatial_domain_column"]
  if column:
    if column not in extra:
      raise ValueError(f"--spatial_domain_column '{column}' is not a column of --input_obs")
    obs["spatial_domain"] = pd.Categorical(extra[column].astype(object).where(extra[column].notna(), None))


def make_table(src, points, cell_ids, genes):
  counts_tab = src.tables["counts"]
  observed = aggregate(points["cell_id"].to_numpy(dtype=object), points["feature_name"].astype(str).to_numpy(), cell_ids, genes)
  true = aggregate(points["true_cell_id"].to_numpy(dtype=object), points["feature_name"].astype(str).to_numpy(), cell_ids, genes)
  inside = sp.csr_matrix(counts_tab.X).astype(np.int32)
  # STPuppeteer adds leaked molecules on top of its count matrix, so every cell produced at least its counts
  if (true - inside).min() < 0:
    raise ValueError("A cell produced fewer transcripts than its simulated counts: the store is not consistent")

  obs = pd.DataFrame(index=pd.Index(cell_ids, name=None))
  obs["cell_id"] = cell_ids.to_numpy()
  obs["cell_type"] = pd.Categorical(counts_tab.obs["celltype"].astype(str).to_numpy())
  for column in counts_tab.obs.columns.difference(OBS_DROPPED, sort=False):
    obs[f"sim_{column}"] = counts_tab.obs[column].to_numpy()
  if par["input_obs"]:
    add_input_obs(obs, cell_ids)
  for column in obs.columns:
    if obs[column].dtype == object:
      obs[column] = pd.Categorical(obs[column].astype(str))

  var = pd.DataFrame({"feature_id": genes.to_numpy(), "feature_name": genes.to_numpy()}, index=pd.Index(genes, name=None))
  for column in counts_tab.var.columns:
    var[f"sim_{column}"] = counts_tab.var[column].to_numpy()

  table = ad.AnnData(obs=obs, var=var, layers={"counts": observed, "counts_true": true, "counts_simulated_inside": inside})
  # the polygons are in micrometers with an Identity to global, so the centroids are in global units as they are
  table.obsm["spatial"] = counts_tab.obs[["cell_centroid_x", "cell_centroid_y"]].to_numpy(dtype=float)
  for key, value in counts_tab.obsm.items():
    table.obsm[f"sim_{key}"] = np.asarray(value)
  spatialdata_utils.add_obs_constants(table, par)
  return spatialdata_utils.annotate(table, CELLS, instance_key="cell_id")


def make_protein(cell_ids, spatial):
  protein = read_anndata(par["input_protein"])
  protein.obs_names = protein.obs_names.astype(str)
  missing = cell_ids.difference(protein.obs_names)
  if len(missing) > 0:
    raise ValueError(f"{spatialdata_utils.count(len(missing), 'simulated cell')} have no row in --input_protein: {list(missing[:5])}")
  protein = protein[cell_ids].copy()
  values = protein.layers["counts"] if "counts" in protein.layers else protein.X
  table = ad.AnnData(
    obs=pd.DataFrame({"cell_id": cell_ids.to_numpy()}, index=pd.Index(cell_ids.to_numpy(), name=None)),
    var=pd.DataFrame(index=pd.Index(protein.var_names.astype(str), name=None)),
    layers={"counts": values},
  )
  table.obsm["spatial"] = spatial.copy()
  print(f">> Protein: {table.n_obs} cells x {table.n_vars} proteins", flush=True)
  return spatialdata_utils.annotate(table, CELLS, instance_key="cell_id")


def simulation_attrs(counts_tab, points):
  """How the dataset was made: the commit, seed and varied settings of the simulation."""
  config = dict(counts_tab.uns.get("simulation_config", {}))
  recorded = dict(counts_tab.uns.get("simulator", {}))
  commit = par["simulator_commit"] or recorded.get("commit") or "unknown"
  if par["simulation_settings"]:
    settings = json.loads(par["simulation_settings"])
  else:
    settings = json.loads(json.dumps(recorded.get("settings", {}), default=lambda value: np.asarray(value).tolist()))
  seed = config.get("seed")
  return {
    "is_simulated": True,
    "simulator": "STPuppeteer",
    "simulator_url": SIMULATOR_URL,
    "simulator_commit": str(commit),
    "simulation_seed": -1 if seed is None else int(seed),
    "simulation_settings": settings,
  }, {
    "n_transcripts": len(points), "n_leaked": int(points["is_leaked"].sum()),
    "n_background": int(points["is_background"].sum()), "n_outside_cells": int(points["cell_id"].isna().sum()),
  }


def make_sources(attrs, has_domains):
  how = (
    f"Simulated with STPuppeteer ({SIMULATOR_URL}, commit {attrs['simulator_commit'][:10]}, "
    f"seed {attrs['simulation_seed']})."
  )
  sources = {
    "transcripts": ("author", f"Transcript positions simulated by STPuppeteer. {how}"),
    "nucleus_segmentation": ("author", f"The true nucleus polygons of the simulation. {how}"),
    "cell_segmentation": ("author", f"The true cell polygons of the simulation. {how}"),
    "transcript_assignment": (
      "author",
      "Each transcript is assigned to the true cell polygon that holds it, so a leaked transcript counts for the "
      "neighbor it lies in; the cell that produced it is in `true_cell_id`.",
    ),
    "counts": (
      "author",
      "The simulated transcripts counted by the true cell polygon they lie in; `counts_true` counts them by the cell "
      "that produced them.",
    ),
    "cell_type": ("author", f"The cell type each cell was simulated as. {how}"),
  }
  if has_domains:
    description = par["spatial_domain_source_description"]
    if not description:
      raise ValueError("--spatial_domain_column needs --spatial_domain_source_description")
    sources["spatial_domain"] = ("author", description)
  return sources


print(f">> Reading '{par['input']}'", flush=True)
src = sd.read_zarr(par["input"])
check_input(src)
counts_tab = src.tables["counts"]
# STPuppeteer names the index `cell_id`, which anndata refuses to write next to a `cell_id` column
cell_ids = pd.Index(counts_tab.obs_names.astype(str)).rename(None)
genes = pd.Index(counts_tab.var_names.astype(str)).rename(None)
print(f">> {len(cell_ids)} cells, {len(genes)} genes", flush=True)

print(">> Making the transcripts", flush=True)
points_df, points = make_transcripts(src.points["transcripts"], genes)

print(">> Making the table", flush=True)
table = make_table(src, points_df, cell_ids, genes)
attrs, numbers = simulation_attrs(counts_tab, points_df)
table.uns["simulation_config"] = dict(counts_tab.uns.get("simulation_config", {}))
table.uns["simulation"] = {**numbers, "settings_json": json.dumps(attrs["simulation_settings"])}

tables = {TABLE: table}
if "gene_params" in src.tables:
  tables["gene_params"] = src.tables["gene_params"]
extra = dict(attrs, micrometers_per_unit=1.0)
if par["input_protein"]:
  tables["protein"] = make_protein(cell_ids, table.obsm["spatial"])
  extra["protein_source_description"] = par["protein_source_description"] or "Not described."

sdata = sd.SpatialData(points={"transcripts": points}, shapes=make_shapes(src, cell_ids), tables=tables)
sdata.attrs = spatialdata_utils.dataset_attrs(par, make_sources(attrs, "spatial_domain" in table.obs), **extra)

spatialdata_utils.check_store(sdata, "The store is inconsistent:")
print(sdata, flush=True)
print(f">> Writing to '{par['output']}'", flush=True)
spatialdata_utils.write(sdata, Path(par["output"]))
print(">> Done", flush=True)

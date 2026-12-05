import json
import sys
import tarfile
import tempfile
import zipfile
from pathlib import Path, PurePosixPath
from typing import Any, NamedTuple

import dask
import numpy as np
import pandas as pd
from packaging.version import Version
from spatialdata_io import xenium
# the version that `xenium` takes to decide which images to read
from spatialdata_io.readers.xenium import _parse_version_of_xenium_analyzer

## VIASH START
par = {
  "input": "Xenium_V1_Human_Ovary_tiny_outs.zip",
  "input_annotations": "annotations.csv.gz",
  "cell_id_column": "cell_id",
  "cell_type_column": "final_CT",
  "cell_type_missing": ["Low quality"],
  "obs_columns": ["final_lineage"],
  "cell_type_source_description": "The authors labelled the cells.",
  "image_source_description": None,
  "transcripts_source_description": None,
  "nucleus_segmentation_source_description": None,
  "cell_segmentation_source_description": None,
  "transcript_assignment_source_description": None,
  "counts_source_description": None,
  "dataset_id": "tenx_xenium_ovary_tiny",
  "dataset_name": "Xenium human ovary (tiny)",
  "dataset_url": "https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/resources/xenium-example-data",
  "dataset_reference": None,
  "dataset_summary": "A small Xenium dataset.",
  "dataset_description": "A small Xenium dataset.",
  "organism": "Homo sapiens",
  "organism_ontology_term_id": "NCBITaxon:9606",
  "assay": "10x Xenium",
  "assay_ontology_term_id": "EFO:0022615",
  "tissue": "ovary",
  "tissue_ontology_term_id": "UBERON:0000992",
  "output": "raw.spatialdata.zarr",
}
meta = {
  "resources_dir": "src/utils",
}
## VIASH END

sys.path.append(meta["resources_dir"])
import spatialdata_utils
from spatial_ground_truth import SOURCES, TABLE, check, is_blank, is_label, present_items, source_attrs

# the images of a Xenium output, in order of preference; only one is kept
IMAGES = ["morphology_mip", "morphology_focus"]
GENE_EXPRESSION = "Gene Expression"
CELL_ID = "cell_id"
CELL_TYPE = "cell_type"
SPATIAL_DOMAIN = "spatial_domain"
# the values of the annotations that are missing, in any case and with or without spaces around them, as in
# `NOT_LABELS`: R writes a missing value as NA
MISSING = ["", "na"]
# the clusterings that analyses compute, which are not annotations
CLUSTERINGS = ["leiden", "louvain"]
SPECS = "experiment.xenium"
# the command of Xenium Ranger that replaces the outlines with ones from elsewhere, which people may have made
IMPORT_SEGMENTATION = "import-segmentation"

# the cell id of transcripts that are not assigned to a cell: "-1" before Xenium Onboard Analysis 1.3.0, whose cell ids
# are integers, "UNASSIGNED" from 1.3.0 on
UNASSIGNED = ["UNASSIGNED", "-1"]

# the files of a Xenium output that `spatialdata_io.xenium` 0.7.1 reads with the arguments below:
# the morphology images are files before Xenium Onboard Analysis 2.0.0, one file per channel in
# `morphology_focus/` from 2.0.0 on
READER_FILES = {
  SPECS, "cells.zarr.zip", "cells.parquet", "cell_feature_matrix.h5", "cell_boundaries.parquet",
  "nucleus_boundaries.parquet", "transcripts.parquet", "morphology_mip.ome.tif", "morphology_focus.ome.tif",
}
READER_DIRS = {"morphology_focus"}


class Member(NamedTuple):
  """A member of a zip or of a tar, and the object its archive knows it by."""

  name: str
  size: int
  is_dir: bool
  is_file: bool
  info: Any


def open_archive(path):
  """The zip or (compressed) tar at `path`, or None when it is neither."""
  if tarfile.is_tarfile(path):
    return tarfile.open(path)
  return zipfile.ZipFile(path) if zipfile.is_zipfile(path) else None


def list_members(archive):
  if isinstance(archive, tarfile.TarFile):
    return [Member(info.name, info.size, info.isdir(), info.isfile(), info) for info in archive.getmembers()]
  return [
    Member(info.filename, info.file_size, info.is_dir(), not info.is_dir(), info) for info in archive.infolist()
  ]


def check_members(members, directory):
  """Refuse an archive with members that would be extracted outside `directory`."""
  root = directory.resolve()
  for member in members:
    target = (root / member.name).resolve()
    if target != root and root not in target.parents:
      raise ValueError(f"Archive member '{member.name}' would be extracted outside the extraction directory")


def find_outs(names, where):
  """The one folder of the Xenium output, which has an experiment.xenium, given the `names` of the files in `where`."""
  folders = sorted({str(PurePosixPath(name).parent) for name in names if PurePosixPath(name).name == SPECS})
  if not folders:
    raise ValueError(f"'{where}' has no {SPECS}")
  if len(folders) > 1:
    raise ValueError(f"'{where}' has {len(folders)} folders with an {SPECS}, expected one: {', '.join(folders)}")
  return PurePosixPath(folders[0])


def read_by_reader(member, prefix):
  """Whether the reader reads `member` of an archive whose Xenium output is in the directory `prefix`."""
  parts = PurePosixPath(member.name).parts
  if member.is_dir or parts[: len(prefix)] != prefix:
    return False
  parts = parts[len(prefix):]
  # something named as one of the directories, but that isn't one, is a link
  return (len(parts) == 1 and parts[0] in READER_FILES | READER_DIRS) or (len(parts) == 2 and parts[0] in READER_DIRS)


def extract(archive, where, directory):
  """Extract the files of `archive` that the reader reads into `directory`, return the Xenium output directory."""
  members = list_members(archive)
  check_members(members, directory)
  prefix = find_outs([member.name for member in members if not member.is_dir], where).parts
  selected = [member for member in members if read_by_reader(member, prefix)]
  for member in selected:
    if not member.is_file:
      raise ValueError(f"Archive member '{member.name}' is not a regular file")
  total, size = [sum(member.size for member in some) for some in [members, selected]]
  print(
    f">> Extracting {len(selected)} of {len(members)} archive members "
    f"({size / 1e6:.1f} of {total / 1e6:.1f} MB) to '{directory}':",
    flush=True,
  )
  kwargs = {"filter": "data"} if isinstance(archive, tarfile.TarFile) else {}
  for member in selected:
    print(f"     {member.name}", flush=True)
    archive.extract(member.info, directory, **kwargs)
  return directory.joinpath(*prefix)


# the columns of the annotations file that hold labels: the cell types first
LABEL_COLUMNS = [par["cell_type_column"], *(par["obs_columns"] or [])]


def check_arguments():
  computed = [column for column in LABEL_COLUMNS if column in CLUSTERINGS]
  if computed:
    raise ValueError(
      f"--cell_type_column or --obs_columns names {', '.join(computed)}: computed clusterings are not kept"
    )
  if SPATIAL_DOMAIN in (par["obs_columns"] or []):
    raise ValueError(f"--obs_columns names {SPATIAL_DOMAIN}, which this loader does not store")
  for item in SOURCES:
    key = source_attrs(item)[1]
    if par.get(key) is not None and is_blank(par[key]):
      raise ValueError(f"--{key} is blank")


def read_annotations(path):
  """The annotations by cell id, as text; empty values and NA are missing."""
  with open(path, "rb") as f:
    compression = "gzip" if f.read(2) == b"\x1f\x8b" else None
  annotations = pd.read_csv(path, dtype=str, keep_default_na=False, compression=compression)
  annotations = annotations.mask(annotations.apply(lambda column: column.str.strip().str.lower().isin(MISSING)))
  cell_id = par["cell_id_column"]
  absent = [column for column in [cell_id, *LABEL_COLUMNS] if column not in annotations]
  if absent:
    raise ValueError(f"The annotations file has no column {absent}; it has {list(annotations.columns)}")
  n_missing = annotations[cell_id].isna().sum()
  if n_missing > 0:
    raise ValueError(f"The annotations file has {spatialdata_utils.count(n_missing, 'row')} without a '{cell_id}'")
  duplicated = annotations.loc[annotations[cell_id].duplicated(), cell_id].unique()
  if len(duplicated) > 0:
    raise ValueError(
      f"The annotations file has {spatialdata_utils.count(len(duplicated), 'cell')} that "
      f"occurs more than once: {sorted(duplicated)[:5]}"
    )
  return annotations.set_index(cell_id, drop=False)


def add_annotations(table, annotations):
  """Copy the annotations to `obs`, missing for the cells that have none."""
  unknown = sorted(set(annotations.index) - set(table.obs_names))
  if unknown:
    raise ValueError(
      f"The annotations file has {spatialdata_utils.count(len(unknown), 'annotated cell')} not in the data: {unknown[:5]}"
    )
  obs_columns = par["obs_columns"] or []
  replaced = [column for column in obs_columns if column == CELL_TYPE or column in table.obs]
  if replaced:
    raise ValueError(f"--obs_columns {replaced} would replace columns the loader writes")

  joined = annotations.reindex(table.obs_names).astype(object)
  cell_types = joined[par["cell_type_column"]]
  cell_types = cell_types.mask(cell_types.isin(par["cell_type_missing"] or []))
  table.obs[CELL_TYPE] = pd.Categorical(cell_types)
  print(f">> Cell types: {table.obs[CELL_TYPE].value_counts(dropna=False).to_dict()}", flush=True)
  for column in obs_columns:
    table.obs[column] = pd.Categorical(joined[column])

  # the same rule as the ground truth checks
  n_labelled = cell_types.dropna().map(is_label).sum()
  print(
    f">> {len(annotations)} of {table.n_obs} cells have a row in the annotations file, "
    f"{n_labelled} of {table.n_obs} cells have a cell type",
    flush=True,
  )


def check_outlines(experiment):
  """Refuse outlines that were imported: the loader says that they are from the vendor."""
  command = (experiment.get("xenium_ranger") or {}).get("command_line") or ""
  if IMPORT_SEGMENTATION in command.split():
    raise ValueError(
      f"The cell or nucleus outlines were imported with 'xeniumranger {IMPORT_SEGMENTATION}', so they may not be from "
      "the vendor; this loader only takes outlines that the software of the vendor made"
    )


def vendor_description(experiment):
  """A sentence on where the items of the vendor come from, that is true for any Xenium output."""
  def software(name, version):
    return f"{name} {version.removeprefix('xenium-')}" if version else name

  sentence = f"Taken from the output of {software('Xenium Onboard Analysis', experiment.get('analysis_sw_version'))}"
  ranger = experiment.get("xenium_ranger")
  if ranger:
    sentence += f", later processed with {software('Xenium Ranger', ranger.get('version'))}"
  return f"{sentence}."


def make_sources(sdata, experiment):
  """The source of each item of `sdata`, and the description of that source: the cell types are from people, the
  rest from the vendor, described by the arguments or by the same sentence for all items."""
  sources = {}
  for item in present_items(spatialdata_utils.inventory(sdata)):
    if item != CELL_TYPE:
      description = par.get(source_attrs(item)[1])
      sources[item] = ("vendor", vendor_description(experiment) if description is None else description)
  sources[CELL_TYPE] = ("author", par[source_attrs(CELL_TYPE)[1]])
  return sources


def reads_mip(experiment):
  """Whether the reader reads `morphology_mip`, which `keep_one_image` prefers: only before version 2.0.0."""
  version = _parse_version_of_xenium_analyzer(experiment)
  return version is None or version < Version("2.0.0")


def keep_one_image(sdata):
  name = next((name for name in IMAGES if name in sdata.images), None)
  if name is None:
    raise ValueError(f"The Xenium output has none of the images {', '.join(IMAGES)}")
  image = sdata.images[name]
  for other in list(sdata.images):
    del sdata.images[other]
  sdata.images["image"] = image
  channels = image["scale0"]["image"].coords["c"].values.tolist()
  print(f">> Keeping '{name}' as 'image', with channels {channels}", flush=True)


def cell_ids_as_strings(sdata, table):
  """Xenium Onboard Analysis 1.0.x has integer cell ids, later versions strings: make them strings everywhere."""
  table.obs[CELL_ID] = table.obs[CELL_ID].astype(str)
  table.obs_names = table.obs[CELL_ID].to_numpy()
  for name in ["cell_boundaries", "nucleus_boundaries"]:
    if name not in sdata.shapes:
      continue
    shapes = sdata.shapes[name]
    if CELL_ID in shapes.columns:
      shapes[CELL_ID] = shapes[CELL_ID].astype(str)
    if shapes.index.name == CELL_ID:
      shapes.index = shapes.index.astype(str)


def gene_expression_only(table):
  counts = table.var["feature_types"].value_counts()
  print(f">> Features by type: {counts.to_dict()}", flush=True)
  return table[:, table.var["feature_types"] == GENE_EXPRESSION].copy()


def check_centroid_units(table, boundaries):
  """The cell centroids lie in the bounding box of their cell's polygon, in the intrinsic units of the polygons."""
  shared = table.obs_names.intersection(boundaries.index)
  if len(shared) == 0:
    raise ValueError("The cell ids of the table and of cell_boundaries do not overlap")
  bounds = boundaries.geometry.loc[shared].bounds.to_numpy()
  coords = table[shared].obsm["spatial"]
  tolerance = 1.0
  inside = (
    (coords[:, 0] >= bounds[:, 0] - tolerance) & (coords[:, 0] <= bounds[:, 2] + tolerance)
    & (coords[:, 1] >= bounds[:, 1] - tolerance) & (coords[:, 1] <= bounds[:, 3] + tolerance)
  )
  print(f">> {inside.mean():.2%} of {len(shared)} cell centroids lie in the bounding box of their polygon", flush=True)
  if inside.mean() < 0.99:
    raise ValueError("The cell centroids of the table are not in the units of cell_boundaries")


def make_table(sdata, experiment, annotations):
  table = sdata.tables[TABLE]
  attrs = table.uns["spatialdata_attrs"]
  print(f">> The reader links the table to '{attrs['region']}' by '{attrs['instance_key']}'", flush=True)
  cell_ids_as_strings(sdata, table)

  # only genes: control probes, codewords and blanks are kept in the transcripts
  table = gene_expression_only(table)

  # the counts in layers, the gene ids as the index
  counts = table.X
  if not np.array_equal(counts.data, np.round(counts.data)):
    raise ValueError("The cell feature matrix has non-integer counts")
  table.layers["counts"] = counts.astype(np.int32)
  table.X = None
  feature_id = table.var["gene_ids"].astype(str).to_numpy()
  table.var = pd.DataFrame({"feature_id": feature_id, "feature_name": table.var_names.astype(str)}, index=feature_id)

  # centroids are in micrometers, like the polygons: give them the polygons' transformation to global
  boundaries = sdata.shapes["cell_boundaries"]
  check_centroid_units(table, boundaries)
  table.obsm["spatial"] = spatialdata_utils.coords_to_global(boundaries, np.asarray(table.obsm["spatial"], dtype=float))

  spatialdata_utils.add_obs_constants(table, par)
  if experiment.get("analysis_sw_version"):
    table.uns["xenium_analysis_sw_version"] = experiment["analysis_sw_version"]

  # the reader links the table to the cell labels by their integer label when it knows them
  # (version 1.3.0 and later); without that mapping, the polygons are linked by cell id
  if attrs["region"] == "cell_labels" and attrs["instance_key"] == "cell_labels":
    region, instance_key = "cell_labels", "cell_labels"
  else:
    region, instance_key = "cell_boundaries", CELL_ID
  del table.uns["spatialdata_attrs"]
  print(f">> Linking the table to '{region}' by '{instance_key}'", flush=True)
  table = spatialdata_utils.annotate(table, region, instance_key=instance_key)

  # last, so that no column is replaced
  add_annotations(table, annotations)
  return table


def make_transcripts(points, table):
  """Spec types for the transcripts, and their cell ids as strings that join on the table's obs names, missing for
  transcripts that are not assigned to a cell."""
  types = {
    "x": "float64", "y": "float64", "z": "float64", "qv": "float64",
    "overlaps_nucleus": "bool", "transcript_id": "int64", CELL_ID: "string",
  }
  df = points.astype({key: value for key, value in types.items() if key in points.columns})

  # one pass over the transcripts
  max_id = points["transcript_id"].max() if "transcript_id" in points.columns else None
  max_id, counts = dask.compute(max_id, df[CELL_ID].value_counts(dropna=False))
  if max_id is not None and max_id > np.iinfo(np.int64).max:
    raise ValueError("transcript_id does not fit in a long")

  # the vendor marks transcripts that are not assigned to a cell, which become missing
  markers = [value for value in UNASSIGNED if value in counts.index]
  unknown = counts.index.dropna().difference(table.obs_names).difference(markers)
  if len(unknown) > 0:
    raise ValueError(
      f"Transcripts are assigned to {spatialdata_utils.count(len(unknown), 'cell')} not in the table: "
      f"{list(unknown[:5])}"
    )
  print(
    f">> Transcripts not assigned to a cell have cell_id {markers} ({counts[markers].sum()} transcripts), "
    f"which becomes missing; {counts[counts.index.isna()].sum()} were missing already",
    flush=True,
  )
  df[CELL_ID] = df[CELL_ID].mask(df[CELL_ID].isin(markers))

  first = [axis for axis in ["x", "y", "z"] if axis in df.columns] + ["feature_name", CELL_ID]
  return spatialdata_utils.replace_points(points, df[[*first, *sorted(set(df.columns) - set(first))]])


check_arguments()

# first, so that a mistake in the annotations file fails before the slow steps
print(f">> Reading the annotations in '{par['input_annotations']}'", flush=True)
annotations = read_annotations(par["input_annotations"])

# extract next to the output, on the same volume, and only what the reader reads
output = Path(par["output"]).resolve()
output.parent.mkdir(parents=True, exist_ok=True)
with tempfile.TemporaryDirectory(dir=output.parent, prefix=".xenium_") as temp_dir:
  source = Path(par["input"])
  if source.is_dir():
    xenium_dir = Path(find_outs([str(path) for path in source.rglob(SPECS)], source))
  else:
    archive = open_archive(source)
    if archive is None:
      raise ValueError(f"Expected a Xenium output zip, .tar.gz or directory with {SPECS}, got '{source}'")
    with archive:
      xenium_dir = extract(archive, source, Path(temp_dir))
  print(f">> Reading the Xenium output in '{xenium_dir}'", flush=True)

  with open(xenium_dir / SPECS) as f:
    experiment = json.load(f)
  print(f">> Xenium analysis software version: {experiment.get('analysis_sw_version')}", flush=True)

  check_outlines(experiment)

  # only the image that is kept
  mip = reads_mip(experiment)
  sdata = xenium(
    xenium_dir,
    cells_boundaries=True,
    nucleus_boundaries=True,
    cells_as_circles=False,
    cells_labels=True,
    nucleus_labels=True,
    transcripts=True,
    morphology_mip=mip,
    morphology_focus=not mip,
    aligned_images=False,
    gex_only=False,
  )
  print(sdata, flush=True)

  # one image, named as in the spec
  keep_one_image(sdata)

  print(">> Making the table", flush=True)
  sdata.tables[TABLE] = make_table(sdata, experiment, annotations)

  print(">> Making the transcripts", flush=True)
  sdata.points["transcripts"] = make_transcripts(sdata.points["transcripts"], sdata.tables[TABLE])

  # every element in global only
  spatialdata_utils.to_global(sdata)

  # global is in pixels of the image, the polygons and transcripts are scaled from micrometers to it
  micrometers_per_unit = experiment["pixel_size"]
  boundaries = sdata.shapes["cell_boundaries"]
  # where a step of one along x and along y ends up in global, from where the origin ends up
  origin, steps = [spatialdata_utils.coords_to_global(boundaries, coords) for coords in [np.zeros((1, 2)), np.eye(2)]]
  scale = steps - origin
  if not np.allclose(np.diag(scale), 1 / micrometers_per_unit):
    raise ValueError(f"cell_boundaries are not scaled by 1 / pixel_size ({micrometers_per_unit}) to global: {scale}")

  sdata.attrs = spatialdata_utils.dataset_attrs(
    par, make_sources(sdata, experiment), micrometers_per_unit=micrometers_per_unit
  )

  # transcripts of cells that are not in the table were refused by make_transcripts
  spatialdata_utils.raise_problems(check(spatialdata_utils.inventory(sdata)), "The store is inconsistent:")

  print(sdata, flush=True)
  print(f">> Writing to '{par['output']}'", flush=True)
  spatialdata_utils.write(sdata, output)

print(">> Done", flush=True)

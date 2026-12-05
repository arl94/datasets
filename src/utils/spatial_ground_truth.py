"""Ground-truth flags and consistency checks for spatial datasets.

Both work on an inventory: a plain dict listing what a SpatialData store contains (see
`spatialdata_utils.inventory`). This module only uses the standard library, so the flags can
also be computed from the metadata of a store without loading it.
"""

from typing import Callable, NamedTuple

# element names of `file_spatial_raw.yaml`
IMAGES = ("image", "he_image")
LABELS = ("cell_labels", "nucleus_labels")
POINTS = ("transcripts",)
SHAPES = ("cell_boundaries", "nucleus_boundaries", "cell_circles", "spots")
TABLE = "table"

# the elements a table of cells or of spots annotates
CELL_REGIONS = ("cell_labels", "cell_boundaries", "cell_circles")
SPOT_REGIONS = ("spots",)



# the kinds of ground truth, and what `check` says when a dataset has nothing of a kind
GROUND_TRUTH = {
  "cell types": "there are none",
  "a cell or nucleus segmentation": "there is none",
  "spatial domains": "there are none",
}


class Source(NamedTuple):
  """The source of one item of a dataset, stored as the attrs `source_attrs(item)`."""

  values: tuple[str, ...]  # what it can be
  what: str  # what it is the source of
  present: Callable[[dict], bool]  # whether the dataset with this inventory has the item
  ground_truth: str | None = None  # the kind of ground truth (a key of `GROUND_TRUTH`) it is, from `author`


# `author` is provided or verified by people: the authors, or the curators of a vendor. `vendor` is the output of an
# automated vendor pipeline or of the instrument. Only `author` cell types, segmentations and domains are ground truth.
AUTHOR = ("author",)
AUTHOR_OR_VENDOR = ("author", "vendor")

# every item of a dataset, in the order of the attrs in `file_spatial_raw.yaml`
SOURCES = {
  "image": Source(AUTHOR_OR_VENDOR, "images/image", lambda inventory: "image" in inventory["images"]),
  "he_image": Source(AUTHOR_OR_VENDOR, "images/he_image", lambda inventory: "he_image" in inventory["images"]),
  "transcripts": Source(
    AUTHOR_OR_VENDOR, "points/transcripts", lambda inventory: "transcripts" in inventory["points"]
  ),
  "nucleus_segmentation": Source(
    AUTHOR_OR_VENDOR,
    "nucleus segmentation (labels/nucleus_labels or shapes/nucleus_boundaries)",
    lambda inventory: "nucleus_labels" in inventory["labels"] or "nucleus_boundaries" in inventory["shapes"],
    "a cell or nucleus segmentation",
  ),
  "cell_segmentation": Source(
    AUTHOR_OR_VENDOR,
    "cell segmentation (labels/cell_labels or shapes/cell_boundaries)",
    lambda inventory: "cell_labels" in inventory["labels"] or "cell_boundaries" in inventory["shapes"],
    "a cell or nucleus segmentation",
  ),
  "transcript_assignment": Source(
    AUTHOR_OR_VENDOR,
    "transcripts assigned to cells (a cell_id column in points/transcripts)",
    lambda inventory: "cell_id" in inventory["points"].get("transcripts", []),
  ),
  "positions": Source(
    AUTHOR_OR_VENDOR,
    "positions (shapes/cell_circles or shapes/spots)",
    lambda inventory: "cell_circles" in inventory["shapes"] or "spots" in inventory["shapes"],
  ),
  "counts": Source(AUTHOR_OR_VENDOR, "counts in the table", lambda inventory: True),
  "cell_type": Source(
    AUTHOR,
    "cell_type annotations in the table",
    lambda inventory: inventory["table"]["n_cell_types"] > 0,
    "cell types",
  ),
  "spatial_domain": Source(
    AUTHOR,
    "spatial_domain annotations in the table",
    lambda inventory: inventory["table"]["n_spatial_domains"] > 0,
    "spatial domains",
  ),
}

COORDINATE_SYSTEM = "global"

# not a label, in any case; loaders map the other markers of their source to missing
NOT_LABELS = ("", "na", "nan", "unknown")


def is_label(value):
  """Whether `value` is a label: not null, blank, 'NA', 'nan' or 'unknown', in any case and with any spaces around."""
  return value is not None and str(value).strip().lower() not in NOT_LABELS


def count_annotations(values):
  """Number of distinct labels in `values`; pass the unique values of a large column."""
  return len({value for value in values if is_label(value)})


def source_attrs(item):
  """The two attrs that say where `item` comes from: its source, and who made it and how."""
  return f"{item}_source", f"{item}_source_description"


def present_items(inventory):
  """The items of `SOURCES` that a dataset has, whichever source they have."""
  return [item for item, source in SOURCES.items() if source.present(inventory)]


def is_blank(text):
  """Whether `text` has no visible characters; a zero-width space, for example, is not printable."""
  return not any(character.isprintable() and not character.isspace() for character in text)


def _region(inventory):
  regions = inventory["table"]["regions"]
  return regions[0] if len(regions) == 1 else None


def _observation_unit(region):
  if region in CELL_REGIONS:
    return "cell"
  if region in SPOT_REGIONS:
    return "spot"
  return None


def _source(inventory, item):
  return inventory["attrs"].get(source_attrs(item)[0])


def flags(inventory):
  """What a dataset contains, and which of its annotations are ground truth (those with source `author`)."""
  return _flags(inventory, present_items(inventory))


def _flags(inventory, present):
  author = {item: item in present and _source(inventory, item) == "author" for item in SOURCES}
  result = {
    "has_cell_types": author["cell_type"],
    "has_cell_type_ontology": author["cell_type"] and inventory["table"]["n_cell_type_ontology_terms"] > 0,
    "has_cell_segmentation": author["cell_segmentation"],
    "has_nucleus_segmentation": author["nucleus_segmentation"],
    "has_transcripts": "transcripts" in present,
    "has_transcript_assignment": author["transcript_assignment"],
    "has_spatial_domains": author["spatial_domain"],
    "has_he_image": "he_image" in present,
    "has_morphology_image": "image" in present,
    "observation_unit": _observation_unit(_region(inventory)),
  }
  # a cell and a nucleus segmentation are one kind
  n = len({source.ground_truth for item, source in SOURCES.items() if source.ground_truth and author[item]})
  # a dataset without ground truth has no level, `check` reports it
  result["ground_truth_level"] = "rich" if n >= 2 else "moderate" if n == 1 else None
  return result


def _missing_ground_truth(inventory, present, kind):
  """Why a dataset has no ground truth of `kind`: the sources of the items of that kind it has, or that it has none."""
  reasons = []
  for item in present:
    if SOURCES[item].ground_truth == kind:
      key, value = source_attrs(item)[0], _source(inventory, item)
      reasons.append(f"{key} is missing" if value is None else f"{key} is '{value}'")
  return f"{kind} ({', '.join(reasons) or GROUND_TRUTH[kind]})"


def _check_sources(inventory, present):
  """Problems with the attrs that say where the items of a dataset come from."""
  attrs = inventory["attrs"]
  messages = []
  for item, source in SOURCES.items():
    key, description_key = source_attrs(item)
    # an item has both attrs exactly when the dataset has the item
    if item not in present:
      messages += [
        f"attrs['{attr}'] is set, but the dataset has no {source.what}"
        for attr in [key, description_key] if attrs.get(attr) is not None
      ]
      continue
    messages += [
      f"attrs['{attr}'] is missing, but the dataset has {source.what}"
      for attr in [key, description_key] if attrs.get(attr) is None
    ]
    value, description = attrs.get(key), attrs.get(description_key)
    if value is not None and value not in source.values:
      messages.append(f"attrs['{key}'] is '{value}', expected {' or '.join(source.values)}")
    if description is not None and (not isinstance(description, str) or is_blank(description)):
      messages.append(f"attrs['{description_key}'] is {description!r}, expected one or two sentences")
  return messages


def check(inventory):
  """Problems with the sources, table and coordinate systems of a dataset, one message each."""
  present = present_items(inventory)
  table, flag = inventory["table"], _flags(inventory, present)
  messages = _check_sources(inventory, present)

  if flag["ground_truth_level"] is None:
    missing = [_missing_ground_truth(inventory, present, kind) for kind in GROUND_TRUTH]
    messages.append(
      "the dataset has no ground truth, at least one of these must be provided or verified by people "
      f"(source 'author'): {', '.join(missing)}"
    )

  regions = table["regions"]
  if len(regions) != 1:
    messages.append(f"the table annotates {len(regions)} regions ({', '.join(regions)}), expected exactly one")
  elif regions[0] not in [*inventory["labels"], *inventory["shapes"]]:
    messages.append(f"the table annotates '{regions[0]}', which does not exist as a labels or shapes element")
  if len(regions) == 1 and flag["observation_unit"] is None:
    messages.append(
      f"the table annotates '{regions[0]}', so the observation_unit is undefined; "
      f"expected one of {', '.join([*CELL_REGIONS, *SPOT_REGIONS])}"
    )

  elements = [*inventory["images"], *inventory["labels"], *inventory["points"], *inventory["shapes"]]
  for name in elements:
    systems = inventory["coordinate_systems"].get(name, [])
    if list(systems) != [COORDINATE_SYSTEM]:
      messages.append(
        f"element '{name}' has transformations to [{', '.join(systems)}], expected only '{COORDINATE_SYSTEM}'"
      )

  return messages

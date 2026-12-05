import re
from pathlib import Path

import yaml

from spatial_ground_truth import (
  CELL_REGIONS,
  COORDINATE_SYSTEM,
  IMAGES,
  LABELS,
  POINTS,
  SHAPES,
  SOURCES,
  SPOT_REGIONS,
  TABLE,
  present_items,
  source_attrs,
)

API = Path(__file__).resolve().parents[1] / "api"

CATEGORIES = ["attrs", "images", "labels", "points", "shapes", "tables", "coordinate_systems"]
TABLE_SLOTS = ["layers", "obs", "obsm", "obsp", "var", "varm", "varp", "uns"]
PROCESSED_SPECS = ["file_normalized.yaml", "file_hvg.yaml", "file_pca.yaml", "file_knn.yaml"]
SPATIAL_SPECS = ["file_spatial_raw.yaml", "file_spatial_dataset.yaml"]


def _read(name):
  with open(API / name) as f:
    return yaml.safe_load(f)


def _format(name):
  return _read(name)["info"]["format"]


def _by_name(items):
  return {item["name"]: item for item in items or []}


def _table(spec_format):
  return _by_name(spec_format["tables"])["table"]


def _assert_same(raw_item, dataset_item, where):
  assert dataset_item is not None, f"{where} is missing from the dataset spec"
  for key in ["type", "required"]:
    assert dataset_item.get(key) == raw_item.get(key), f"{where}.{key} differs"


def test_spatial_dataset_spec_extends_raw():
  raw = _format("file_spatial_raw.yaml")
  dataset = _format("file_spatial_dataset.yaml")

  for category in CATEGORIES:
    raw_items = _by_name(raw.get(category))
    dataset_items = _by_name(dataset.get(category))
    assert raw_items, f"raw spec has no {category}"
    for name, raw_item in raw_items.items():
      where = f"{category}.{name}"
      _assert_same(raw_item, dataset_items.get(name), where)
      raw_columns = _by_name(raw_item.get("columns"))
      dataset_columns = _by_name(dataset_items[name].get("columns"))
      for column, raw_column in raw_columns.items():
        _assert_same(raw_column, dataset_columns.get(column), f"{where}.columns.{column}")
      if category != "tables":
        continue
      for slot in TABLE_SLOTS:
        dataset_slot = _by_name(dataset_items[name].get(slot))
        for field, raw_field in _by_name(raw_item.get(slot)).items():
          _assert_same(raw_field, dataset_slot.get(field), f"{where}.{slot}.{field}")


def test_spatial_dataset_spec_adds_processed_slots():
  table = _table(_format("file_spatial_dataset.yaml"))

  expected = []
  for spec in PROCESSED_SPECS:
    spec_format = _format(spec)
    for slot in TABLE_SLOTS:
      expected += [(spec, slot, item) for item in spec_format.get(slot) or []]
  assert {(slot, item["name"]) for _, slot, item in expected} == {
    ("layers", "normalized"),
    ("obs", "size_factors"),
    ("var", "hvg"),
    ("var", "hvg_score"),
    ("obsm", "X_pca"),
    ("varm", "pca_loadings"),
    ("obsp", "knn_distances"),
    ("obsp", "knn_connectivities"),
    ("uns", "normalization_id"),
    ("uns", "pca_variance"),
    ("uns", "knn"),
  }

  for spec, slot, item in expected:
    field = _by_name(table.get(slot)).get(item["name"])
    assert field is not None, f"table.{slot}.{item['name']} (from {spec}) is missing"
    for key in ["type", "required", "description"]:
      assert field.get(key) == item.get(key), f"table.{slot}.{item['name']}.{key} differs from {spec}"


def test_spatial_specs_have_distinct_labels():
  raw_label = _read("file_spatial_raw.yaml")["label"]
  dataset_label = _read("file_spatial_dataset.yaml")["label"]
  assert raw_label != dataset_label

  spatial = {"file_spatial_raw.yaml", "file_spatial_dataset.yaml"}
  others = {path.name: _read(path.name)["label"] for path in API.glob("file_*.yaml") if path.name not in spatial}
  for label in [raw_label, dataset_label]:
    assert label not in others.values(), f"label {label!r} is also used by {others}"


def test_ground_truth_names_match_raw_spec():
  raw = _format("file_spatial_raw.yaml")
  names = {category: tuple(_by_name(raw[category])) for category in CATEGORIES}

  assert names["images"] == IMAGES
  assert names["labels"] == LABELS
  assert names["points"] == POINTS
  assert names["shapes"] == SHAPES
  assert names["tables"] == (TABLE,)
  assert names["coordinate_systems"] == (COORDINATE_SYSTEM,)
  sources = tuple(name for name in names["attrs"] if name.endswith(("_source", "_source_description")))
  assert sources == tuple(key for item in SOURCES for key in source_attrs(item))


def test_spatial_specs_name_the_values_of_each_source():
  for spec in SPATIAL_SPECS:
    attrs = _by_name(_format(spec)["attrs"])
    for item, source in SOURCES.items():
      description = attrs[f"{item}_source"]["description"]
      stated = [value for value in ["author", "vendor", "derived"] if f"`{value}`" in description]
      assert tuple(stated) == source.values, (spec, item)
      assert ("Always `author`" in description) is (source.values == ("author",)), (spec, item)


def test_spatial_specs_require_the_sources_of_what_every_dataset_has():
  empty = {
    "images": [], "labels": [], "points": {}, "shapes": [],
    "table": {"n_cell_types": 0, "n_cell_type_ontology_terms": 0, "n_spatial_domains": 0},
  }
  always = present_items(empty)
  assert always == ["counts"]
  for spec in SPATIAL_SPECS:
    attrs = _by_name(_format(spec)["attrs"])
    for item in SOURCES:
      for key in source_attrs(item):
        assert attrs[key]["type"] == "string", (spec, key)
        assert attrs[key]["required"] is (item in always), (spec, key)
        assert ("Only present when" in attrs[key]["description"]) is (item not in always), (spec, key)


def test_spatial_specs_say_what_counts_as_ground_truth():
  rules = []
  for spec in [*SPATIAL_SPECS, "comp_spatial_loader.yaml"]:
    content = _read(spec)
    description = content["description"] if spec in SPATIAL_SPECS else content["info"]["type_info"]["description"]
    paragraphs = [paragraph for paragraph in description.split("\n\n") if "ground truth" in paragraph]
    assert len(paragraphs) == 1, (spec, paragraphs)
    rules += paragraphs
  for rule in rules:
    assert "provided or verified by people" in rule and "`author`" in rule and "`vendor`" in rule, rule
    assert "the curators of a vendor" in rule and "the output of an automated vendor pipeline" in rule, rule
    assert "or of the instrument" in rule and "_source_description`" in rule, rule
    # what is measured has a source too, but is not ground truth
    assert "Only cell types, segmentations and spatial domains" in rule, rule
  assert rules[0].strip() == rules[1].strip()


def test_spatial_specs_name_the_elements_the_table_annotates():
  regions = {*CELL_REGIONS, *SPOT_REGIONS}
  elements = set(LABELS + SHAPES)
  assert regions <= elements
  for spec in SPATIAL_SPECS:
    for description in [_read(spec)["description"], _table(_format(spec))["description"]]:
      assert set(re.findall(r"`(\w+)`", description)) & elements == regions, spec

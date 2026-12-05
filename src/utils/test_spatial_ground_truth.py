import copy

import pytest

from spatial_ground_truth import (
  GROUND_TRUTH,
  SOURCES,
  check,
  count_annotations,
  flags,
  is_label,
  present_items,
  source_attrs,
)

DESCRIPTION = "Made by someone."
VENDOR_ITEMS = ["image", "transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment", "counts"]


def _attrs(**sources):
  """The attrs of a dataset with a source per item, each with the same description."""
  attrs = {"dataset_id": "x"}
  for item, source in sources.items():
    attrs |= {f"{item}_source": source, f"{item}_source_description": DESCRIPTION}
  return attrs


def _imaging():
  return {
    "attrs": _attrs(**dict.fromkeys(VENDOR_ITEMS, "vendor"), cell_type="author"),
    "images": ["image"],
    "labels": ["cell_labels", "nucleus_labels"],
    "points": {"transcripts": ["x", "y", "feature_name", "cell_id"]},
    "shapes": ["cell_boundaries"],
    "table": {
      "obs_columns": ["instance_id", "region", "cell_type", "cell_type_ontology_term_id"],
      "regions": ["cell_labels"],
      "n_cell_types": 3,
      "n_cell_type_ontology_terms": 3,
      "n_spatial_domains": 0,
      "n_obs": 400,
    },
    "coordinate_systems": {
      name: ["global"] for name in ["image", "cell_labels", "nucleus_labels", "transcripts", "cell_boundaries"]
    },
  }


def _spots():
  return {
    "attrs": _attrs(he_image="author", positions="vendor", counts="vendor", spatial_domain="author"),
    "images": ["he_image"],
    "labels": [],
    "points": {},
    "shapes": ["spots"],
    "table": {
      "obs_columns": ["instance_id", "region", "spatial_domain"],
      "regions": ["spots"],
      "n_cell_types": 0,
      "n_cell_type_ontology_terms": 0,
      "n_spatial_domains": 4,
      "n_obs": 400,
    },
    "coordinate_systems": {"he_image": ["global"], "spots": ["global"]},
  }


def _cells():
  return {
    "attrs": _attrs(positions="author", counts="author", cell_type="author"),
    "images": [],
    "labels": [],
    "points": {},
    "shapes": ["cell_circles"],
    "table": {
      "obs_columns": ["instance_id", "region", "cell_type", "cell_type_ontology_term_id"],
      "regions": ["cell_circles"],
      "n_cell_types": 3,
      "n_cell_type_ontology_terms": 3,
      "n_spatial_domains": 0,
      "n_obs": 500,
    },
    "coordinate_systems": {"cell_circles": ["global"]},
  }


def _unannotated():
  return _without(_with(_spots(), **{"table.n_spatial_domains": 0}), "spatial_domain")


def _vendor_only():
  return _without(_with(_imaging(), **{"table.n_cell_types": 0}), "cell_type")


def _with_domains(inventory):
  """`inventory` with author spatial domains, so that there is ground truth next to what a test changes."""
  return _with(inventory, attrs={**inventory["attrs"], **_attrs(spatial_domain="author")}, **{"table.n_spatial_domains": 4})


def _without(inventory, *items):
  """A copy of `inventory` without the two attrs of `items`."""
  keys = [key for item in items for key in source_attrs(item)]
  return _with(inventory, attrs={key: value for key, value in inventory["attrs"].items() if key not in keys})


def _with(inventory, **changes):
  """A copy of `inventory` with `changes` applied; keys with dots reach into nested dicts."""
  inventory = copy.deepcopy(inventory)
  for key, value in changes.items():
    *parents, last = key.split(".")
    target = inventory
    for parent in parents:
      target = target[parent]
    target[last] = value
  return inventory


def test_flags_returns_exactly_the_documented_keys():
  assert set(flags(_imaging())) == {
    "has_cell_types",
    "has_cell_type_ontology",
    "has_cell_segmentation",
    "has_nucleus_segmentation",
    "has_transcripts",
    "has_transcript_assignment",
    "has_spatial_domains",
    "has_he_image",
    "has_morphology_image",
    "observation_unit",
    "ground_truth_level",
  }


@pytest.mark.parametrize(("values", "expected"), [
  (["a", "b", "a", None], 2),
  (["neuron", "Neuron"], 2),
  (["unknown", "Unknown", "UNKNOWN", None], 0),
  ([None, float("nan")], 0),
  (["nan", "NaN", "NAN", " nan "], 0),
  (["NA", "na", " NA "], 0),
  (["", " ", "\t\n", " unknown "], 0),
  (["nan", "", "neuron", "unassigned", "Nanog+ cell", "NA cell"], 4),
  ([0, 1, 1], 2),
  ([], 0),
])
def test_count_annotations_skips_values_that_are_not_labels(values, expected):
  assert count_annotations(values) == expected


@pytest.mark.parametrize(("value", "expected"), [
  ("neuron", True),
  ("NA cell", True),
  ("Nanog+ cell", True),
  ("unassigned", True),
  (0, True),
  (None, False),
  (float("nan"), False),
  ("", False),
  (" \t", False),
  (" NA ", False),
  ("NaN", False),
  ("Unknown", False),
])
def test_is_label(value, expected):
  assert is_label(value) is expected


@pytest.mark.parametrize(("n_cell_types", "expected"), [(0, False), (1, True), (12, True)])
def test_has_cell_types(n_cell_types, expected):
  assert flags(_with(_cells(), **{"table.n_cell_types": n_cell_types}))["has_cell_types"] is expected


def test_has_cell_types_is_false_when_only_unknown():
  inventory = _with(_cells(), **{"table.n_cell_types": count_annotations(["unknown", None, "Unknown"])})
  assert "cell_type" in inventory["table"]["obs_columns"]
  assert flags(inventory)["has_cell_types"] is False


def test_has_cell_type_ontology():
  assert flags(_cells())["has_cell_type_ontology"] is True
  # without a real term (the column can be missing, or only hold missing, empty or unknown terms)
  assert flags(_with(_cells(), **{"table.n_cell_type_ontology_terms": 0}))["has_cell_type_ontology"] is False
  assert flags(_with(_cells(), **{"table.n_cell_type_ontology_terms": 1}))["has_cell_type_ontology"] is True
  assert flags(_with(_cells(), **{"table.n_cell_types": 0}))["has_cell_type_ontology"] is False


@pytest.mark.parametrize(("labels", "shapes", "expected"), [
  (["cell_labels"], [], True),
  ([], ["cell_boundaries"], True),
  (["nucleus_labels"], ["nucleus_boundaries", "cell_circles"], False),
])
def test_has_cell_segmentation(labels, shapes, expected):
  inventory = _with(_imaging(), labels=labels, shapes=shapes, **{"attrs.cell_segmentation_source": "author"})
  assert flags(inventory)["has_cell_segmentation"] is expected


@pytest.mark.parametrize(("labels", "shapes", "expected"), [
  (["nucleus_labels"], [], True),
  ([], ["nucleus_boundaries"], True),
  (["cell_labels"], ["cell_boundaries"], False),
])
def test_has_nucleus_segmentation(labels, shapes, expected):
  inventory = _with(_imaging(), labels=labels, shapes=shapes, **{"attrs.nucleus_segmentation_source": "author"})
  assert flags(inventory)["has_nucleus_segmentation"] is expected


def test_has_transcripts():
  assert flags(_imaging())["has_transcripts"] is True
  assert flags(_spots())["has_transcripts"] is False


def test_has_transcript_assignment():
  inventory = _with(_imaging(), **{"attrs.transcript_assignment_source": "author"})
  assert flags(inventory)["has_transcript_assignment"] is True
  unassigned = _with(inventory, points={"transcripts": ["x", "y", "feature_name"]})
  assert flags(unassigned)["has_transcript_assignment"] is False
  assert flags(_spots())["has_transcript_assignment"] is False


@pytest.mark.parametrize(("n_spatial_domains", "expected"), [(0, False), (5, True)])
def test_has_spatial_domains(n_spatial_domains, expected):
  inventory = _with(_spots(), **{"table.n_spatial_domains": n_spatial_domains})
  assert flags(inventory)["has_spatial_domains"] is expected


@pytest.mark.parametrize("source", ["vendor", "derived", None])
def test_flags_need_author_as_source(source):
  inventory = _with(
    _imaging(), attrs=_attrs(**dict.fromkeys(SOURCES, "author")), images=["image", "he_image"],
    shapes=["cell_boundaries", "cell_circles"], **{"table.n_spatial_domains": 4},
  )
  ground_truth = {
    "cell_type": {"has_cell_types", "has_cell_type_ontology"},
    "cell_segmentation": {"has_cell_segmentation"},
    "nucleus_segmentation": {"has_nucleus_segmentation"},
    "transcript_assignment": {"has_transcript_assignment"},
    "spatial_domain": {"has_spatial_domains"},
  }
  result = flags(inventory)
  for item in SOURCES:
    # the source of a measurement changes no flag
    names = ground_truth.get(item, set())
    changed = flags(_with(inventory, **{f"attrs.{item}_source": source}))
    assert {name for name in result if changed[name] != result[name]} == names, item
    for name in names:
      assert (result[name], changed[name]) == (True, False), name


def test_flags_of_the_content_do_not_depend_on_a_source():
  result = flags(_vendor_only())
  assert result["has_transcripts"] is True
  assert result["has_morphology_image"] is True
  assert result["observation_unit"] == "cell"
  assert flags(_unannotated())["has_he_image"] is True


def test_has_he_image():
  assert flags(_spots())["has_he_image"] is True
  assert flags(_imaging())["has_he_image"] is False


def test_has_morphology_image():
  assert flags(_imaging())["has_morphology_image"] is True
  assert flags(_spots())["has_morphology_image"] is False


@pytest.mark.parametrize(("regions", "expected"), [
  (["cell_labels"], "cell"),
  (["cell_boundaries"], "cell"),
  (["cell_circles"], "cell"),
  (["spots"], "spot"),
  (["nucleus_labels"], None),
  (["cell_labels", "spots"], None),
  ([], None),
])
def test_observation_unit(regions, expected):
  assert flags(_with(_imaging(), **{"table.regions": regions}))["observation_unit"] == expected


@pytest.mark.parametrize(("n_cell_types", "labels", "n_spatial_domains", "expected"), [
  (0, [], 0, None),
  (3, [], 0, "moderate"),
  (0, ["nucleus_labels"], 0, "moderate"),
  (0, [], 4, "moderate"),
  (3, ["cell_labels"], 0, "rich"),
  (3, ["cell_labels", "nucleus_labels"], 4, "rich"),
])
def test_ground_truth_level(n_cell_types, labels, n_spatial_domains, expected):
  inventory = _with(
    _spots(),
    attrs=_attrs(**dict.fromkeys(SOURCES, "author")),
    labels=labels,
    **{"table.n_cell_types": n_cell_types, "table.n_spatial_domains": n_spatial_domains},
  )
  assert flags(inventory)["ground_truth_level"] == expected


def test_ground_truth_level_counts_segmentation_once():
  inventory = _with(
    _unannotated(),
    attrs=_attrs(cell_segmentation="author", nucleus_segmentation="author"),
    labels=["cell_labels", "nucleus_labels"],
    shapes=["spots", "cell_boundaries"],
  )
  assert flags(inventory)["ground_truth_level"] == "moderate"


@pytest.mark.parametrize("item", ["cell_segmentation", "nucleus_segmentation"])
def test_ground_truth_level_counts_either_segmentation(item):
  assert flags(_with(_imaging(), **{f"attrs.{item}_source": "author"}))["ground_truth_level"] == "rich"
  assert flags(_with(_vendor_only(), **{f"attrs.{item}_source": "author"}))["ground_truth_level"] == "moderate"


def test_ground_truth_level_skips_vendor_items():
  assert flags(_imaging())["ground_truth_level"] == "moderate"
  assert flags(_vendor_only())["ground_truth_level"] is None


@pytest.mark.parametrize("item", ["image", "transcripts", "transcript_assignment", "counts"])
def test_ground_truth_level_does_not_count_measurements(item):
  inventory = _with(_vendor_only(), **{f"attrs.{item}_source": "author"})
  assert flags(inventory)["ground_truth_level"] is None
  _one_message(inventory, "no ground truth")


@pytest.mark.parametrize("inventory", [
  _imaging(),
  _spots(),
  _cells(),
  _with(_vendor_only(), **{"attrs.cell_segmentation_source": "author"}),
  _with(_vendor_only(), **{"attrs.nucleus_segmentation_source": "author"}),
], ids=["imaging", "spots", "cells", "author cell segmentation", "author nucleus segmentation"])
def test_check_consistent(inventory):
  assert check(inventory) == []


def _one_message(inventory, *names):
  messages = check(inventory)
  assert len(messages) == 1, messages
  for name in names:
    assert name in messages[0]
  return messages[0]


def test_check_no_annotations():
  assert check(_unannotated()) == [
    "the dataset has no ground truth, at least one of these must be provided or verified by people (source 'author'): "
    "cell types (there are none), a cell or nucleus segmentation (there is none), spatial domains (there are none)"
  ]


def test_check_vendor_only():
  assert check(_vendor_only()) == [
    "the dataset has no ground truth, at least one of these must be provided or verified by people (source 'author'): "
    "cell types (there are none), a cell or nucleus segmentation (nucleus_segmentation_source is 'vendor', "
    "cell_segmentation_source is 'vendor'), spatial domains (there are none)"
  ]


def test_check_vendor_only_with_one_segmentation():
  inventory = _without(_with(_vendor_only(), labels=["cell_labels"]), "nucleus_segmentation")
  inventory["coordinate_systems"].pop("nucleus_labels")
  _one_message(inventory, "a cell or nucleus segmentation (cell_segmentation_source is 'vendor'), spatial domains")


def test_items():
  assert list(SOURCES) == [
    "image", "he_image", "transcripts", "nucleus_segmentation", "cell_segmentation", "transcript_assignment",
    "positions", "counts", "cell_type", "spatial_domain",
  ]
  assert {item for item, source in SOURCES.items() if source.values == ("author",)} == {"cell_type", "spatial_domain"}
  assert {source.values for source in SOURCES.values()} == {("author",), ("author", "vendor")}
  assert source_attrs("he_image") == ("he_image_source", "he_image_source_description")


def test_items_by_kind_of_ground_truth():
  kinds = {item: source.ground_truth for item, source in SOURCES.items() if source.ground_truth is not None}
  assert kinds == {
    "nucleus_segmentation": "a cell or nucleus segmentation",
    "cell_segmentation": "a cell or nucleus segmentation",
    "cell_type": "cell types",
    "spatial_domain": "spatial domains",
  }
  assert list(GROUND_TRUTH) == ["cell types", "a cell or nucleus segmentation", "spatial domains"]


EMPTY = {
  "images": [], "labels": [], "points": {}, "shapes": [],
  "table": {"n_cell_types": 0, "n_cell_type_ontology_terms": 0, "n_spatial_domains": 0},
}


@pytest.mark.parametrize(("changes", "expected"), [
  ({}, set()),
  ({"images": ["image"]}, {"image"}),
  ({"images": ["he_image"]}, {"he_image"}),
  ({"points": {"transcripts": ["x", "y"]}}, {"transcripts"}),
  ({"points": {"transcripts": ["x", "y", "cell_id"]}}, {"transcripts", "transcript_assignment"}),
  ({"points": {"other": ["cell_id"]}}, set()),
  ({"labels": ["nucleus_labels"]}, {"nucleus_segmentation"}),
  ({"shapes": ["nucleus_boundaries"]}, {"nucleus_segmentation"}),
  ({"labels": ["cell_labels"]}, {"cell_segmentation"}),
  ({"shapes": ["cell_boundaries"]}, {"cell_segmentation"}),
  ({"shapes": ["cell_circles"]}, {"positions"}),
  ({"shapes": ["spots"]}, {"positions"}),
  ({"table.n_cell_types": 2}, {"cell_type"}),
  ({"table.n_spatial_domains": 2}, {"spatial_domain"}),
])
def test_present_items(changes, expected):
  # every dataset has counts
  assert set(present_items(_with(EMPTY, **changes))) == {"counts", *expected}


@pytest.mark.parametrize(("item", "value", "expected"), [
  *[(item, value, "author") for item in ["cell_type", "spatial_domain"] for value in ["vendor", "derived", ""]],
  *[(item, value, "author or vendor") for item in VENDOR_ITEMS for value in ["derived", "openproblems", "Vendor", ""]],
])
def test_check_source_values(item, value, expected):
  # author cell types and spatial domains, so that there is ground truth next to the changed source
  message = _one_message(_with(_with_domains(_imaging()), **{f"attrs.{item}_source": value}))
  assert message == f"attrs['{item}_source'] is '{value}', expected {expected}"


@pytest.mark.parametrize(("item", "value"), [("he_image", "derived"), ("positions", "derived")])
def test_check_source_values_of_spots(item, value):
  message = _one_message(_with(_spots(), **{f"attrs.{item}_source": value}))
  assert message == f"attrs['{item}_source'] is '{value}', expected author or vendor"


def _has(inventory, item):
  return item in present_items(inventory)


@pytest.mark.parametrize("item", SOURCES)
def test_check_content_without_source(item):
  make = next(make for make in [_imaging, _spots, _cells] if _has(make(), item))
  inventory = _with_domains(make()) if item == "cell_type" else make()
  if item == "spatial_domain":
    inventory = _with(inventory, attrs={**inventory["attrs"], **_attrs(cell_type="author")}, **{"table.n_cell_types": 3})
  for key in source_attrs(item):
    for attrs in [{k: v for k, v in inventory["attrs"].items() if k != key}, {**inventory["attrs"], key: None}]:
      message = _one_message(_with(inventory, attrs=attrs), f"attrs['{key}'] is missing, but the dataset has ")
      assert message.endswith(SOURCES[item].what)
  messages = check(_without(inventory, item))
  assert [message.split(" ")[0] for message in messages] == [f"attrs['{key}']" for key in source_attrs(item)]


@pytest.mark.parametrize("item", [item for item in SOURCES if item != "counts"])
def test_check_source_without_content(item):
  make = next(make for make in [_imaging, _spots] if not _has(make(), item))
  inventory = make()
  source, description = source_attrs(item)
  for attrs, keys in [
    ({source: "author"}, [source]),
    ({description: DESCRIPTION}, [description]),
    ({description: " "}, [description]),
    (_attrs(**{item: "author"}), [source, description]),
  ]:
    messages = check(_with(inventory, attrs={**inventory["attrs"], **attrs}))
    assert messages == [f"attrs['{key}'] is set, but the dataset has no {SOURCES[item].what}" for key in keys]


@pytest.mark.parametrize("value", ["", " ", "\t\n", "\u200b", " \u200b\ufeff\n", 3, ["Made by someone."]])
@pytest.mark.parametrize("item", SOURCES)
def test_check_description_is_text(item, value):
  make = next(make for make in [_imaging, _spots, _cells] if _has(make(), item))
  key = f"{item}_source_description"
  message = _one_message(_with(make(), **{f"attrs.{key}": value}))
  assert message == f"attrs['{key}'] is {value!r}, expected one or two sentences"


@pytest.mark.parametrize("value", ["Made by someone.", "x", "Made\u200bby someone", "5 µm", "作者"])
def test_check_description_with_printable_characters(value):
  assert check(_with(_cells(), **{"attrs.counts_source_description": value})) == []


def test_check_annotations_without_a_source_are_not_ground_truth():
  messages = check(_with(_cells(), attrs=_attrs(positions="author", counts="author")))
  assert len(messages) == 3, messages
  assert "attrs['cell_type_source'] is missing" in messages[0]
  assert "attrs['cell_type_source_description'] is missing" in messages[1]
  assert "cell types (cell_type_source is missing)" in messages[2]


def test_check_each_segmentation_has_its_own_source():
  message = "attrs['nucleus_segmentation_source'] is missing"
  _one_message(_with(_imaging(), **{"attrs.nucleus_segmentation_source": None}), message)
  message = "attrs['cell_segmentation_source'] is missing"
  _one_message(_with(_imaging(), **{"attrs.cell_segmentation_source": None}), message)
  # the attr that the two replace says nothing about either
  attrs = {**_without(_imaging(), "cell_segmentation", "nucleus_segmentation")["attrs"], "segmentation_source": "vendor"}
  assert len(check(_with(_imaging(), attrs=attrs))) == 4


def test_check_table_annotates_one_region():
  messages = check(_with(_imaging(), **{"table.regions": ["cell_labels", "cell_boundaries"]}))
  assert any("cell_labels" in message and "cell_boundaries" in message for message in messages)


def test_check_region_exists():
  messages = check(_with(_cells(), **{"table.regions": ["cell_boundaries"]}))
  assert any("cell_boundaries" in message and "does not exist" in message for message in messages)


def test_check_observation_unit():
  inventory = _with(_imaging(), **{"table.regions": ["nucleus_labels"]})
  _one_message(inventory, "nucleus_labels", "observation_unit")


def test_check_coordinate_systems():
  _one_message(_with(_imaging(), **{"coordinate_systems.transcripts": ["global", "aligned"]}), "transcripts", "aligned")
  _one_message(_with(_imaging(), **{"coordinate_systems.image": ["pixels"]}), "image", "global")
  missing = _with(_imaging())
  del missing["coordinate_systems"]["cell_boundaries"]
  _one_message(missing, "cell_boundaries", "global")

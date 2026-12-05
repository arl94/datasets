"""Shared steps of the test resource scripts in this directory.

The scripts describe the datasets and how they are processed; the mechanics of
running the workflows and storing the results in LaminDB live here.
"""

import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import lamindb as ln

INSTANCE = "openproblems-bio/openproblems-staging"
PROJECT = "openproblems-bio/datasets"
REPO_URL = "https://github.com/openproblems-bio/datasets"


def git(*args):
  return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout.strip()


REPO_ROOT = Path(git("rev-parse", "--show-toplevel"))

sys.path.insert(0, str(REPO_ROOT / "scripts/lamin"))
import annotate_artifacts  # noqa: E402


def check_instance():
  """Make sure the .lamin dev-dir in the repo root selected the right instance."""
  instance = ln.setup.settings.instance.slug
  if instance != INSTANCE:
    raise RuntimeError(f"Connected to '{instance}' instead of '{INSTANCE}'")


def link_to_github(script):
  """Point the transform of the current run to the script on GitHub.

  Only done when the script is committed and pushed, so the link shows the code that ran.
  """
  commit = git("rev-parse", "HEAD")
  if git("status", "--porcelain", "--", str(REPO_ROOT / script)) or not git("branch", "-r", "--contains", commit):
    print(f"Not linking to GitHub: {script} has uncommitted or unpushed changes")
    return
  transform = ln.context.transform
  transform.reference = f"{REPO_URL}/blob/{commit}/{script}"
  transform.reference_type = "url"
  transform.save()


def fetch_private(key, instance="openproblems-bio/private"):
  """Download an artifact from a private instance, return its local path.

  Tracking it as a run input would copy its record into this public instance, so its
  `lamin://` URI is recorded in the parameters of the run instead.
  """
  artifact = ln.Artifact.connect(instance).get(key=key)
  path = artifact.cache(is_run_input=False)
  run = ln.context.run
  if run is not None:
    params = run.params or {}
    inputs = {**params.get("private_inputs", {}), key: f"lamin://{instance}/artifact/{artifact.uid}"}
    run.params = {**params, "private_inputs": inputs}
    run.save()
  return path


def run_workflow(workflow, params, highmem=None, lowmem=None, output_dir=None):
  """Run a workflow of this repository, return the directory with its outputs.

  `highmem` and `lowmem` override the memory of processes with that label (e.g. "64.GB"),
  for workflows that load large source files. Pass the `output_dir` of a previous
  run to publish into the same directory.
  """
  output_dir = Path(output_dir or tempfile.mkdtemp())

  # record the parameters on the run, e.g. which source release and query a dataset came from
  run = ln.context.run
  if run is not None:
    run.params = {**(run.params or {}), workflow: params}
    run.save()

  params_file = output_dir / f"params_{workflow.replace('/', '_')}.json"
  params_file.write_text(json.dumps({**params, "publish_dir": str(output_dir)}))
  configs = ["-c", "common/nextflow_helpers/labels_ci.config"]
  memory = {label: value for label, value in [("highmem", highmem), ("lowmem", lowmem)] if value is not None}
  if memory:
    memory_config = output_dir / "memory.config"
    lines = [f"  withLabel: {label} {{ memory = {value} }}\n" for label, value in memory.items()]
    memory_config.write_text(f"process {{\n{''.join(lines)}}}\n")
    configs += ["-c", str(memory_config)]
  subprocess.run(
    [
      "nextflow", "run", ".",
      "-main-script", f"target/nextflow/workflows/{workflow}/main.nf",
      "-profile", "docker",
      *configs,
      "-params-file", str(params_file),
    ],
    cwd=REPO_ROOT,
    env={**os.environ, "NXF_SYNTAX_PARSER": "v1"},
    check=True,
  )
  return output_dir


def save_collection(output_dir, files, key, description, modality=None, annotate=True):
  """Store each file as an artifact under `key` and group them in a collection with that key.

  Earlier versions keep their files, so a pinned version of the collection stays downloadable.
  Datasets are annotated with everything the website shows about them (see
  `scripts/lamin/annotate_artifacts.py`), unless `annotate` is false, for datasets that don't
  follow a file format in `src/api` the script can read.
  """
  artifacts = []
  for file in files:
    artifact = ln.Artifact(
      output_dir / file,
      key=f"{key}/{file}",
      description=f"{description}: {file}",
      overwrite_versions=False,
    ).save()
    spec = annotate_artifacts.spec_for(artifact) if annotate else None
    if spec is not None:
      annotate_artifacts.annotate_artifact(artifact, spec, modality=modality)
    artifacts.append(artifact)
  collection = ln.Collection(artifacts, key=key, description=description).save()
  print(f"lamin://{INSTANCE}/collection/{collection.uid}")
  return collection

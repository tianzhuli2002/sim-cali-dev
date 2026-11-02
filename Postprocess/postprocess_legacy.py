"""Explicit reader for historical job-oriented YAML; never called by production."""

from pathlib import Path
import yaml
from postprocess_context import _UniqueKeyLoader, _context_from_data


def load_context(path, *, required_job=None, required_topology=None):
    path = Path(path).expanduser().resolve()
    with path.open() as f:
        data = yaml.load(f, Loader=_UniqueKeyLoader)
    jobs = data.pop("jobs", None)
    if jobs is None:
        return _context_from_data(
            path, data, required_job=required_job, required_topology=required_topology
        )
    data["samples"] = jobs.pop("merge", {})
    data["projections"] = jobs.pop("split", {})
    data["diagnostics"] = jobs
    return _context_from_data(
        path, data, required_job=required_job, required_topology=required_topology
    )

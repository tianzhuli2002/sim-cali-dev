"""First-order model-span diagnostic for alternative-generator closure.

The response matrix is built from the already resolved Fit model when the
caller supplies nominal sample yields.  Normalisation-factor attachment rules
therefore remain owned by config generation; this module only performs the
small weighted least-squares calculation needed to test whether a generator
shift lies in those parameter directions.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from fnmatch import fnmatch
import math

import numpy as np


@dataclass(frozen=True)
class ModelSpanResult:
    delta_norm: float
    in_span_norm: float
    residual_norm: float
    residual_fraction: float
    rank: int
    condition_number: float
    singular_values: tuple[float, ...]
    parameter_coefficients: dict[str, float]

    def as_dict(self) -> dict:
        return asdict(self)


def assess_model_span(
    delta,
    response,
    variance=None,
    parameter_names=None,
) -> ModelSpanResult:
    """Fit ``delta`` to the columns of ``response`` with statistical weights."""
    delta = np.asarray(delta, dtype=float)
    response = np.asarray(response, dtype=float)
    if delta.ndim != 1 or response.ndim != 2 or response.shape[0] != delta.size:
        raise ValueError(
            f"Expected delta=(regions,), response=(regions, parameters); "
            f"got {delta.shape}, {response.shape}"
        )
    if response.shape[1] == 0:
        raise ValueError("Model-span response must contain at least one parameter direction")
    if not np.all(np.isfinite(delta)) or not np.all(np.isfinite(response)):
        raise ValueError("Model-span inputs must be finite")
    if variance is None:
        variance = np.ones(delta.size, dtype=float)
    variance = np.asarray(variance, dtype=float)
    if variance.shape != delta.shape or not np.all(np.isfinite(variance)) or np.any(variance <= 0.0):
        raise ValueError("Model-span variances must be finite and strictly positive per region")

    weights = 1.0 / np.sqrt(variance)
    weighted_response = response * weights[:, None]
    weighted_delta = delta * weights
    coefficients, _, rank, singular_values = np.linalg.lstsq(
        weighted_response, weighted_delta, rcond=None
    )
    model_delta = response @ coefficients
    residual = delta - model_delta
    delta_norm = float(np.linalg.norm(weighted_delta))
    in_span_norm = float(np.linalg.norm(model_delta * weights))
    residual_norm = float(np.linalg.norm(residual * weights))
    residual_fraction = residual_norm / delta_norm if delta_norm > 0.0 else 0.0
    # ``lstsq`` can return a tiny non-zero last singular value for an exactly
    # dependent response column.  Treat a rank-deficient matrix as singular
    # rather than reporting a misleading, finite condition number.
    full_rank = min(weighted_response.shape)
    condition_number = (
        float(singular_values[0] / singular_values[-1])
        if singular_values.size and singular_values[-1] > 0.0 and rank == full_rank
        else math.inf
    )
    if parameter_names is None:
        parameter_names = tuple(f"p{index}" for index in range(response.shape[1]))
    parameter_names = tuple(str(name) for name in parameter_names)
    if len(parameter_names) != response.shape[1] or len(set(parameter_names)) != len(parameter_names):
        raise ValueError("Model-span parameter names must match columns and be unique")
    return ModelSpanResult(
        delta_norm=delta_norm,
        in_span_norm=in_span_norm,
        residual_norm=residual_norm,
        residual_fraction=residual_fraction,
        rank=int(rank),
        condition_number=condition_number,
        singular_values=tuple(float(value) for value in singular_values),
        parameter_coefficients={name: float(value) for name, value in zip(parameter_names, coefficients)},
    )


def _csv_values(value) -> tuple[str, ...]:
    if isinstance(value, (tuple, list)):
        values = value
    else:
        values = str(value or "").split(",")
    return tuple(str(item).strip() for item in values if str(item).strip())


def resolved_direct_response(model, nominal_yields, parameter_names=None):
    """Build ``(regions, parameters, A)`` from a resolved direct-NF model.

    ``nominal_yields`` is keyed by ``(region_name, sample_name)`` and must be
    supplied by the caller from the exact nominal ROOT templates.  Expression
    NormFactors are rejected rather than approximated; pass an explicit
    response for such a model if those directions are part of the study.
    """
    if parameter_names is None:
        parameter_names = tuple(block["NormFactor"] for block in model.norm_factors)
    parameter_names = tuple(str(name) for name in parameter_names)
    blocks = {str(block["NormFactor"]): block for block in model.norm_factors}
    missing = [name for name in parameter_names if name not in blocks]
    if missing:
        raise KeyError(f"Resolved model has no requested NormFactor(s): {missing}")

    rows = tuple(sorted({str(region) for region, _ in nominal_yields}))
    if not rows:
        raise ValueError("Nominal model-span yields are empty")
    sample_regions = {}
    for sample in model.samples:
        sample_name = str(sample.get("Sample", ""))
        regions = _csv_values(sample.get("Regions", ""))
        if sample_name:
            sample_regions[sample_name] = regions

    matrix = np.zeros((len(rows), len(parameter_names)), dtype=float)
    row_index = {region: index for index, region in enumerate(rows)}
    for column, name in enumerate(parameter_names):
        block = blocks[name]
        if block.get("Expression"):
            raise ValueError(
                f"Cannot infer a first-order response for expression NormFactor {name!r}; "
                "supply that column explicitly"
            )
        for sample_pattern in _csv_values(block.get("Samples", "")):
            for sample_name, regions in sample_regions.items():
                if not fnmatch(sample_name, sample_pattern):
                    continue
                for region in regions:
                    key = (region, sample_name)
                    if key in nominal_yields:
                        matrix[row_index[region], column] += float(nominal_yields[key])
    if not np.all(np.isfinite(matrix)):
        raise ValueError("Resolved model response contains non-finite values")
    return rows, parameter_names, matrix


def assess_resolved_model_span(
    model,
    nominal_yields,
    alternative_yields,
    variance,
    parameter_names=None,
) -> ModelSpanResult:
    """Assess an alt-minus-nominal shift using the already resolved Fit model.

    The two yield maps are keyed by ``(region, sample)`` and should come from
    the exact nominal/alternative templates.  ``variance`` is a region-keyed
    Sumw2-like variance map; requiring it keeps signed-weight diagnostics from
    silently falling back to event counts or Poisson assumptions.
    """
    nominal_regions = {str(region) for region, _sample in nominal_yields}
    alternative_regions = {str(region) for region, _sample in alternative_yields}
    if nominal_regions != alternative_regions:
        raise ValueError(
            "Nominal and alternative model-span region inventories differ: "
            f"missing={sorted(nominal_regions - alternative_regions)}, "
            f"extra={sorted(alternative_regions - nominal_regions)}"
        )
    rows, names, response = resolved_direct_response(
        model, nominal_yields, parameter_names
    )
    nominal_totals = {
        region: sum(
            float(value) for (key_region, _sample), value in nominal_yields.items()
            if str(key_region) == region
        )
        for region in rows
    }
    alternative_totals = {
        region: sum(
            float(value) for (key_region, _sample), value in alternative_yields.items()
            if str(key_region) == region
        )
        for region in rows
    }
    if not all(
        math.isfinite(value)
        for value in (*nominal_totals.values(), *alternative_totals.values())
    ):
        raise ValueError("Nominal/alternative model-span yields must be finite")
    if isinstance(variance, dict):
        region_variance = np.asarray(
            [float(variance[region]) for region in rows], dtype=float
        )
    else:
        region_variance = variance
    delta = np.asarray(
        [alternative_totals[region] - nominal_totals[region] for region in rows],
        dtype=float,
    )
    return assess_model_span(
        delta, response, region_variance, parameter_names=names
    )

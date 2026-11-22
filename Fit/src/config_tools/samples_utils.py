from .fit_model import (
    classify_sample,
    join_with_run_tag,
    resolve_fit_model,
    sample_tokens,
    strip_run_tag,
)


def _join_with_run_tag(samples, is_run2):
    return join_with_run_tag(samples, is_run2)


def _fit_model(args):
    model = getattr(args, "fit_model", None)
    if model is None:
        model = resolve_fit_model(args)
        args.fit_model = model
    return model


def ttbar_prediction_samples(args):
    """Nominal ttbar SL prediction: nominal ttbar plus ttbar-region backgrounds."""
    return _join_with_run_tag(_fit_model(args).ttbar_sl.nominal_samples, args.isRun2)


def ttbar_data_samples(args):
    """Observed sample(s) for ttbar SL regions.

    In alt-MC mode this is the explicitly configured alternative ttbar
    source plus the nominal ttbar-region backgrounds. The prediction remains
    the explicitly configured nominal ttbar source plus backgrounds.
    """
    return _join_with_run_tag(_fit_model(args).ttbar_sl.observed_samples, args.isRun2)


def zll_prediction_samples(args):
    """Nominal Zll prediction: Sherpa Z+jets plus nominal Zll backgrounds."""
    return _join_with_run_tag(_fit_model(args).zll.nominal_samples, args.isRun2)


def zll_prediction_zjets_samples(args):
    """Return the explicitly configured nominal Z+jets source."""
    model = _fit_model(args)
    samples = (model.zll.nominal_source,) if model.zll.enabled else ()
    return _join_with_run_tag(samples, args.isRun2)


def zll_prediction_background_samples(args):
    """Return nominal Zll backgrounds, excluding the configured primary source."""
    model = _fit_model(args)
    samples = model.zll.nominal_samples[1:] if model.zll.enabled else ()
    return _join_with_run_tag(samples, args.isRun2)


def zll_data_samples(args):
    """Observed sample(s) for Zll regions.

    In alt-MC mode this is the explicitly configured alternative Z+jets
    source plus the nominal Zll backgrounds.
    """
    model = _fit_model(args)
    if model.zll.custom_observed:
        return ",".join(model.zll.observed_samples)
    return _join_with_run_tag(model.zll.observed_samples, args.isRun2)


def zll_truth_source_samples(
    args,
    tokens=None,
    *,
    alt=False,
    with_run_tag=True,
):
    """Return explicit Zll nominal or alternative sources for truth lookups.

    The primary Z+jets source always comes from ``[sample_sources]``.  Optional
    backgrounds are taken from the nominal model composition; no filename
    inference or fallback source is used.
    """
    model = _fit_model(args)
    if not model.zll.enabled:
        return []

    primary = (
        model.zll.alternative_source if alt else getattr(args, "sample_owners", {}).get("zll_yields", model.zll.nominal_source)
    )
    selected = [primary]

    pool = sample_tokens(
        ",".join(tokens) if tokens is not None else ",".join(model.zll.nominal_samples)
    )
    primary_sources = {
        model.zll.nominal_source,
        model.zll.alternative_source,
    }
    selected.extend(
        info.base
        for info in (classify_sample(token) for token in pool)
        if info.base not in primary_sources and info.role == "zll_background"
    )

    selected = list(dict.fromkeys(strip_run_tag(sample) for sample in selected if sample))
    if with_run_tag:
        return [
            sample
            for sample in join_with_run_tag(selected, getattr(args, "isRun2", False)).split(",")
            if sample
        ]
    return selected


def _as_list(samples_value):
    if not samples_value:
        return []
    if isinstance(samples_value, str):
        return [sample for sample in samples_value.split(",") if sample]
    return [sample for sample in samples_value if sample]


def _tagged_or_raw(samples, args, with_run_tag=True):
    if not with_run_tag:
        return [strip_run_tag(sample) for sample in samples if sample]
    return _as_list(join_with_run_tag(samples, getattr(args, "isRun2", False)))


def resolve_template_samples(args, regime: str, *, with_run_tag=True):
    """Return nominal template samples for a calibration regime."""
    model = _fit_model(args)
    if regime == "ttbar_sl":
        return _tagged_or_raw(model.ttbar_sl.nominal_samples, args, with_run_tag)
    if regime == "zll":
        return _tagged_or_raw(model.zll.nominal_samples, args, with_run_tag)
    raise ValueError(f"Unsupported sample regime '{regime}'")

def resolve_observed_samples(args, regime: str, *, with_run_tag=True):
    """Return observed samples, including real data or configured pseudo-data."""
    model = _fit_model(args)
    if regime == "ttbar_sl":
        return _tagged_or_raw(model.ttbar_sl.observed_samples, args, with_run_tag)
    if regime == "zll":
        if model.zll.custom_observed:
            return list(model.zll.observed_samples)
        return _tagged_or_raw(model.zll.observed_samples, args, with_run_tag)
    raise ValueError(f"Unsupported sample regime '{regime}'")


def _ttbar_yield_source_samples(args, source_kind: str, with_run_tag=True):
    model = _fit_model(args)
    if not model.ttbar_sl.enabled:
        return []
    if source_kind == "nominal":
        primary = model.ttbar_sl.nominal_source
    elif source_kind == "alt":
        primary = model.ttbar_sl.alternative_source
    else:
        raise ValueError("source_kind must be 'nominal' or 'alt'")

    backgrounds = [
        sample
        for sample in model.ttbar_sl.nominal_samples
        if classify_sample(sample).role == "ttbar_background"
    ]
    return _tagged_or_raw((primary, *backgrounds), args, with_run_tag)


def resolve_yield_source_samples(
    args,
    regime: str,
    *,
    source_kind="nominal",
    with_run_tag=True,
):
    """Return MC-only source samples for truth/yield calculations."""
    if regime == "ttbar_sl":
        return _ttbar_yield_source_samples(args, source_kind, with_run_tag)
    if regime == "zll":
        if source_kind not in {"nominal", "alt"}:
            raise ValueError("source_kind must be 'nominal' or 'alt'")
        return zll_truth_source_samples(
            args,
            alt=source_kind == "alt",
            with_run_tag=with_run_tag,
        )
    raise ValueError(f"Unsupported sample regime '{regime}'")

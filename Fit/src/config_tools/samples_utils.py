from .fit_model import (
    ZLL_ZJETS_MADGRAPH,
    ZLL_ZJETS_NOMINAL,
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

    In alt-MC mode this is Herwig ttbar plus the nominal ttbar-region
    backgrounds. The prediction remains nominal ttbar plus backgrounds.
    """
    return _join_with_run_tag(_fit_model(args).ttbar_sl.observed_samples, args.isRun2)


def zll_prediction_samples(args):
    """Nominal Zll prediction: Sherpa Z+jets plus nominal Zll backgrounds."""
    return _join_with_run_tag(_fit_model(args).zll.nominal_samples, args.isRun2)


def zll_prediction_zjets_samples(args):
    """Nominal Zll signal-like Z+jets prediction samples."""
    samples = (
        sample
        for sample in _fit_model(args).zll.nominal_samples
        if classify_sample(sample).role == "zll_zjets"
    )
    return _join_with_run_tag(samples, args.isRun2)


def zll_prediction_background_samples(args):
    """Nominal Zll non-Z+jets background prediction samples."""
    samples = (
        sample
        for sample in _fit_model(args).zll.nominal_samples
        if classify_sample(sample).role == "zll_background"
    )
    return _join_with_run_tag(samples, args.isRun2)


def zll_data_samples(args):
    """Observed sample(s) for Zll regions.

    In alt-MC mode this is MadGraph Z+jets plus the nominal Zll backgrounds.
    A configured zll_fake_data_file remains an explicit override for older toy
    workflows.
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
    zjets_only=False,
    include_fallback=True,
    with_run_tag=True,
):
    """Return canonical Zll MC sources used by truth/yield lookups.

    `alt=True` selects the MadGraph Z+jets closure source. Backgrounds remain
    nominal unless `zjets_only=True`.
    """
    raw_tokens = sample_tokens(",".join(tokens) if tokens is not None else getattr(args, "samples", ""))
    infos = [classify_sample(token) for token in raw_tokens]
    target_role = "zll_zjets_alt" if alt else "zll_zjets"
    fallback = ZLL_ZJETS_MADGRAPH if alt else ZLL_ZJETS_NOMINAL

    selected = [info.base for info in infos if info.role == target_role]
    if include_fallback and not selected:
        selected.append(fallback)

    if not zjets_only:
        selected.extend(
            info.base
            for info in infos
            if info.role == "zll_background" and info.generator == "nominal"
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
    if source_kind == "nominal":
        samples = model.ttbar_sl.nominal_samples
    elif source_kind == "alt":
        tokens = sample_tokens(getattr(args, "samples", ""))
        infos = [classify_sample(token) for token in tokens]
        selected = [info.base for info in infos if info.role == "ttbar_signal_alt"]
        if not selected and any(info.role == "ttbar_signal" for info in infos):
            selected.append("ttbar_nonallhad_herwig")
        selected.extend(info.base for info in infos if info.role == "ttbar_background")
        samples = tuple(dict.fromkeys(selected))
    else:
        raise ValueError("source_kind must be 'nominal' or 'alt'")

    return _tagged_or_raw(
        [sample for sample in samples if classify_sample(sample).role != "ttbar_data"],
        args,
        with_run_tag,
    )


def resolve_yield_source_samples(
    args,
    regime: str,
    *,
    source_kind="nominal",
    zjets_only=False,
    include_fallback=True,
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
            zjets_only=zjets_only,
            include_fallback=include_fallback,
            with_run_tag=with_run_tag,
        )
    raise ValueError(f"Unsupported sample regime '{regime}'")


def extract_MC_samples(samples, split, is_run2, isHerwig=False):
    """Compatibility wrapper for nominal ttbar SL prediction samples."""
    tokens = sample_tokens(samples)
    infos = [classify_sample(token) for token in tokens]

    if isHerwig or (
        any(info.role == "ttbar_signal_alt" for info in infos)
        and not any(info.role == "ttbar_signal" for info in infos)
    ):
        selected = [
            info.base
            for info in infos
            if info.role in {"ttbar_signal_alt", "ttbar_background"}
        ]
        return _join_with_run_tag(dict.fromkeys(selected), is_run2)

    class _Args:
        pass

    args = _Args()
    args.samples = samples
    args.split = split
    args.isRun2 = is_run2
    return ttbar_prediction_samples(args)

def extract_MC_Zll_samples(samples, split, is_run2, isAlt=False):
    """Extract nominal or MadGraph-closure Zll MC samples."""
    class _Args:
        pass

    args = _Args()
    args.samples = samples
    args.isRun2 = is_run2
    args.fitasimov = False
    args.zll_fake_data_file = None
    if isAlt:
        args.fit_mode = "alt_mc"
        args.alt_mc_source = "madgraph"
        return zll_data_samples(args)

    args.fit_mode = "nominal"
    args.alt_mc_source = "none"
    return zll_prediction_samples(args)

# def extract_data(samples, split, is_run2):
#     """extracts the data sample from the list of samples"""
#     samples = samples.split(",")
#     for sample in samples:
#         if "data" in sample:
#             if "2015" in sample:
#                 print(
#                     "WARNING: 2015 data has to be combined with 2016 data. Make sure you have done this."
#                 )
#             if is_run2:
#                 sample = f"{sample}_run2"
#             else:
#                 sample = f"{sample}_run3"
#             return sample
        
def extract_data(samples, split, is_run2):
    """extracts the non-Zll data sample from the list of samples"""
    for sample in sample_tokens(samples):
        info = classify_sample(sample)
        if info.role == "ttbar_data":
            if "2015" in info.base:
                print(
                    "WARNING: 2015 data has to be combined with 2016 data. Make sure you have done this."
                )
            return _join_with_run_tag((info.base,), is_run2)
    return ""


def extract_Zll_data(samples, split, is_run2):
    """extracts the Zll data sample from the list of samples"""
    for sample in sample_tokens(samples):
        info = classify_sample(sample)
        if info.role == "zll_data":
            return _join_with_run_tag((info.base,), is_run2)
    return ""

def check_samples(samples):
    """checks if the samples are valid"""
    samples = samples.split(",")

    # # 1. Check that the sample is one of the standard samples
    # valid_samples = ["Zll_Zmumu_1_jets_2023","data", "ttbar", "W_jets", "Z_jets", "single_top", "diboson"]
    # for sample in samples:
    #     if not any(s in sample for s in valid_samples):
    #         print(f"Sample {sample} is not valid")
    #         print(f"Valid samples are: {valid_samples}")
    #         exit(1)
    # # 2. Check that the sample years are valid
    # valid_years = ["2016", "2017", "2018", "2022", "2023", ""]
    # for sample in samples:
    #     if not any(year in sample for year in valid_years):
    #         print(f"Sample {sample} year is not valid")
    #         print(f"Valid years are: {valid_years}")
    #         exit(1)
    # # 3. Check that all samples are from the same year
    # for year in valid_years:
    #     all_from_this_year = all(year in sample for sample in samples)
    #     if all_from_this_year:
    #         break
    # if not all_from_this_year:
    #     print("All samples must be from the same year")
    #     exit(1)

"""Self-describing fit artefacts and complete deterministic model comparison."""

from dataclasses import asdict
import json
import os
from pathlib import Path
import shutil
import tempfile
from .fit_paths import resolve_trex_output_dir
from .resolved_settings import resolved_settings_payload


def write_model_artifact(settings, model, config_path):
    folder = resolve_trex_output_dir(settings)
    folder.mkdir(parents=True, exist_ok=True)
    physics = resolved_settings_payload(settings, config_path)
    # Full statistical blocks below already contain these large derived lists.
    for key in (
        "generated_norm_factors",
        "generated_norm_factor_records",
        "scale_factor_attachment_map",
        "antisf_definitions",
    ):
        physics.pop(key, None)
    physics["samples"]["ownership"] = dict(getattr(settings, "sample_owners", {}))
    explicit = getattr(settings, "zll_light_65_setting", None)
    physics["light_65"] = {
        "policy": settings.zll_light_65_policy,
        "override": asdict(explicit) if explicit else None,
        "constraint": "Gaussian on SF",
    }
    payload = {"physics": physics, "statistical_model": asdict(model)}
    destination = folder / "model.json"
    with tempfile.NamedTemporaryFile(
        mode="w", dir=folder, prefix=".model-", delete=False
    ) as f:
        temporary = Path(f.name)
        try:
            json.dump(payload, f, indent=2, sort_keys=True, allow_nan=False)
            f.write("\n")
        except BaseException:
            temporary.unlink(missing_ok=True)
            raise
    try:
        json.loads(temporary.read_text())
        os.replace(temporary, destination)
    finally:
        temporary.unlink(missing_ok=True)
    configs = Path(settings.config_dir)
    configs.mkdir(parents=True, exist_ok=True)
    source = Path(settings.settings_file).resolve()
    snapshot = configs / "settings.ini"
    if source != snapshot.resolve():
        shutil.copyfile(source, snapshot)
    from .physics_exports import write_physics_exports
    write_physics_exports(settings, model, config_path, folder)
    return destination

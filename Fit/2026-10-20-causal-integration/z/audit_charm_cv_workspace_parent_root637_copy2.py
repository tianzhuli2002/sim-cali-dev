#!/usr/bin/env python3
"""Check candidate charm parent yields in the actual TREx workspaces."""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import ROOT

HERE = Path(__file__).resolve().parent
CAMPAIGN = Path('/data/leet/FF/campaign_outputs/causal_integration_20_10/z_charm_cv_powheg_logit')
THEtas = (0.0, -1.0, -0.5, 0.5, 1.0)
WP_INTERVAL = {'100': '100_90', '90': '90_85', '85': '85_77', '77': '77_70', '70': '70_65'}
PT_BINS = ((20, 40), (40, 60), (60, 140), (140, 400))
OUT = HERE / 'results/ZLL_CHARM_POWHEG_LOGIT_WORKSPACE_PARENT_ROOT637_COPY2_AUDIT.csv'


def main():
    ROOT.RooMsgService.instance().setGlobalKillBelow(ROOT.RooFit.ERROR)
    if OUT.exists():
        raise FileExistsError(OUT)
    rows = []
    for generator in ('MadGraph', 'Powheg'):
        job = f'SIM_CAL_GN2v01_PCBT_HyPER_zll_causal_sherpa_{generator.lower()}_cvslall_hier3_sf65_start_1p0'
        path = CAMPAIGN / f'exact_{generator.lower()}_rate_linear_root637_copy2' / 'trex' / job / 'RooStats' / f'{job}_combined_{job}_model.root'
        f = ROOT.TFile.Open(str(path), 'READ')
        if not f or f.IsZombie():
            raise OSError(f'Cannot open workspace: {path}')
        try:
            w = f.Get('combined')
            alpha = w.var('alpha_Zll_CharmCV_PowhegLogit')
            if not w or not alpha:
                raise RuntimeError(f'Missing candidate workspace or nuisance in {path}')
            for variable in w.allVars():
                name = str(variable.GetName())
                if name.startswith('obs_x_') or name == alpha.GetName():
                    continue
                if not variable.isConstant():
                    variable.setConstant(True)
            functions = [obj for obj in w.allFunctions()
                         if obj.InheritsFrom('RooAbsReal') and alpha.GetName() in
                         [str(v.GetName()) for v in obj.getVariables()]]
            rates = [obj for obj in functions if obj.InheritsFrom('RooStats::HistFactory::FlexibleInterpVar')]
            shapes = [obj for obj in functions if obj.ClassName() == 'PiecewiseInterpolation']
            if len(rates) != 40 or len(shapes) != 40:
                raise RuntimeError(f'Expected 40 candidate rate and shape morphs, got {len(rates)}, {len(shapes)} in {generator}')
            saved_codes = {obj.GetName(): (obj, list(obj.interpolationCodes())) for obj in rates + shapes}
            code_summary = {tuple(codes) for _, codes in saved_codes.values()}
            if code_summary != {(0,), (4,)}:
                raise RuntimeError(f'Expected candidate rate code 0 and shape code 4 after serialization: {code_summary}')
            if any(list(obj.interpolationCodes()) != [0] for obj in rates) or any(list(obj.interpolationCodes()) != [4] for obj in shapes):
                raise RuntimeError('Candidate rate/shape interpolation code split is not preserved')
            nominal_by_parent = {}
            for variant, selected in (
                    ('clone_rate_code0_shape_code4', ()),):
                for obj in selected:
                    obj.setAllInterpCodes(0)
                nominal_by_parent = {}
                for theta in THEtas:
                    alpha.setVal(theta)
                    for wp, interval in WP_INTERVAL.items():
                        for low, high in PT_BINS:
                            total = 0.0
                            for child in ('C_low_t0p90', 'C_high_t0p90'):
                                region = f'Zll_SCORE_{interval}_{child}_{low}_{high}'
                                sample = f'Zll_c_jets_pass_pcbt{wp}_{low}_{high}_{child}'
                                base = f'{sample}_{region}'
                                sample_intensity = w.function(base + '_shapes')
                                normalization = w.function(base + '_scaleFactors')
                                observable = w.var(f'obs_x_{region}')
                                if not sample_intensity or not normalization or not observable:
                                    raise RuntimeError(f'Missing sample yield terms for {generator}/{region}/{sample}')
                                integral = sample_intensity.createIntegral(ROOT.RooArgSet(observable))
                                expected = float(integral.getVal()) * float(normalization.getVal())
                                if not math.isfinite(expected):
                                    raise RuntimeError(f'Non-finite expected yield at {generator}/{region}/theta={theta}')
                                total += expected
                            key = (wp, low, high)
                            if theta == 0:
                                nominal_by_parent[key] = total
                            nominal = nominal_by_parent.get(key)
                            if nominal is None or nominal == 0:
                                raise RuntimeError(f'Missing/zero nominal parent yield for {generator}/{key}')
                            rows.append({
                                'generator_stress': generator, 'interpolation_variant': variant,
                                'wp': wp, 'pt_low': low, 'pt_high': high,
                                'theta': theta,
                                'workspace_charm_parent_expected_yield': total,
                                'theta0_expected_yield': nominal,
                                'relative_to_theta0': total / nominal,
                                'parent_neutral': abs(total / nominal - 1.0) < 1e-6,
                                'fit_status_before_exact_fit': 'workspace built; no fit run',
                                'workspace': str(path),
                            })
                for obj, codes in saved_codes.values():
                    obj.setAllInterpCodes(int(codes[0]))
        finally:
            f.Close()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open('x', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f'wrote {OUT}: {len(rows)} rows')
    import pandas as pd
    df = pd.DataFrame(rows)
    summary = df.groupby(['generator_stress', 'interpolation_variant']).relative_to_theta0.agg(['min', 'max'])
    print(summary.to_string())
    worst = df[df.theta != 0].assign(deviation=lambda x: (x.relative_to_theta0 - 1).abs())
    worst = worst.loc[worst.groupby(['generator_stress', 'interpolation_variant']).deviation.idxmax()]
    print(worst[['generator_stress', 'interpolation_variant', 'wp', 'pt_low', 'pt_high', 'theta', 'relative_to_theta0']].to_string(index=False))


if __name__ == '__main__':
    main()

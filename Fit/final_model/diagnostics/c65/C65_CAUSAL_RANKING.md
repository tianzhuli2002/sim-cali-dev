# C65 causal hybrid-oracle ranking

The interventions modify only the 40 fitted C65 raw-GN2 regions; all K1 observations outside these bins and the entire likelihood stay fixed. `C65_NOMINAL_SLICE_CONTROL` provides the nominal pair-template anchor. Rate-only and shape-only rows separate the global component integral from its normalized distribution over the exact 120 fit bins. Leave-one-out trials restore one component to nominal starting from K1 alternative pseudo-data.

The common K1 direct truth is used to compare C65 central values and errors; a mixed oracle has no independent direct-efficiency SF truth vector. Reported bias changes are therefore a diagnostic ranking, not a new closure measurement.

## Ranked interventions

| Trial | Mode baseline | Component | Median |ΔSFc| from baseline | Median direct-bias change / K1 bias | C65 bins moving in expected bias direction | C65 bins closer to K1 fitted SFc from nominal control | Median error / K1 | C77 median bias | status / covQual |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `C65_CUMULATIVE_BL_LB` | nominal slice | `bl+lb` | 0.29254 | +59.11% | 4/4 | 4/4 | 0.962 | 0.03066 | 0 / 3 |
| `C65_LOO_LB` | K1 alternative | `lb` | 0.18989 | -37.25% | 4/4 | 4/4 | 0.906 | 0.02224 | 0 / 3 |
| `C65_FULL_LB` | nominal slice | `lb` | 0.17113 | +33.42% | 4/4 | 4/4 | 0.911 | 0.03673 | 0 / 3 |
| `C65_LOO_BL` | K1 alternative | `bl` | 0.15619 | -31.13% | 4/4 | 4/4 | 0.956 | 0.03647 | 0 / 3 |
| `C65_FULL_BL` | nominal slice | `bl` | 0.14416 | +28.93% | 4/4 | 4/4 | 0.86 | 0.02275 | 0 / 3 |
| `C65_CUMULATIVE_BL` | nominal slice | `bl` | 0.14416 | +28.93% | 4/4 | 4/4 | 0.86 | 0.02275 | 0 / 3 |
| `C65_SHAPE_LB` | nominal slice | `lb` | 0.1053 | +20.91% | 4/4 | 4/4 | 0.831 | 0.03423 | 0 / 3 |
| `C65_SHAPE_BL` | nominal slice | `bl` | 0.086707 | +17.55% | 3/4 | 3/4 | 0.82 | 0.03515 | 0 / 3 |
| `C65_RATE_BL` | nominal slice | `bl` | 0.041481 | +8.67% | 4/4 | 4/4 | 0.859 | 0.02228 | 0 / 3 |
| `C65_RATE_LB` | nominal slice | `lb` | 0.028461 | +6.08% | 4/4 | 4/4 | 0.904 | 0.03838 | 0 / 3 |
| `C65_NOMINAL_SLICE_CONTROL` | K1 alternative | `` | 0 | -79.48% | 4/4 | 0/4 | 0.823 | 0.03317 | 0 / 3 |

## P2 subset context

- `bl`: 40.300% signed contribution to the target residual norm squared in P2.
- `lb`: 28.349% signed contribution to the target residual norm squared in P2.

The nominal W-daughter match count is unavailable throughout the nominal C65 support. These oracles can identify whether the ordered fit-template categories move SFc and whether rate or shape dominates; they cannot split those categories into matched W daughters, top-b leakage, or additional heavy flavour.

Both full `bl` and `lb` oracles meet the material-effect threshold, and the `lb` shape-only oracle also passes. The ordered-template effect is multi-component; `NO_SINGLE_DOMINANT_COMPONENT` does not apply.

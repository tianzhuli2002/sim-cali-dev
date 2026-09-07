# W-veto and sample-naming audit

> **Historical audit:** this file records the implementation state before the
> 30 July 2026 Postprocess interface refactor. Current commands are
> `study-b-enhanced` and `build-b-enhanced-profiles`; final derived templates
> now live under `fitInputs`. The recorded physics definitions and validation
> results remain historical evidence rather than current command documentation.


## Active workflows

- ttbar single-lepton: `FastFramesConfig/TtbarSingleLeptonCalibration.yml` (Run 2 mc20a/d/e and Run 3 mc23a/d/e).
- Zll: `FastFramesConfig/ZllCalibration.yml` (Run 2 and Run 3). It contains both GN2v01 and GN2Flip regions, so no separate GN2Flip production is active.
- `TtbarSingleLeptonCalibrationFull.yml`, `ZllCalibration_run2.yml`, `ZllCalibration_part2.yml`, `ZllCalibrationFlip.yml` and `ZllGN2Flip.yml` have no active workflow caller. They are retained reference/generated material and are not merge inputs.
- Active merge and split inventory: `Postprocess/configs/postprocess.yml`; the Sherpa-only exact subset is `postprocess_ttbar_sherpa.yml`.

## FastFrames component inventory

Each row is one output ROOT basename before `.root`. Grouped DSIDs share exactly the same campaign, simulation type, weights, suffix selections and exclusions.

| Channel | Output | Campaign | DSIDs |
|---|---|---|---|
| ttbar | `data_2015` | `2015` | `0` |
| ttbar | `data_2016` | `2016` | `0` |
| ttbar | `data_2017` | `2017` | `0` |
| ttbar | `data_2018` | `2018` | `0` |
| ttbar | `data_2022` | `2022` | `0` |
| ttbar | `data_2023` | `2023` | `0` |
| ttbar | `data_2024` | `2024` | `0` |
| ttbar | `ttbar_nonallhad_2023` | `mc23d` | `601229,601230` |
| ttbar | `ttbar_nonallhad_2022` | `mc23a` | `601229,601230` |
| ttbar | `ttbar_nonallhad_2024` | `mc23e` | `601229,601230` |
| ttbar | `ttbar_nonallhad_2018` | `mc20e` | `410470` |
| ttbar | `ttbar_nonallhad_2017` | `mc20d` | `410470` |
| ttbar | `ttbar_nonallhad_2016` | `mc20a` | `410470` |
| ttbar | `ttbar_cb_validation_2023` | `mc23d` | `601412,601413` |
| ttbar | `ttbar_cb_validation_2022` | `mc23a` | `601412,601413` |
| ttbar | `ttbar_cb_validation_2024` | `mc23e` | `601412,601413` |
| ttbar | `ttbar_cb_validation_2018` | `mc20e` | `600642,600643` |
| ttbar | `ttbar_cb_validation_2017` | `mc20d` | `600642,600643` |
| ttbar | `ttbar_cb_validation_2016` | `mc20a` | `600642,600643` |
| ttbar | `ttbar_nonallhad_Herwig_2023` | `mc23d` | `601414,601415` |
| ttbar | `ttbar_nonallhad_Herwig_2022` | `mc23a` | `601414,601415` |
| ttbar | `ttbar_nonallhad_Herwig_2024` | `mc23e` | `601414,601415` |
| ttbar | `ttbar_nonallhad_Herwig_2018` | `mc20e` | `411233,411234` |
| ttbar | `ttbar_nonallhad_Herwig_2017` | `mc20d` | `411233,411234` |
| ttbar | `ttbar_nonallhad_Herwig_2016` | `mc20a` | `411233,411234` |
| ttbar | `ttbar_nonallhad_Sherpa_2022` | `mc23a` | `700809,700810` |
| ttbar | `ttbar_nonallhad_Sherpa_2023` | `mc23d` | `700809,700810` |
| ttbar | `ttbar_nonallhad_Sherpa_2024` | `mc23e` | `700809,700810` |
| ttbar | `ttbar_nonallhad_Sherpa_2016` | `mc20a` | `700661,700662` |
| ttbar | `ttbar_nonallhad_Sherpa_2017` | `mc20d` | `700661,700662` |
| ttbar | `ttbar_nonallhad_Sherpa_2018` | `mc20e` | `700661,700662` |
| ttbar | `single_top_2023` | `mc23d` | `601352,601355,601348,601349,601350,601351` |
| ttbar | `single_top_2022` | `mc23a` | `601352,601355,601348,601349,601350,601351` |
| ttbar | `single_top_2024` | `mc23e` | `601352,601355,601348,601349,601350,601351` |
| ttbar | `single_top_2018` | `mc20e` | `601352,601355,410644,410645,410658,410659` |
| ttbar | `single_top_2017` | `mc20d` | `601352,601355,410644,410645,410658,410659` |
| ttbar | `single_top_2016` | `mc20a` | `601352,601355,410644,410645,410658,410659` |
| ttbar | `W_jets_Sherpa_2016` | `mc20a` | `700338,700339,700340,700341,700342,700343,700344,700345,700346,700347,700348,700349` |
| ttbar | `W_jets_Sherpa_2017` | `mc20d` | `700338,700339,700340,700341,700342,700343,700344,700345,700346,700347,700348,700349` |
| ttbar | `W_jets_Sherpa_2018` | `mc20e` | `700338,700339,700340,700341,700342,700343,700344,700345,700346,700347,700348,700349` |
| ttbar | `W_jets_Sherpa_2022` | `mc23a` | `700777,700778,700779,700780,700781,700782,700783,700784,700785` |
| ttbar | `W_jets_Sherpa_2023` | `mc23d` | `700777,700778,700779,700780,700781,700782,700783,700784,700785` |
| ttbar | `W_jets_Sherpa_2024` | `mc23e` | `700777,700778,700779,700780,700781,700782,700783,700784,700785` |
| ttbar | `Z_jets_Sherpa_2016` | `mc20a` | `700320,700321,700322,700323,700324,700325,700792,700793,700794,700335,700336,700337` |
| ttbar | `Z_jets_Sherpa_2017` | `mc20d` | `700320,700321,700322,700323,700324,700325,700792,700793,700794,700335,700336,700337` |
| ttbar | `Z_jets_Sherpa_2018` | `mc20e` | `700320,700321,700322,700323,700324,700325,700792,700793,700794,700335,700336,700337` |
| ttbar | `Z_jets_Sherpa_2022` | `mc23a` | `700786,700787,700788,700789,700790,700791,700792,700793,700794,700795,700796,700797` |
| ttbar | `Z_jets_Sherpa_2023` | `mc23d` | `700786,700787,700788,700789,700790,700791,700792,700793,700794,700795,700796,700797` |
| ttbar | `Z_jets_Sherpa_2024` | `mc23e` | `700786,700787,700788,700789,700790,700791,700792,700793,700794,700795,700796,700797` |
| ttbar | `diboson_2016` | `mc20a` | `701055,701040,701060,701045,701050,701065,701125,701105,701085,701090,701115,701120` |
| ttbar | `diboson_2017` | `mc20d` | `701055,701040,701060,701045,701050,701065,701125,701105,701085,701090,701115,701120` |
| ttbar | `diboson_2018` | `mc20e` | `701055,701040,701060,701045,701050,701065,701125,701105,701085,701090,701115,701120` |
| ttbar | `diboson_2022` | `mc23a` | `701040,701045,701050,701055,701060,701065,701105,701110,701125,701085,701090,701095,701100,701115,701120` |
| ttbar | `diboson_2023` | `mc23d` | `701040,701045,701050,701055,701060,701065,701105,701110,701125,701085,701090,701095,701100,701115,701120` |
| ttbar | `diboson_2024` | `mc23e` | `701040,701045,701050,701055,701060,701065,701105,701110,701125,701085,701090,701095,701100,701115,701120` |
| Zll | `Zll_data_2015` | `2015` | `0` |
| Zll | `Zll_data_2016` | `2016` | `0` |
| Zll | `Zll_data_2017` | `2017` | `0` |
| Zll | `Zll_data_2018` | `2018` | `0` |
| Zll | `Zll_data_2022` | `2022` | `0` |
| Zll | `Zll_data_2023` | `2023` | `0` |
| Zll | `Zll_data_2024` | `2024` | `0` |
| Zll | `Zll_W_jets_Sherpa_2016` | `mc20a` | `700338,700339,700340,700341,700342,700343,700344,700345,700346,700347,700348,700349` |
| Zll | `Zll_Z_jets_Sherpa_2016` | `mc20a` | `700335,700336,700337,700320,700321,700322,700323,700324,700325,700792,700793,700794` |
| Zll | `Zll_Z_jets_MadGraph_2016` | `mc20a` | `506193,506194,506195,506196,506197,506198,512198,512199,512200` |
| Zll | `Zll_WZ_2016` | `mc20a` | `701105,701115,701120` |
| Zll | `Zll_WW_2016` | `mc20a` | `701125` |
| Zll | `Zll_ZZ_2016` | `mc20a` | `701085,701090` |
| Zll | `Zll_VBS_2016` | `mc20a` | `701040,701045,701050,701055,701060,701065` |
| Zll | `Zll_single_top_2016` | `mc20a` | `601352,601355,410644,410645,410658,410659` |
| Zll | `Zll_ttbar_2016` | `mc20a` | `410470` |
| Zll | `Zll_W_jets_Sherpa_2017` | `mc20d` | `700338,700339,700340,700341,700342,700343,700344,700345,700346,700347,700348,700349` |
| Zll | `Zll_Z_jets_Sherpa_2017` | `mc20d` | `700335,700336,700337,700320,700321,700322,700323,700324,700325,700792,700793,700794` |
| Zll | `Zll_Z_jets_MadGraph_2017` | `mc20d` | `506193,506194,506195,506196,506197,506198,512198,512199,512200` |
| Zll | `Zll_WZ_2017` | `mc20d` | `701105,701115,701120` |
| Zll | `Zll_WW_2017` | `mc20d` | `701125` |
| Zll | `Zll_ZZ_2017` | `mc20d` | `701085,701090` |
| Zll | `Zll_VBS_2017` | `mc20d` | `701040,701045,701050,701055,701060,701065` |
| Zll | `Zll_single_top_2017` | `mc20d` | `601352,601355,410644,410645,410658,410659` |
| Zll | `Zll_ttbar_2017` | `mc20d` | `410470` |
| Zll | `Zll_W_jets_Sherpa_2018` | `mc20e` | `700338,700339,700340,700341,700342,700343,700344,700345,700346,700347,700348,700349` |
| Zll | `Zll_Z_jets_Sherpa_2018` | `mc20e` | `700335,700336,700337,700320,700321,700322,700323,700324,700325,700792,700793,700794` |
| Zll | `Zll_Z_jets_MadGraph_2018` | `mc20e` | `506193,506194,506195,506196,506197,506198,512198,512199,512200` |
| Zll | `Zll_WZ_2018` | `mc20e` | `701105,701115,701120` |
| Zll | `Zll_WW_2018` | `mc20e` | `701125` |
| Zll | `Zll_ZZ_2018` | `mc20e` | `701085,701090` |
| Zll | `Zll_VBS_2018` | `mc20e` | `701040,701045,701050,701055,701060,701065` |
| Zll | `Zll_single_top_2018` | `mc20e` | `601352,601355,410644,410645,410658,410659` |
| Zll | `Zll_ttbar_2018` | `mc20e` | `410470` |
| Zll | `Zll_W_jets_Sherpa_2022` | `mc23a` | `700777,700778,700779,700780,700781,700782,700783,700784,700785` |
| Zll | `Zll_Z_jets_Sherpa_2022` | `mc23a` | `700795,700796,700797,700786,700787,700788,700789,700790,700791,700792,700793,700794` |
| Zll | `Zll_Z_jets_MadGraph_2022` | `mc23a` | `558480,558481,558482,558483,558484,558485,558486,558487,558488,558489,558490,558491,558492,558493,558494,558495,558496,558497,558498,558499,558500,558501,558502,558503,558504,558505,558506,558507,558508,558509` |
| Zll | `Zll_WZ_2022` | `mc23a` | `701105,701110,701115,701120` |
| Zll | `Zll_WW_2022` | `mc23a` | `701125` |
| Zll | `Zll_ZZ_2022` | `mc23a` | `701085,701090,701095,701100` |
| Zll | `Zll_VBS_2022` | `mc23a` | `701040,701045,701050,701055,701060,701065` |
| Zll | `Zll_single_top_2022` | `mc23a` | `601352,601355,601348,601349,601350,601351` |
| Zll | `Zll_ttbar_2022` | `mc23a` | `601230,601229` |
| Zll | `Zll_W_jets_Sherpa_2023` | `mc23d` | `700777,700778,700779,700780,700781,700782,700783,700784,700785` |
| Zll | `Zll_Z_jets_Sherpa_2023` | `mc23d` | `700795,700796,700797,700786,700787,700788,700789,700790,700791,700792,700793,700794` |
| Zll | `Zll_Z_jets_MadGraph_2023` | `mc23d` | `558480,558481,558482,558483,558484,558485,558486,558487,558488,558489,558490,558491,558492,558493,558494,558495,558496,558497,558498,558499,558500,558501,558502,558503,558504,558505,558506,558507,558508,558509` |
| Zll | `Zll_WZ_2023` | `mc23d` | `701105,701110,701115,701120` |
| Zll | `Zll_WW_2023` | `mc23d` | `701125` |
| Zll | `Zll_ZZ_2023` | `mc23d` | `701085,701090,701095,701100` |
| Zll | `Zll_VBS_2023` | `mc23d` | `701040,701045,701050,701055,701060,701065` |
| Zll | `Zll_single_top_2023` | `mc23d` | `601352,601355,601348,601349,601350,601351` |
| Zll | `Zll_ttbar_2023` | `mc23d` | `601230,601229` |
| Zll | `Zll_W_jets_Sherpa_2024` | `mc23e` | `700777,700778,700779,700780,700781,700782,700783,700784,700785` |
| Zll | `Zll_Z_jets_Sherpa_2024` | `mc23e` | `700795,700796,700797,700786,700787,700788,700789,700790,700791,700792,700793,700794` |
| Zll | `Zll_Z_jets_MadGraph_2024` | `mc23e` | `558480,558481,558482,558483,558484,558485,558486,558487,558488,558489,558490,558491,558492,558493,558494,558495,558496,558497,558498,558499,558500,558501,558502,558503,558504,558505,558506,558507,558508,558509` |
| Zll | `Zll_WZ_2024` | `mc23e` | `701105,701110,701115,701120` |
| Zll | `Zll_WW_2024` | `mc23e` | `701125` |
| Zll | `Zll_ZZ_2024` | `mc23e` | `701085,701090,701095,701100` |
| Zll | `Zll_VBS_2024` | `mc23e` | `701040,701045,701050,701055,701060,701065` |
| Zll | `Zll_single_top_2024` | `mc23e` | `601352,601355,601348,601349,601350,601351` |
| Zll | `Zll_ttbar_2024` | `mc23e` | `601230,601229` |

The six `ttbar_cb_validation_<year>` components (DSIDs 600642/600643 or 601412/601413) are deliberately unmerged validation samples. Every other active component is consumed exactly once.

## Postprocess inventory

| Channel | Merged output | Exact component inputs |
|---|---|---|
| ttbar | `data_run2.root` | `data_2015.root`, `data_2016.root`, `data_2017.root`, `data_2018.root` |
| ttbar | `ttbar_nonallhad_run2.root` | `ttbar_nonallhad_2016.root`, `ttbar_nonallhad_2017.root`, `ttbar_nonallhad_2018.root` |
| ttbar | `ttbar_nonallhad_Herwig_run2.root` | `ttbar_nonallhad_Herwig_2016.root`, `ttbar_nonallhad_Herwig_2017.root`, `ttbar_nonallhad_Herwig_2018.root` |
| ttbar | `W_jets_Sherpa_run2.root` | `W_jets_Sherpa_2016.root`, `W_jets_Sherpa_2017.root`, `W_jets_Sherpa_2018.root` |
| ttbar | `Z_jets_Sherpa_run2.root` | `Z_jets_Sherpa_2016.root`, `Z_jets_Sherpa_2017.root`, `Z_jets_Sherpa_2018.root` |
| ttbar | `single_top_run2.root` | `single_top_2016.root`, `single_top_2017.root`, `single_top_2018.root` |
| ttbar | `diboson_run2.root` | `diboson_2016.root`, `diboson_2017.root`, `diboson_2018.root` |
| ttbar | `ttbar_nonallhad_Sherpa_run2.root` | `ttbar_nonallhad_Sherpa_2016.root`, `ttbar_nonallhad_Sherpa_2017.root`, `ttbar_nonallhad_Sherpa_2018.root` |
| ttbar | `data_run3.root` | `data_2022.root`, `data_2023.root`, `data_2024.root` |
| ttbar | `ttbar_nonallhad_run3.root` | `ttbar_nonallhad_2022.root`, `ttbar_nonallhad_2023.root`, `ttbar_nonallhad_2024.root` |
| ttbar | `ttbar_nonallhad_Herwig_run3.root` | `ttbar_nonallhad_Herwig_2022.root`, `ttbar_nonallhad_Herwig_2023.root`, `ttbar_nonallhad_Herwig_2024.root` |
| ttbar | `W_jets_Sherpa_run3.root` | `W_jets_Sherpa_2022.root`, `W_jets_Sherpa_2023.root`, `W_jets_Sherpa_2024.root` |
| ttbar | `Z_jets_Sherpa_run3.root` | `Z_jets_Sherpa_2022.root`, `Z_jets_Sherpa_2023.root`, `Z_jets_Sherpa_2024.root` |
| ttbar | `single_top_run3.root` | `single_top_2022.root`, `single_top_2023.root`, `single_top_2024.root` |
| ttbar | `diboson_run3.root` | `diboson_2022.root`, `diboson_2023.root`, `diboson_2024.root` |
| ttbar | `ttbar_nonallhad_Sherpa_run3.root` | `ttbar_nonallhad_Sherpa_2022.root`, `ttbar_nonallhad_Sherpa_2023.root`, `ttbar_nonallhad_Sherpa_2024.root` |
| zll | `Zll_data_run2.root` | `Zll_data_2015.root`, `Zll_data_2016.root`, `Zll_data_2017.root`, `Zll_data_2018.root` |
| zll | `Zll_Z_jets_Sherpa_run2.root` | `Zll_Z_jets_Sherpa_2016.root`, `Zll_Z_jets_Sherpa_2017.root`, `Zll_Z_jets_Sherpa_2018.root` |
| zll | `Zll_Z_jets_MadGraph_run2.root` | `Zll_Z_jets_MadGraph_2016.root`, `Zll_Z_jets_MadGraph_2017.root`, `Zll_Z_jets_MadGraph_2018.root` |
| zll | `Zll_VBS_run2.root` | `Zll_VBS_2016.root`, `Zll_VBS_2017.root`, `Zll_VBS_2018.root` |
| zll | `Zll_W_jets_Sherpa_run2.root` | `Zll_W_jets_Sherpa_2016.root`, `Zll_W_jets_Sherpa_2017.root`, `Zll_W_jets_Sherpa_2018.root` |
| zll | `Zll_ttbar_run2.root` | `Zll_ttbar_2016.root`, `Zll_ttbar_2017.root`, `Zll_ttbar_2018.root` |
| zll | `Zll_single_top_run2.root` | `Zll_single_top_2016.root`, `Zll_single_top_2017.root`, `Zll_single_top_2018.root` |
| zll | `Zll_WW_run2.root` | `Zll_WW_2016.root`, `Zll_WW_2017.root`, `Zll_WW_2018.root` |
| zll | `Zll_WZ_run2.root` | `Zll_WZ_2016.root`, `Zll_WZ_2017.root`, `Zll_WZ_2018.root` |
| zll | `Zll_ZZ_run2.root` | `Zll_ZZ_2016.root`, `Zll_ZZ_2017.root`, `Zll_ZZ_2018.root` |
| zll | `Zll_data_run3.root` | `Zll_data_2022.root`, `Zll_data_2023.root`, `Zll_data_2024.root` |
| zll | `Zll_Z_jets_Sherpa_run3.root` | `Zll_Z_jets_Sherpa_2022.root`, `Zll_Z_jets_Sherpa_2023.root`, `Zll_Z_jets_Sherpa_2024.root` |
| zll | `Zll_Z_jets_MadGraph_run3.root` | `Zll_Z_jets_MadGraph_2022.root`, `Zll_Z_jets_MadGraph_2023.root`, `Zll_Z_jets_MadGraph_2024.root` |
| zll | `Zll_VBS_run3.root` | `Zll_VBS_2022.root`, `Zll_VBS_2023.root`, `Zll_VBS_2024.root` |
| zll | `Zll_W_jets_Sherpa_run3.root` | `Zll_W_jets_Sherpa_2022.root`, `Zll_W_jets_Sherpa_2023.root`, `Zll_W_jets_Sherpa_2024.root` |
| zll | `Zll_ttbar_run3.root` | `Zll_ttbar_2022.root`, `Zll_ttbar_2023.root`, `Zll_ttbar_2024.root` |
| zll | `Zll_single_top_run3.root` | `Zll_single_top_2022.root`, `Zll_single_top_2023.root`, `Zll_single_top_2024.root` |
| zll | `Zll_WW_run3.root` | `Zll_WW_2022.root`, `Zll_WW_2023.root`, `Zll_WW_2024.root` |
| zll | `Zll_WZ_run3.root` | `Zll_WZ_2022.root`, `Zll_WZ_2023.root`, `Zll_WZ_2024.root` |
| zll | `Zll_ZZ_run3.root` | `Zll_ZZ_2022.root`, `Zll_ZZ_2023.root`, `Zll_ZZ_2024.root` |

The split inventory is exactly the merged-output inventory. The ttbar common pT scheme is `[20,40)`, `[40,60)`, `[60,140)`, `[140,400)`; Zll additionally retains its native `[20,50)`, `[50,100)`, `[100,150)`, `[150,300)` scheme. W0Tag projections are added to the normal ttbar split files.

## Fit logical inventory

Active settings use these logical stems: `W_jets_Sherpa`, `Z_jets_Sherpa`, `Zll_VBS`, `Zll_WW`, `Zll_WZ`, `Zll_W_jets_Sherpa`, `Zll_ZZ`, `Zll_Z_jets_MadGraph`, `Zll_Z_jets_Sherpa`, `Zll_data`, `Zll_single_top`, `Zll_ttbar`, `data`, `diboson`, `single_top`, `ttbar_nonallhad`, `ttbar_nonallhad_Herwig`, `ttbar_nonallhad_Sherpa`.

`Fit/src/config_tools/fit_model.py` owns allowed-name classification and exact run-tag routing. `samples_utils.py`, `sample_renderer.py`, `truth_reference.py`, and `yield_io.py` consume that model. No runtime aliases or generator inference are used. Nominal/alternative sources resolve exactly to `<stem>_<run>.root`.

## W variables and numerical semantics

- `jet_W1_HyPER_GN2_NOSYS` and `jet_W2_HyPER_GN2_NOSYS` are continuous raw GN2v01 b-discriminants selected by the HyPER W-jet indices. Larger values are more b-like. Their invalid sentinel is `-1000`.
- The fixed-WP source decisions are `jet_GN2v01_FixedCutBEff_90_select`, `_85_select`, and `_77_select`. Established nesting is WP77 => WP85 => WP90.
- `max_W_HyPER_GN2_WP_rank_NOSYS` is an explicit fixed-WP rank, not the arithmetic maximum of the raw discriminants: `-1` invalid, `0` fails WP90, `1` passes WP90 only, `2` passes WP85 but fails WP77, `3` passes WP77. Larger is always more b-like.
- Therefore W0Tag90 accepts rank 0; W0Tag85 accepts ranks 0-1; W0Tag77 accepts ranks 0-2. Invalid rank -1 fails all selections.
- `jet_bLep_HyPER_pt_NOSYS` is the leptonic-b probe pT in GeV. Truth flavours use `HadronConeExclTruthLabelID`: 5 bottom, 4 charm, all remaining represented codes light.

## ROOT and parent audit

A representative file under `/data/leet/FFTutorial/output_histograms_simon_cali_ttbarSL_3_7` contained 743 directories, 13,198 TH1D, 7,910 TH2D, 580 TH3D and 100 THnSparse objects. The existing sparse objects preserved muon W-probe GN2 relationships, but no electron b-enhanced object jointly retained probe SV mass, probe pT and the W-veto decision. FastFrames already supports `histograms_nd`/THnSparseD, so no framework extension was needed.

The ordinary electron fit parents are `Electron_basic_final_HyPER_B` plus its pass/fail PCBT, four-bin m_lb, raw-GN2 and truth-flavour region suffixes. Their current one-dimensional SV-mass templates and 2D/3D pT parents remain unchanged. Each of the 52 fit-parent regions now also has one sparse `(SV mass, probe pT, max-W rank, m_lb)` object; the m_lb axis preserves the existing four-bin WP100 split without multiplying FastFrames regions. A single `Electron_basic_final_HyPER_B_WVetoDiagnostics` region holds `(probe pT, max-W rank, probe flavour, W1 flavour, W2 flavour)`.

## Physics treatment

The W0Tag requirement is initially treated as a fixed reconstruction-quality selection. Its modelling adequacy is evaluated with nominal/alternative efficiency and alternative-MC closure diagnostics. It does not add or redefine NormFactors, SF parameters, selection pT bins, histogram binning, or normalisation. The default `none` mode continues to use the original parent names.

Postprocess requires a sparse W peer for every active electron b-enhanced
SV-mass/pT parent. It independently iterates the sparse bins to close selected
Sumw and Sumw2 against every ROOT projection, enforces exact pT and m_lb edges,
checks the fixed-WP nesting, and publishes atomically. The implementation holds
at most one sparse parent and one projected histogram at a time.

Postprocess job 9 uses only configured fitted pT intervals, including for its
inclusive series. Retained-efficiency uncertainties include the covariance of
the selected yield with its inclusive parent. Its CSV tables retain the sample
role and exact ROOT-file provenance. The former Fit-side `plotwveto` command
has been removed.

## End-to-end validation

On 29 July 2026 a reduced but complete Run-3 production was run with one
`1/100` input slice, the fitted `[20,40)` pT interval, all 52 electron shape
parents, the diagnostic sparse parent, the full muon fit inventory, and every
truth-reference pass/fail histogram needed by config generation and plotting.
All required objects for a sample were booked in the same FastFrames event loop;
separately produced partial slices were deliberately rejected because a job
index alone did not guarantee the same physical input file.

| Sample | Processed events | FastFrames output |
|---|---:|---|
| `ttbar_nonallhad_2022` | 221,027 | `/data/leet/FFTutorial/w_veto_complete_single_production_29_7/ttbar_nonallhad_2022_Njobs_100_jobIndex_3.root` |
| `ttbar_nonallhad_Sherpa_2022` | 170,902 | `/data/leet/FFTutorial/w_veto_complete_single_production_29_7/ttbar_nonallhad_Sherpa_2022_Njobs_100_jobIndex_3.root` |
| `W_jets_Sherpa_2022` | 19,051 | `/data/leet/FFTutorial/w_veto_complete_single_production_29_7/W_jets_Sherpa_2022_Njobs_100_jobIndex_3.root` |
| `Z_jets_Sherpa_2022` | 78,993 | `/data/leet/FFTutorial/w_veto_complete_single_production_29_7/Z_jets_Sherpa_2022_Njobs_100_jobIndex_3.root` |
| `single_top_2022` | 19,247 | `/data/leet/FFTutorial/w_veto_complete_single_production_29_7/single_top_2022_Njobs_100_jobIndex_3.root` |

The canonical merge outputs are under
`/data/leet/FFTutorial/w_veto_complete_single_chain_29_7/all` and the published
fit inputs are under the adjacent `splitByPt` directory. Each file processed 52
sparse W parents, wrote 204 selected projections, and published 632 finite TH1
objects. Ordinary pT/m_lb closure covered 56 parents per file; the largest
relative Sumw or error residual was `1.168e-15`. Independent sparse-bin Sumw and
Sumw2 closure passed for every W projection.

For the b-flavour inclusive electron region in `[20,40)`, the nominal ttbar
weighted yields were `382.259` (none), `311.488` (W0Tag90), `349.523`
(W0Tag85), and `368.821` (W0Tag77). The Sherpa equivalents were `265.067`,
`227.609`, `251.124`, and `257.804`. Signed-weight samples use the documented
five-standard-deviation material-nesting test while retaining their exact
signed yields.

The four generated one-bin configs each contain 45 regions, 396 sample blocks,
and 44 NormFactors. After removal of the single W0Tag token their complete text
is identical. The WP90/WP85/WP77 configs each validated 144 exact W0Tag
histogram references across five ROOT files. Ordered alternative-MC closure
completed through `h`, deterministic pseudo-data, `w`, workspace validation,
and `f`, with GOF probabilities `0.944558` (none), `0.928296` (WP90),
`0.950625` (WP85), and `0.977001` (WP77).

Pre-fit W diagnostics are in
`/tmp/w_veto_complete_fit/WVetoStudy_single_chain`. Full WP90 fit diagnostics
are in
`/tmp/w_veto_complete_fit/results/SIM_CAL_GN2v01_PCBT_HyPER_w_veto_complete_single_chain_W0Tag90`.
The 18 common physics-parameter correlation comparison is in
`/tmp/w_veto_complete_fit/CorrelationComparison`; the maximum absolute
correlation changes relative to none are `0.174` (WP90), `0.13661` (WP85), and
`0.148` (WP77).

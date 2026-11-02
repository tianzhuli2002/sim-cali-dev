# Current state, 22 October 2026 (final MC→MC closure)

* **Zll: frozen as `AZBG`.** It is the existing charm C×V, plus one Powheg-derived b child×SV mode
  in the 65–0 (HIER3) interval (`Zll_BottomCV65_PowhegLogit`), plus log SFl65 ~ N(0, 0.2).
  * It resolves the `SFc_pcbt65_60_140` bias. The cause was a Sherpa-vs-Py8 b-template shape
    mismatch, not a charm effect.
  * It keeps Powheg closure and MG no-harm closure. All fits are 0/0/3, with no parameters at limits.
* **ttbar: Outcome B.** The frozen central model is BNF3. Herwig and corrected Sherpa are external
  alternative-model systematics.
  * The two generator residuals are nearly orthogonal in the likelihood metric.
  * Neither physical W mode is data-identified with its true amplitude.

Details are in `FINAL_REPORT.md`, `zll/ZLL_FINAL_MODEL.md` and `ttbar/TTBAR_FINAL_MODEL.md`;
the per-question decisions are in `DECISION_MATRIX.csv`.

Nothing outside this directory was changed except one additive edit:
`2026-10-20-causal-integration/combined/roo_joint_exact_stress.py` gained the `AZB`/`AZBG`
architectures. Existing architectures are untouched. No jobs are running.

# Run-3 PP8/Sherpa q/g and hard-origin interpretation

2026-10-19. Run 3 only; PP8/Sherpa is the transfer pair. Numbers are
integrated over the common 16 pT x |eta| cells by summing primitive yields
(`results/RUN3_INTEGRATED_*.csv`,
`hard_role/run3_results/TTBAR_HARD_ROLE_INTEGRATED_SF.csv`); per-cell values
are in the canonical and hard-role tables. Integrated errors use summed
event-cluster moments (exact for e bLep and Zll; the cross-cell term of the two
W probes is neglected). The hard-role reference-side error is a
denominator-weighted quadrature of cell errors.

## Validation

- Canonical build: 576/576 regression cells equal the previous q/g campaign at
  1e-9; partition 1008/1008, PCBT unitarity 4032/4032, recomposition
  6048/6048 PASS. 59 Run-3 electron events without a HyPER bLep are no-probe
  events (`SOURCE_QA.csv`).
- Hard roles: 13,572,361 PP8 and 13,521,615 Sherpa compact events joined
  one-to-one to the upstream role scalars with equal jet counts; rebuilt masks
  equal the saved frame masks for all 61,515,811 Run-3 Sherpa jets; the
  hard-role `all` rows equal the canonical table in 2304/2304 cells at 1e-9.

## Common jet-level association (ttbar vs Zll)

Light valid-rank fractions f_q / f_g (PP8, Sherpa):

| population | PP8 | Sherpa |
|---|---|---|
| tt_e_blep | 0.34 / 0.57 | 0.41 / 0.50 |
| tt_mu_wprobe | 0.84 / 0.15 | 0.85 / 0.14 |
| tt_combined | 0.70 / 0.27 | 0.72 / 0.24 |
| zll_leading | 0.74 / 0.25 | 0.68 / 0.31 |

Light Q(tt_combined/Zll) − 1: WP 100–90 −0.1 ± 0.0 % in all categories;
WP 90–85 inclusive +5.4 ± 1.1 %, quark-associated +4.7 ± 1.4 %,
gluon-associated −2.0 ± 1.7 %; other WPs within about 2σ. Both regions show
the WP 90–85 effect (e +6.4 ± 1.8 %, μ +5.3 ± 1.4 % inclusive). Giving ttbar
the Zll q/g mixture cell by cell moves WP 90–85 from +5.4 % to +3.7 %, i.e.
about 30 % of the gap.

c: WP 77–70 +5.2 ± 1.9 % (q-assoc +5.6 ± 2.1 %), driven by μ W probes
(+6.9 ± 2.2 %; e −0.5 ± 3.7 %). b: all WPs within 1.5 % of unity.

## ttbar hard origin

- μ W probes: 80 % W-daughter-quark matched (light 78 % W→u/d/s, c 92 % W→c),
  17–18 % no top-decay role. e bLep: 58–59 % top-b matched (b probes 98 % PP8,
  93 % Sherpa), 30 % no top role.
- P(quark-assoc | W→u/d/s, light) = 99.1 % PP8, 99.5 % Sherpa;
  P(gluon-assoc) = 0.9 % / 0.5 %. P(c-assoc | W→c, c) = 99.5 % / 99.6 %.
  P(b-assoc | top-b, b) = 99.4 % / 99.6 %.
- Gluon-associated light probes are almost all jets without a top-decay role:
  P(g-assoc | no role, light) = 69–72 % PP8, 62–69 % Sherpa.

So, in the selected ttbar probes, PartonTruthLabelID tracks hard ancestry
almost perfectly for the top-decay quarks; "gluon-associated" essentially
means "not a top-decay parton" (radiation jets), not a showered hard quark.
No unmatched jet is labelled a hard gluon: the six roles contain no gluon.

Fixed-hard-origin transfer SFs:

- W→u/d/s light: SF(q-assoc) ≈ SF(inclusive) (0.938 ± 0.015 at WP 90–85);
  the g-associated subset (≈1 %) is too sparse to resolve (0.82 ± 0.14):
  inconclusive.
- top-b b: g-associated subset (0.3–0.5 %) differs from b-associated
  (WP 100–90 1.12 ± 0.05 vs 0.934 ± 0.007; WP 65–0 0.86 ± 0.03 vs
  0.996 ± 0.002). A real effect downstream of a known hard b, with negligible
  weight in the inclusive SF.
- Known W→u/d/s quark jets still differ from Zll quark-associated jets at
  WP 90–85 (Q +4.9 ± 1.7 %), and so do unmatched light probes.

## Conclusion

The light and c ttbar–Zll transfer differences are **not** mainly a q/g
composition effect: they persist at fixed jet-level association, at fixed
hard origin (W→u/d/s, W→c), and composition reweighting removes about 30 % of
the largest light deviation. The residual is a fixed-association topology
difference, seen in both e and μ for light WP 90–85 and in μ W→c for c
WP 77–70. Heavy-flavour association labels remain proxies.

Limitations: Zll recoil-parton origin is unavailable
(`ZLL_HARD_ORIGIN_AUDIT.md`). Sherpa's top-b role also matches light/c jets
(5 % of light bLep probes vs 0.1 % in PP8) and matches fewer b jets, so the
top-b subset is not identically defined across generators. Within-cell pT
and environment differences between ttbar and Zll were not studied (deferred
by scope).

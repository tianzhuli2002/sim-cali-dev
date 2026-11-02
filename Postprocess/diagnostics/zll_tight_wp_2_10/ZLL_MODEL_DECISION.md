# Zll tight-WP fit decision

The primary-source composition is mixed heavy flavour, with bottom dominant.
In 70–65, nominal light fractions range from 6.1% to 12.2%, charm from 20.0%
to 24.7%, and bottom from 64.8% to 74.0% across the four Zll-native pT bins.
In 65–0, light is only 0.45–1.16%, charm 1.94–2.21%, and bottom 96.6–97.6%.
The very low light fraction in 65–0 makes this region especially sensitive to
bottom transfer and the shape across the wide raw-GN2 tail.

The matched raw-GN2 fit Z1 splits only 65–0 at the existing exact edge 3.5.
Against Z0, the maximum tight-SFl pull falls from 142.4 to 8.39, the median
falls from 5.22 to 3.18, the mean absolute bias falls from 2.23 to 0.792, and
the number of tight-SFl pulls above two falls from 8/8 to 6/8. The median
uncertainty rises from 0.166 to 0.246, a 48% increase; all tight-SFl
coordinates leave their fit bounds. Z1 has a healthy all-truth profile
(`q_truth=125.17`, status 0, covQual 3, EDM `5.22e-4`). Z0's constrained
profile is unhealthy, so its reported numerical profile penalty is not used
for a quantitative comparison. The split is a material, partial improvement,
with a real precision cost and substantial residual closure error.

The matched CvsLight split at exact score 0.90 in 70–65 independently improves
that WP: the four-coordinate median absolute SFl pull falls from 2.785 to
0.749 (maximum 5.217 to 2.312), with median error 0.151 to 0.116. Its direct
truth profile fails minimisation, so this split alone is not used as a global
likelihood-quality claim. The combined matched model applies CvsLight only in
70–65 and raw GN2 only in 65–0. It converges with status 0/covQual 3 and a
valid all-truth profile (`q_truth=97.24`, EDM `5.30e-4`). For 70–65 the median
absolute pull is 0.485, maximum 1.535, and median uncertainty 0.115. For 65–0
the central values remain close to the raw-GN2-only fit, with essentially
unchanged median uncertainty (0.306 versus 0.307); the largest 65–0 pull
remains 8.10. The pair therefore adds a clear, precise 70–65 improvement
without removing the distinct 65–0 tail discrepancy. Carry both targeted
splits forward as the smallest demonstrated discriminator model, while
retaining the remaining 65–0 residual as unresolved.

The low-rank Z+c/Z+l plus Z+b/Z+l composition model was tested both without
and with the raw-GN2 split. Z2 and Z3 return unconstrained fit status 0, but
they degrade direct-SFl closure, saturate two and six parameters respectively,
and their all-truth profiles fail minimization. In Z2, the fitted global
Z+b/Z+l odds ratio is 0.338 versus its source truth 1.182; in Z3 it is 1.155,
but the profile still fails and six parameters sit at boundaries. These are
not evidence for a useful low-rank composition correction. Keep the current
independent tight-WP light SF model and do not add Z+c or Z+b ratio factors.

`ZLL_TIGHT_FAILURE_MECHANISM=MIXED_HEAVY_FLAVOUR` (bottom-dominated at 65–0).
`ZLL_DISCRIMINATOR_DECISION=RAW_GN2` for the dominant 65–0 failure; the
preferred two-WP discriminator model also uses the independently useful
exact-edge CvsLight split in 70–65.
`ZLL_NF_DECISION=CURRENT`.

The current direct SF reference remains tied to the full unsplit physical
population. CvsB is unavailable exactly in these inputs; no transformed or
bin-centre CvsB approximation was used. Current inputs also do not provide an
exact maintained Zll SV-validity category. No SFl prior was added, and the
70–65 and 65–0 SFs remain independent.

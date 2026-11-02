# Current state — final simultaneous validation

Audit date: 2026-10-22

**Status: stopped at input Gate A.** No final all-SF combined Asimov fit, Fisher analysis, forward generator refit, or toy ensemble was run. The available hybrid Z inputs cannot be published as a production ROOT under the maintained strict mapper.

## Repository state

- Branch: `refactor/p2-full-architecture`
- HEAD: `fcfc009defc73df2b805d4967b76243665acec38`
- The worktree contains extensive earlier modified and untracked work. It was preserved; this campaign does not represent a clean or frozen working-tree commit.

## Relevant inputs

- `Postprocess/configs/postprocess_16_10.yml` declares output root `/home/leet/FF/sim_cali_postprocess_16_10`, but that configured directory contains the Sherpa split and not the MG split. The Sherpa file is byte-identical to the copy under `/data/leet/FFTutorial/sim_cali_postprocess_16_10/splitByPt/` (SHA256 `554d9fde663c70334b48655b6a89e0890ed850827e10e47a24baed9422526328`). The `/data` directory contains both files; validation used that explicit pair, not a fallback search.
- Their fit-object sets each contain 1,520 objects and 384 mapped parents. The parent identities match, and the configured score/raw-GN2 children close to their source parents (400/400 SumW and 400/400 SumW2).
- `Postprocess/configs/postprocess_16_10.yml` requires the HIER3 source directory `Fit/2026-10-07-fit-convergence/zll/joint65/templates/source_projected/`. That directory and all eight configured `*_JOINT65.root` files are absent. The split file nevertheless contains 48 HIER3 objects; their internal content and SumW2 parent closure passes, but raw-source provenance does not.
- The mapped path in the `/data/.../sim_cali_postprocess_16_10/splitByPt/` copy is a symlink to `/data/leet/FFTutorial/sim_cali_postprocess_1_10/splitByPt/Zll_Z_jets_SherpaShape_MadGraphYield_run3.root`. It is stale for the 16_10 inputs: 1,856 mapped fit objects versus 1,520 in each current source, 240 expected paths missing, 576 extra, and no HIER3 paths.
- A strict map attempt against the current 16_10 sources fails on Sherpa `GN2Flip`, PCBT65, truth-c, pT 20–40, SV bin 16 (`[3500,3750)` MeV), with `SumW=-0.38775755` and `uncertainty=0.38775755`. No mapped file was created.

## Reused physics decisions

- The ttbar candidate remains BNF3 plus the existing `m_lb`, A90/X90 complement with AX0, bLep controls, and per-W-pT `Norm_W_lcl`. Herwig and corrected Sherpa remain generator alternatives; no portable W-response nuisance was found. See [`../2026-10-22-ttbar-final-factorised-response/FINAL_REPORT.md`](../2026-10-22-ttbar-final-factorised-response/FINAL_REPORT.md).
- The previous Z and combined studies are reused only as mechanism evidence. The Z studies with fixed SFb/SFc and earlier exact product fits do not validate the requested final all-SF-floating hybrid-source likelihood. See [`../2026-10-22-final-mcmc-closure/FINAL_REPORT.md`](../2026-10-22-final-mcmc-closure/FINAL_REPORT.md).

## Next gate

Restore or regenerate the configured HIER3 source bundle from its approved compact source with provenance, then produce a current, parent-preserving hybrid Z ROOT. The signed source bins require an explicit common-binning treatment across signal, data, backgrounds, and all systematic endpoints; generic clipping is not acceptable. The endpoint inventory and parent-preservation checks must pass before any exact combined fit.

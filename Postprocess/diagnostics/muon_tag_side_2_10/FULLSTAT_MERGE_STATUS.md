# Full-stat tag-side merge status

All three Run-3 signal merges are complete and have passed exact merged-parent
validation and 85/77 reproduction against the old 1_10 selected samples.
FastFrames was not rerun.

| Generator | exact all/ input | bytes | publication |
|---|---|---:|---|
| Sherpa | `/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_Sherpa_run3.root` | 4,188,627,939 | existing regular file; byte-identical to validated staging copy |
| Powheg+Pythia | `/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_run3.root` | 6,296,109,710 | symlink to validated home staging merge |
| Powheg+Herwig | `/data/leet/FFTutorial/sim_cali_postprocess_tagSide_2_10/all/ttbar_nonallhad_Herwig_run3.root` | 3,863,752,942 | symlink to validated home staging merge |

`execution/MERGED_SIGNAL_VALIDATION.csv` records all 24 sample/parent checks;
every row passes. The validator rejects zombie or recovered files and compares
the complete sparse cells, including flows, tag selections, pT, PCBT and truth
axes. Its log includes ROOT `TObjArray::Streamer()` byte-count warnings for
two Powheg+Pythia parent reads, but both parents were subsequently read and
their exact sparse comparisons passed; the file did not report zombie or
recovered state.

`FULLSTAT_85_77_REPRODUCTION.csv` is the 24-row validation table. For each
sample/parent, the pre-tag 85/77 projection reproduces the new selected parent,
which reproduces the prior 1_10 selected parent. Entry counts are exactly equal;
maximum absolute cell differences are at most `1.1e-11` for the pre-tag
projection and `9.1e-12` for the prior-selected comparison.

The full-stat T0–T5 signal scan passed for Sherpa, Powheg+Pythia and
Powheg+Herwig. It supports two candidates for matched background/data fits:
T1 (`bLep77 + bHad77`) and T2 (`bLep85 + bHad70`). Their effective-statistics
retention, b-containing fractions, conditional truth-SF transfers and R1c
source-model residuals are documented in `TAG_SELECTION_SCAN.csv`,
`TAG_SELECTION_CONDITIONAL_TRUTH_SF.csv`, `TAG_SELECTION_R1C_SCAN.csv` and
`TAG_SELECTION_DECISION.md`. T3–T5 are excluded from fits because they add
little further b-purity gain for larger statistical loss or less stable source
transfers.

The shared T0/T1/T2 full-stat background/data pre-tag production is complete.
The first cluster's 450 success markers were insufficient: 218 ROOT files were
zero-byte or recovered. Cluster `3248496` regenerated those exact files after
one-shard validation. The repaired 218 shards pass all 1,744 required parent
checks. Combining them with the 232 earlier checksum-preserved passing shards
gives all 450 expected shards and 3,240 required parent rows, all passing, in
`FULLSTAT_BACKGROUND_DATA_SHARDS.csv`.

The configured fullstat path resolves through the staged overlay to local
scratch for the 218 retried payloads; the other 502 exact payloads remain
checksum-verified files on `/data`. Keep that overlay until local Postprocess
merge and split input generation finish. The new merged and split ROOT outputs
use `/tmp/tag_side_postprocess_fullstat_3246647` because the user quota
rejected a `/data` copy of the existing 14 GB Postprocess tree. Details and
tested commands are in
`execution/TAG_SIDE_QUOTA_RECOVERY_CHECKPOINT.md` and
`execution/TAG_SIDE_LOCAL_POSTPROCESS_CHECKPOINT.md`. FastFrames was not rerun.

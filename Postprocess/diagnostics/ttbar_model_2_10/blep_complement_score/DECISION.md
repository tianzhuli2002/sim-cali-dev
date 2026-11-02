# bLep complement closure decision

`BLEP_COMPLEMENT_DECISION=NO_MATERIAL_GAIN` for the repaired matched Sherpa→PP closure sample.

B00 and B01 use the same truth populations, observation, W/C65 models and support policy. Their only declared model change is the process-owned, total-preserving migration between selected A90 and exhaustive X90. Both fits are healthy at status 0 / covQual 3. B01 changes median absolute floating-SF pull from 2.684 to 2.742, changes the count above two from 24 to 27, and leaves mean absolute SF bias effectively unchanged (0.27460 to 0.27510). A90 and X90 standardized residual RMS do not improve. Median SF error narrows about 4.6% and maximum relevant correlation falls from 0.815 to 0.781, but that is not enough to offset the lack of closure gain.

Keep the corrected complement available as the physical selection-migration architecture. It is not preferred as an MC-to-MC closure intervention for this matched comparison. The support policy is frozen in `Fit/2026-10-02-ttbar-model-campaign/diagnostics/FROZEN_SUPPORT_POLICY.md`; B00/B01 trial differences are audited in `Fit/2026-10-02-ttbar-model-campaign/diagnostics/BLEP_B00_B01_RESOLVED_DIFF.csv`.

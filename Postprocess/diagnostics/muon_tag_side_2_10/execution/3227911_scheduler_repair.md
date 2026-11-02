# Frozen operational repair: TAGSIDE_3227911_REQUIREMENTS

Task ID: TAGSIDE_3227911_REQUIREMENTS
Command: condor_qedit 3227911 Requirements '(TARGET.Arch == "X86_64") && (TARGET.OpSys == "LINUX") && (TARGET.Disk >= RequestDisk) && (TARGET.Memory >= RequestMemory) && (TARGET.Cpus >= RequestCpus) && regexp("^c[0-9]+[.]af[.]uchicago[.]edu$", TARGET.Machine)'
Settings: /data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/config/TtbarSingleLeptonCalibration.yml
Submit: /home/leet/FF/tagSide_2_10_jobs/submit.sub
HEAD: ee89e95379bfc23b41bc7a1834a1e46db77c6ddf
Relevant dirty files: FastFramesConfig/TtbarSingleLeptonCalibration.yml, Root/TtbarSingleLeptonCalibrationFrame.cc; existing production snapshot/custom build unchanged.
Input: /home/leet/FF/metadata_sim_cali_10_6/filelist.txt and exact sample shard list /home/leet/FF/tagSide_2_10_jobs/samples.txt
Output: /data/leet/FFTutorial/output_histograms_sim_cali_ttbarSL_tagSide_2_10/fullstat/
Expected: existing270 Run3signal shards; no new cluster or duplicate.
Validation: exact cluster remains270, reviewed Requirements, better-analyze finds localAF slots, monitor first worker execution; later each shard ROOT/schema validation.
Failure: no compatible slots, inability to see exact shared paths, failed setup or changed physics/config. Stop and diagnose rather than resubmit.
Retry: qedit is idempotent; no job resubmission/removal. Failed shards require exact transient diagnosis before retry.
Success next action: monitor3227911, validate first shard, continue current-input fits independently.

Evidence: all270 idle due automatic filesystem-domain equality; pool has per-host domains while submit host is nfs.af.uchicago.edu. Prior successful FastFrames3217949 runs absolute /home/leet/FF code and /data outputs on c096/c007 localAF. Other current leet jobs on localAF use /data paths. Restriction explicitly excludes external MWT2 workers. SSH did not provide direct path inspection; no direct-stat claim is made.

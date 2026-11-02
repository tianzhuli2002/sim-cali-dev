# Mixed-campaign truth-chain run: aborted

The attempted all-campaign Pythia event-linked run was stopped after FastFrames
reported that the `mc23a` source files do not contain the required W-daughter
PDG and derived leptonic-b truth branches. A direct schema inspection of the
first listed `mc23a` and `mc23d` Pythia/Herwig files confirmed that mismatch.
Those files have the generic `event_jet_truth_idx` matching vectors but do not
identify which top side is leptonic, so the requested truth-b stage chain
cannot be recovered from them without an additional truth identity input.

The process had reached 47/118 files in the first Pythia `mc23a` group when it
was stopped. Its recovered partial ROOT file is preserved under
`PythiaSL/aborted_schema_mismatch/`; it is not a usable analysis product. The
complete command log and attempted config/filelist are retained in
`PythiaSL/`.

The event-linked chain is therefore restricted to the explicitly listed
`mc23e` files for all three generators. Their selected production directories
are homogeneous per DSID and contain the truth identity needed for the
validated mapping. No output from the aborted mixed-campaign run is used in
the physics results.

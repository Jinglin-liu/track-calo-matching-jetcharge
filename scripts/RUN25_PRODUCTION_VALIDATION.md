# Run25 production migration and validation

## Fixed environment (SDCC)
Use a fixed available sPHENIX ANA build, not `-n new`. `ana.585` is a candidate, not a requirement of the ana585 DST. Confirm the installed build and ABI compatibility. The wrapper sources `/sphenix/u/$USER/setup_ana585.sh` on both interactive and worker nodes; pin it and use a dedicated MYINSTALL, then build the module from a clean build directory. Do not modify the source, setup, macro or installed libraries while jobs are queued/running (shared filesystem). Record `git rev-parse HEAD`, `echo "$OFFLINE_MAIN"`, `echo "$MYINSTALL"` and the library checksum. No personal setup file is changed by this branch.

## Generate and preview
```bash
bash scripts/getFiles.sh 79528 ana585_2026p006_v001
bash scripts/getFiles.sh 79528 ana581_2026p005_v001
bash scripts/submitCondorTrackCaloMatch.sh --run 79528 --build-tag ana585_2026p006_v001 --group 39
```
Explicit tags create `fileLists/TAG/runRUN/file_runRUN_NN.list`; the one-argument generator and submission without `--build-tag` retain `fileLists/runRUN/` compatibility. Existing numbered lists are never intentionally overwritten; archive before regenerating. New rows are `EVENTS ABSOLUTE_DST_PATH SKIP`; existing basename rows still work. Group NN is the first two digits of the five-digit segment, not the calorimeter segment. The defaults assume up to 1000 events per tracking DST (verify entries and synchronization; optional TRACKCALO_EVENTS_PER_FILE and TRACKCALO_EVENTS_PER_JOB overrides). These are requested processing limits, not measured entries. Single-DST vertex QA-only jobs cap their requested event count to the actual tracking tree T entries minus skip, and still fail on an unexpected short run or nonzero status. Existing queue lists need not be regenerated for shorter DSTs. Empty/out-of-range split jobs still fail and should be corrected in their queue rows.

## CDB
Default `calo003`; use `--cdb-tag newcdbtag` for a legacy Condor comparison, or `TRACKCALO_CDB_TAG=newcdbtag` for interactive jobs. Direct ROOT calls take `cdbTag` at argument 13. The wrapper accepts CDB tag as argument 12 (after requireVertexMembership); its optional argument 13 enables vertex-selection QA (macro argument 14). See [the study guide](../studies/vertex_selection/README.md). Run number remains the CDB timestamp. Compare calibration dumps for both tags in separate ROOT processes; confirm required tracking geometry, MBD, calorimeter geometry and status/energy calibration payloads. `CDBInterface::Print()` logs the actual resolved payloads at the end of the macro. Confirm with calibration experts that calo003 is frozen and covers the chosen runs.

## Interactive test
```bash
dst=/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana585_2026p006_v001/DST_TRKR_TRACKS/79528/DST_TRKR_TRACKS_run3pp_ana585_2026p006_v001-00079528-39555.root
test -r "$dst"
mkdir -p "$PWD/root/ana585_calo003_smoke"
bash scripts/runTrackCaloMatch.sh 100 "$dst" "$PWD/root/ana585_calo003_smoke" 0 true unsubtracted false 0.0
```
Repeat with ana581 in a different output directory, optionally with newcdbtag to reproduce a previous baseline. Check the trigger lookup, MBD vertex, crossing-0 tracking vertex, track counts/membership, finite jet vertex consistent with MBD, ROOT tree entries and event IDs. The current calorimeter input remains DST_CALOFITTING pro001_pcdb001_v001; for tracking segment 39555 the current mapping selects calorimeter segment 00395. Confirm event alignment and that the full intended tracking segment is processed. ana585 separates seed containers; the jet charge and vertex study should not require extra seeds if stored fitted-track cluster counts and vertex track lists are present. Validate on real DSTs before deciding to add seed input.

## Condor smoke test and production
The production driver previews by default. For a small smoke test submit a single row using a temporary copy of the test submit file with unique output/log paths, or use a dedicated one-row numbered list directory outside your real production lists. Check `condor_q -nobatch`, `condor_q -hold`, stdout/stderr and `condor_history`. Confirm the worker uses the intended build, library and CDB tag. After validation, submit one production group (do not resubmit it when submitting the remaining groups):
```bash
bash scripts/submitCondorTrackCaloMatch.sh --run 79528 --build-tag ana585_2026p006_v001 --group 39 --submit
```
The driver appends tracking tag, CDB tag and run to the base OutDir and substitutes RepoDir with the checkout path. Separate directories are still needed for different builds, physics cuts, or repeated campaigns with the same tags. No changes to the number of events per job, physics cuts, calorimeter production or Condor resource requests are implied by this migration.

For the v2 vertex study, rebuild the module and verify libTpcConditions and TPC_CONDITIONS availability in the selected environment. Use a fresh output directory, since v1 QA files have different candidate/acceptance definitions. The jet-charge event-counting path, CDB tag and calorimeter input are unchanged. See the [v2 guide](../studies/vertex_selection/README.md) for the updated vertex rules and trigger-source cross-check.

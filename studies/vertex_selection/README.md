# Run25 pp tracking-vertex choice study

## Current offline z-first study (A/B only)

The completed v2 QA TTrees are the input, unchanged. Do not rerun Condor or
reinstall the Fun4All modules for this study. The unchanged reader validates
the legacy A/B/C indices and flags, which are not used for new ranking.

### Selection and samples

After the existing trigger, TPC conditions and finite crossing-0 MBD
|z| <= 10 cm requirement, retain finite crossing-0 tracking vertices with
|z| <= 10 cm (inclusive). Zero/one/multiple refer to this pool.
A maximizes raw vertex track count; B minimizes absolute z_trk - z_MBD.
Ties prefer smaller z, then original map order. Reject an empty winner
after ranking; do not rerank. Distance is a separate inclusive
post-ranking cut, initially 6 cm, identical for A and B.
Method C is no longer part of the active offline analysis.

Pages 02/03 and distance-only diagnostics use the chosen vertices before
nonempty and distance rejection. Page 05 includes nonempty rejection for
both methods, before and after the common 6 cm cut.
The primary shape comparison uses a unique nonempty reference vertex
when exactly one candidate is inside the z window, and both nonempty A/B
winners on the same multi-candidate events. After the distance cut save
both independent (each method passes) and common (both pass) multi-event
samples; the reference gets the same cut. Also retain independent pre-cut
histograms. Raw occupancy is not analysis-quality track multiplicity.

### Run from the repository root (ana585)

```bash
source "$HOME/setup_ana585.sh"
g++ -std=c++17 -Wall -Wextra -pedantic studies/vertex_selection/testVertexSelectionCandidates.cc -o /tmp/testVertexSelectionCandidates
/tmp/testVertexSelectionCandidates

baseDir=/sphenix/tg/tg01/jets/jlnliu/VertexSelectionQA
input="$baseDir/vertexqa_v2_ana585_2026p006_v001_calo003_run79528/vertex_selection_qa_00079528_39*.root"
out=studies/vertex_selection/plots/run79528_group39_zfirst
root -l -b -q "studies/vertex_selection/plotVertexSelectionQA.C(\"$input\",\"$out\")" &&
root -l -b -q "studies/vertex_selection/redrawVertexSelectionQA.C(\"$out/vertex_selection_histograms.root\",\"$out\")"
```

Check group 39 first, then use run-specific full-production wildcards and
fresh output directories (run79528_zfirst and run81609_zfirst). Expected
full-run input counts: 39,558 and 16,548 files, respectively. Histogram
production performs legacy validation and new analysis together; it refuses
to overwrite an existing histogram ROOT file. The redraw macro requires
the z-first study version marker and reads only that file. Old v2 histograms
require the historical plotting code/backup. Repeated redrawing does not
read the original QA trees or modify their contents.

### Outputs

- validation_summary.txt: original v2 validation (includes legacy C fields).
- selection_summary.txt: new counts, agreement, ties, symmetric
  distance-only/full acceptance, reference/multi sample counts.
- vertex_selection_histograms.root: unnormalized histograms, shape_metrics
  tree, scan histograms, zfirst_study_version marker, pre-cut |dz| versus
  occupancy correlations for reference/A/B.
- shape_comparison.csv: chi2, NDF, chi2/NDF, p-value, ROOT igood, valid flag,
  pooled-bin count, total variation, counts, means/RMS and flow bins.
- delta_z_scan.csv: exact inclusive threshold counts and efficiencies
  relative to nonempty winners (ref, all A/B, multi A/B).
- histogram_coverage.csv: entries outside original histogram axes.

01 multiplicities before/after tracking z cut; 02/03 A/B all/multi;
04 agreement and distance acceptance; 05 full acceptance; 06 normalized
reference/A/B before distance cut; 07 independently accepted at 6 cm;
07b commonly accepted at 6 cm; 08 chi2/NDF and TV comparisons; 09 distance
acceptance scan. The four shape observables are z, signed dz, absolute dz
and raw selected vertex track multiplicity, with ratios to the reference.
Reference solid black, A dashed red, B dashed blue. The 2D color scales
are logarithmic; displays are zoomed without changing stored bins.
Multiplicity and dz distributions (including normalized shapes) use
log-y when nonempty; vertex z, ratios, agreement, acceptance and statistics
remain linear. Page 07 and 07b have explicit independent/common banners.
Undefined shape statistics are labeled N/A only in affected bins.
Scan thresholds are 0,2,3,4,5,6,8,10,15,20 cm; shape histograms and metrics
for independent/common samples at all tested thresholds are saved.

### Statistical conventions

Normalize drawing copies to all entries including flow bins, not only
the visible axis range. Ratio errors use marginal binomial errors and
disjoint reference/multi samples; reference-zero bins are omitted.
These approximate errors are not confidence intervals in sparse bins.
Chi2 uses original unweighted counts with flow bins included and common
adjacent-bin pooling across reference/A/B requiring expected counts >=5
for both pairwise tests. If fewer than two usable pooled bins or the ROOT
test is invalid, chi2/NDF is -1 (undefined), not zero; valid=0. ROOT igood
warnings are retained independently. TV uses original binning including
flow bins. Mean/RMS include flow entries. Methods share multi-event
populations, observables are correlated, and the single-vertex sample
is not truth: metrics are descriptive, not proof of vertex correctness.
Do not sum the four chi2 values or treat differences as independent
significance.

## Historical v2 input production documentation

The following records the original v2 behavior, not the current offline
ranking or plot output. Reproduce the old plots using commit
507629b4fa5597071eb24c9494ccc16ba17b8a5c in a separate checkout.

## Objective and baseline

Compare the highest raw track occupancy and closest-to-MBD choices on the
**same pre-vertex-selection event sample**. This is research QA, not a change
to the production event selection or jet-charge definitions.

Baseline: merged `main` at `dca4421`, ana585 tracking input
`ana585_2026p006_v001`, current calorimeter input and default CDB tag
`calo003`. See [production validation](../../scripts/RUN25_PRODUCTION_VALIDATION.md)
for segment mapping and required environment checks.

## v2 collaborator-compatible vertex definitions

Reference: [v22 ana585 macro](https://github.com/Jinglin-liu/analysis/blob/3aeb7a243c4f8b143a5388ac99cb57f569e29f9c/track_EEC/track_calo_QA/macros/full_v22/Fun4All_trackJetEEC_data_ana585.C),
[trackJetEEC selection](https://github.com/Jinglin-liu/analysis/blob/3aeb7a243c4f8b143a5388ac99cb57f569e29f9c/track_EEC/track_calo_QA/src/trackJetEEC.cc#L354-L389),
and [trackCaloQA pre-cut agreement](https://github.com/Jinglin-liu/analysis/blob/3aeb7a243c4f8b143a5388ac99cb57f569e29f9c/track_EEC/track_calo_QA/src/trackCaloQA.cc#L1667-L1786).

GL1 trigger -> TpcConditionsReco -> MbdReco -> non-filtering VertexSelectionQA
-> GlobalVertexReco / VertexSelection -> optional jet/track-calo processing.
TpcConditionsReco is registered after the trigger (before tracking and MBD
processing). It rejects bad GainOK/FieldOK events when conditions are
available; unavailable conditions are allowed by the framework. Check
availability in the summary. QA-only avoids downstream jet reconstruction.

- First finite crossing-0 MBD vertex in map order, then inclusive
  |z_MBD| <= 10 cm; no fallback to another MBD vertex.
- Rank all finite crossing-0 tracking vertices, before tracking-z cut.
  Raw occupancy is SvtxVertex::size_tracks(), not analysis-selected tracks.
- A: unrestricted busiest; B: MBD-closest; C: v22 busiest-near-MBD.
  C starts at B, replaces only for strictly larger occupancy within
  |dz| <= 6 cm, and retains B if none are within the window.
- Rank in ascending z. Exact equal z retains map order (deterministic
  secondary rule; collaborator std::sort does not specify equal-z order).
- All winners require nonzero occupancy and |z_trk| <= 10 cm. B and C also
  require |dz| <= 6 cm. A matches kVtxMostTracks (no distance cut); its
  additional symmetric 6 cm diagnostic is reported separately. No reranking.
- Nominal production stays closest-MBD, with the updated vertex rules.
  Jet/track cuts, jet-charge and event-counting workflows, CDB tag and
  calorimeter input stay unchanged.

## ROOT schema v2

One entry per event reaching QA in
`vertex_selection_qa_RUN_SEGMENT_SKIP.root`, TTree `VertexSelectionQATree`.
**Regenerate into a fresh directory. Never mix v1 and v2 trees.** The reader
rejects pre-v2 trees. Candidate arrays retain original map order.

| Branch | Meaning |
|---|---|
| vertex_qa_version | 2 |
| run, event, event_index | EventHeader identifiers and job-local index |
| tpc_conditions_available | 1 if available, else 0 |
| tpc_gain_ok, tpc_field_ok | 1 for available passing conditions; -1 if unavailable; validator flags a vetoed condition reaching QA |
| finite_mbd_key, finite_mbd_z, finite_mbd_crossing | All finite MBD vertices in map order |
| n_finite_mbd_vertices, n_crossing0_mbd_vertices | Counts of finite MBD and crossing-0 subset |
| has_valid_mbd, mbd_crossing, mbd_z | First finite crossing-0 reference; 0/-1/NaN if none |
| mbd_z_pass | Reference exists and abs(z) <= 10 cm |
| n_tracking_vertices | Non-null tracking vertices |
| n_crossing0_vertices, n_eligible_vertices | All finite crossing-0 tracking vertices (identical in v2) |
| vertex_key, vertex_id, vertex_z, vertex_ntracks | All candidates, including outside-z and empty |
| vertex_delta_z, vertex_abs_delta_z, vertex_within_6cm | Signed/absolute distance and inclusive distance flag; NaN/NaN/-1 if no reference |
| highest_occupancy_index, closest_mbd_index, busiest_near_mbd_index | A/B/C winner indices; -1 if no MBD acceptance or no candidate |
| n_vertices_within_6cm | Inclusive count, -1 when MBD fails |
| n_highest_ties, n_closest_ties, same_vertex | Optimum multiplicities including winner, A/B agreement; 0/0/-1 if no choice |
| highest_occupancy_pass_6cm, closest_mbd_pass_6cm | Distance only, before occupancy and z cuts; -1 if no choice |
| highest_occupancy_accept, closest_mbd_accept, busiest_near_mbd_accept | Full vertex acceptance per v22; -1 if no choice |

Agreement is measured before winner rejection, separately for all (>=1)
and multi (>=2) candidates. Full acceptance also reports the MBD-accepted
denominator, including no-candidate events. Highest-only distance pass is
impossible; full-acceptance differences in either direction are possible.

## Build and quick test (SDCC)

From the repository root:

```bash
source "$HOME/setup_ana585.sh"
cd module
./autogen.sh --prefix="$MYINSTALL"
make -j4 && make install
cd ..

# Ranking-only C++ test (no ROOT/Fun4All dependency).
g++ -std=c++17 -Wall -Wextra -pedantic studies/vertex_selection/testVertexSelectionCandidates.cc -o /tmp/testVertexSelectionCandidates
/tmp/testVertexSelectionCandidates

dst=/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana585_2026p006_v001/DST_TRKR_TRACKS/79528/DST_TRKR_TRACKS_run3pp_ana585_2026p006_v001-00079528-39555.root
test -r "$dst"
out="$PWD/root/vertexqa_v2_ana585_calo003_smoke"
mkdir -p "$out"
bash scripts/runTrackCaloMatch.sh 1000 "$dst" "$out" 0 false unsubtracted false 0.0 true "Jet 10 GeV + MBD NS >= 1" true calo003 true
```

Wrapper arguments 11/12/13 are requireVertexMembership, cdbTag, and
enableVertexSelectionQA respectively. The ROOT macro positions are 12/13/14
because of the extra convertSeeds parameter. The new QA flag defaults false;
QA requires enableEventSelection=true and calorimeter/MBD input. QA-only
mode ignores the nominal membership setting because no jet tree is written.
For single tracking-DST QA-only jobs (including the normal Condor queue
rows), the requested count is an upper limit. The macro reads tree T's
actual entry count before processing and runs at most entries - nSkip.
For example, a 1000-event request on a 991-entry DST plans 991 events.
No queue-list regeneration is needed. Nonpositive requests mean all
remaining entries; empty/invalid skip ranges, unreadable/recovered ROOT
files, nonzero skip/run/end status, and a processed count different from
the planned count still fail. Direct multi-input .list mode retains its
strict status handling because synchronized length cannot be inferred
from one DST. The combined jet-charge event-counting and exit-status workflow is unchanged.
Check the planned/processed log and output counts before accepting a job.

To cross-check against the production path, repeat in a **different** output
directory with wrapper argument 5 (writeJetChargeTree) set true; compare
QA and JetChargeTree event IDs and verify the surviving QA
`vertex_id[closest_mbd_index]`, MBD z, and `n_eligible_vertices` agree with
`selected_vertex_id`, `mbd_vertex_z`, and `n_eligible_track_vertices` in the
jet tree. The count with closest_mbd_accept==1 is the predicted count after
the baseline vertex cuts; downstream failures could further reduce jet-tree
entries. Repeat with QA disabled to check production output invariance.

## Batch jobs

Use a distinct OutDir in `scripts/myCondor_TrackCaloMatch.job`, e.g.
`/sphenix/tg/tg01/jets/jlnliu/VertexSelectionQA/vertexqa_v2`. For the dedicated
study set:

```text
VertexSelectionQA = true
WriteJetChargeTree = false
CdbTag = calo003
```

For simultaneous production/QA, leave WriteJetChargeTree=true. The driver
retains the tracking production/CDB/run output suffixes. Keep the environment,
installed library and checkout fixed until all shared-filesystem jobs finish.

```bash
bash scripts/getFiles.sh 79528 ana585_2026p006_v001
# Group 39 contains tracking segment 39555; choose the desired existing group.
bash scripts/submitCondorTrackCaloMatch.sh --run 79528 --build-tag ana585_2026p006_v001 --group 39
bash scripts/submitCondorTrackCaloMatch.sh --run 79528 --build-tag ana585_2026p006_v001 --group 39 --submit
```

Generate lists only if they do not already exist. Check the preview, worker
logs, holds and job history. Group numbers correspond to the first two
digits of the tracking segment. For group 00, substitute --group 00 only
if that list exists. Do not overwrite prior group outputs.

## Validate and plot

Use a local filename or wildcard restricted to the specific fresh QA output
directory/group. Each matching file is opened and checked for the QA tree
before chaining; empty per-job trees are allowed. The reader checks branch
types for nonempty trees, vector lengths, MBD flags, inclusive cut boundaries,
candidate rankings, tie counts and choice flags by recomputing from the
arrays. Confirm the number of ROOT files and processed entries independently
against the submitted jobs: a glob cannot detect an expected file that was
never produced.

```bash
root -l -b -q 'studies/vertex_selection/validateVertexSelectionQA.C("root/vertexqa_v2_ana585_calo003_smoke/vertex_selection_qa_*.root")'
root -l -b -q 'studies/vertex_selection/plotVertexSelectionQA.C("root/vertexqa_v2_ana585_calo003_smoke/vertex_selection_qa_*.root","studies/vertex_selection/plots/v2_smoke")'
```

Output: 01_vertex_multiplicities.png, 02_choices_all.png,
03_choices_multi.png, 04_agreement_acceptance.png, 05_full_acceptance.png,
06_busiest_near_mbd_all.png, 07_busiest_near_mbd_multi.png, validation_summary.txt,
and vertex_selection_histograms.root. A zero-entry chain or invalid row
fails validation. Small smoke samples may legitimately have zero eligible
or multi-vertex events; agreement is then undefined, not zero percent.

The summary includes A/B and C/B agreement, distance-only pass counts,
full acceptance, zero-occupancy and outside-z winner counts, equal-z cases,
and TPC conditions availability. Also report agreement among multi-vertex
rows without occupancy ties, tie-independent maximum occupancy of the
closest choice, and C/B agreement on common fully accepted events. The
06/07 plots directly compare the collaborator's nominal C to B.
Numeric statistics include plot overflow;
the plotting report records clipped bins.

## Historical v1 SDCC smoke-test evidence (not v2 validation)

Run 79528, ana585 segment 39555, calo003, single tracking DST:
991 input events, 13 scaled GL1 bit-18 passes, 13 QA entries. Both
validation and plotting macros completed with zero validation/schema
failures. All 13 had a unique finite crossing-0 MBD vertex; four passed
the MBD z cut (three single-vertex events, one multi-vertex event).
Both methods chose the same vertex in 4/4 eligible events and 1/1
multi-vertex event; one highest-occupancy exact tie was recorded.
Both passed the 6 cm cut in 4/4 events. This is a smoke test, not a
statistically meaningful comparison of the two physics choices.

The original 1000-event test returned run=-1 after exhausting the
991-entry tracking DST. The event-limit fix subsequently returned status 0 in the user's SDCC test,
and the combined v1 QA/jet-charge run completed. The updated v2 selection,
TPC conditions and schema still require a fresh SDCC test.

## Remaining study constraints

- Validate on SDCC before scaling up. The C++ helper test does not validate
  ROOT/Fun4All I/O or tracking/calo DST synchronization.
- Compare the two candidate choices before 6 cm rejection; do not derive the
  agreement fraction from the post-selection JetChargeTree.
- Preserve the existing MBD calorimeter geometry, exclusive track-to-jet
  matching and both jet-charge definitions. The pp unsubtracted vs Sub1
  decision remains open; QA-only does not depend on either mode.
- Compare trigger cutflow, event identities, MBD-crossing handling and candidate
  eligibility with collaborators before interpreting differences.
- After this study, decide the nominal vertex strategy with collaborators and
  then evaluate charge/track efficiency and systematic effects. No final
  production method switch is implied here (common candidate/cut definitions were aligned in v2).

## Cross-checks before meeting results

- Verify TpcConditionsReco header/library and TPC_CONDITIONS availability
  in the actual ana.585 installation. Compare trigger pass count and QA
  count; confirm conditions and event identities against the collaborator.
- The checked-in [triggerSelector.cc](https://github.com/Jinglin-liu/analysis/blob/3aeb7a243c4f8b143a5388ac99cb57f569e29f9c/track_EEC/src/triggerSelector.cc)
  calls didTriggerFire("Jet 10 GeV") instead of the configured combined
  Jet10+MBD name. Verify the actual installed collaborator library; do not
  change our intended combined trigger based on an unverified runtime.
- Compare the same tracking segments and event identities. The collaborator's
  ana585 list requires matching seed files; our raw vertex QA does not.
- GlobalVertexReco/TowerJetInput can use a different MBD entry in events
  with multiple MBD vertices. For combined output compare jet_vertex_z
  against mbd_vertex_z; this is not a QA-only ranking dependency.
- Later track/jet/DCA/T1 cleanup does not enter raw vertex ranking. Match
  those in the physics-impact study. CDB/calorimeter differences are deferred.

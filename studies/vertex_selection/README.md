# Run25 pp tracking-vertex choice study

## Objective and baseline

Compare the highest raw track occupancy and closest-to-MBD choices on the
**same pre-vertex-selection event sample**. This is research QA, not a change
to the production event selection or jet-charge definitions.

Baseline: merged `main` at `dca4421`, ana585 tracking input
`ana585_2026p006_v001`, current calorimeter input and default CDB tag
`calo003`. See [production validation](../../scripts/RUN25_PRODUCTION_VALIDATION.md)
for segment mapping and required environment checks.

Reference collaborator code (snapshot `3aeb7a243c4f8b143a5388ac99cb57f569e29f9c`):
[Fun4All_trackCaloQA_data.C](https://github.com/Jinglin-liu/analysis/blob/3aeb7a243c4f8b143a5388ac99cb57f569e29f9c/track_EEC/track_calo_QA/macros/Fun4All_trackCaloQA_data.C#L185-L196),
[trackCaloQA.cc](https://github.com/Jinglin-liu/analysis/blob/3aeb7a243c4f8b143a5388ac99cb57f569e29f9c/track_EEC/track_calo_QA/src/trackCaloQA.cc#L1667-L1756),
and [trackJetEEC.cc](https://github.com/Jinglin-liu/analysis/blob/3aeb7a243c4f8b143a5388ac99cb57f569e29f9c/track_EEC/track_calo_QA/src/trackJetEEC.cc#L354-L385).
The study uses their direct access to the MBD/Svtx maps, raw vertex-list
occupancy, two independent rankings and no vertex merging. We deliberately
retain our baseline strict cuts and map iteration order. The collaborator
selects the first finite crossing-0 MBD vertex and can apply the tracking-z
cut after ranking all finite crossing-0 candidates (their sorted-z order also
resolves ties differently); we require a unique finite MBD vertex, save its
crossing for comparison, and rank only candidates already satisfying
`|z_trk| < 10 cm`. No collaborator-specific extra condition, jet, DCA,
track-quality or vertex-merging cut is imported here.

## Event processing

```text
Input DSTs + existing GL1 scaled trigger selection
  -> tracking reconstruction if needed + MbdReco
  -> VertexSelectionQA (writes even events with no usable vertex)
  -> GlobalVertexReco / VertexSelection (current closest choice, |dz| < 6)
  -> calorimeter reconstruction / optional JetChargeTreeMaker and TrackToCalo
```

The QA module is registered **immediately after MbdReco**, before
GlobalVertexReco and VertexSelection. Ordinary event quality failures
always return EVENT_OK. Missing required nodes or failed output creation
are run errors. The study sample includes events that reach this module
after upstream processing and the scaled GL1 trigger; it is **not** a
minimum-bias or untriggered pp sample. If both jet-charge and TrackToCalo
outputs are disabled, QA-only mode ends registration at the QA module and
avoids downstream vertex rejection, tower calibration, projection and jets.

### Candidate definitions

- MBD reference: exactly one finite MBD vertex, then strict |z_MBD| < 10 cm.
  MBD crossing is recorded but not used as an additional cut.
- Eligible tracking candidates: crossing 0, finite z, strict |z_trk| < 10 cm.
  Record the full set even in events failing MBD acceptance.
- Highest occupancy: largest `SvtxVertex::size_tracks()` (raw vertex-list
  size, **not** accepted jet-charge tracks).
- Closest MBD: smallest |z_trk - z_MBD|.
- Both choices rank the **full eligible set before** the strict |dz| < 6 cm
  requirement. Both ties retain the first SvtxVertexMap entry, independently;
  exact ties are counted. No vertex merging or DCA reassociation.
- Optional third candidate: highest occupancy among candidates satisfying
  |dz| < 6 cm, for an offline comparison of a near-MBD occupancy strategy.

## ROOT schema

One entry per event reaching QA, in
`vertex_selection_qa_RUN_SEGMENT_SKIP.root`, TTree `VertexSelectionQATree`.

| Branch | Meaning |
|---|---|
| run, event, event_index | EventHeader run/event; job-local index |
| n_finite_mbd_vertices, n_crossing0_mbd_vertices | Finite MBD vertices, and finite crossing-0 subset |
| has_valid_mbd | 1 exactly one finite MBD vertex (before z cut), else 0 |
| mbd_z, mbd_crossing | Unique finite MBD z and crossing; NaN/-1 if unavailable |
| mbd_z_pass | Unique finite MBD and strict abs(z) < 10 cm |
| n_tracking_vertices | Non-null tracking vertices |
| n_crossing0_vertices | Finite crossing-0 tracking vertices before tracking-z cut |
| n_eligible_vertices | Crossing-0 finite tracking vertices with abs(z) < 10 cm |
| vertex_key, vertex_id | Map key and object ID for each eligible vertex |
| vertex_z, vertex_ntracks | Eligible vertex position and raw occupancy |
| vertex_delta_z, vertex_abs_delta_z | Signed z_trk - z_MBD and absolute difference; NaN without unique finite MBD |
| vertex_within_6cm | 1 strict abs(dz) < 6, 0 fails, -1 without unique finite MBD |
| highest_occupancy_index, closest_mbd_index | Index into candidate arrays (not ID); -1 when no accepted MBD or no candidate |
| highest_within_6cm_index | Busiest eligible candidate within 6 cm; -1 if absent |
| n_vertices_within_6cm | Candidate count within 6 cm; -1 when MBD z acceptance fails |
| n_highest_ties, n_closest_ties | Number sharing the optimum, including winner (0 when undefined) |
| same_vertex | 1 same index, 0 different, -1 undefined |
| highest_occupancy_pass_6cm, closest_mbd_pass_6cm | 1 passes, 0 fails, -1 undefined |

For example, `vertex_id[highest_occupancy_index]` is the highest-occupancy
vertex's object ID, when that index is nonnegative. The indices are stored
instead of duplicated candidate z, occupancy and distance scalars to keep
the tree compact. All lengths are equal to n_eligible_vertices.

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
out="$PWD/root/vertexqa_ana585_calo003_smoke"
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
from one DST. The normal combined jet-charge workflow is unchanged.
Check the planned/processed log and output counts before accepting a job.

To cross-check against the production path, repeat in a **different** output
directory with wrapper argument 5 (writeJetChargeTree) set true; compare
QA and JetChargeTree event IDs and verify the surviving QA
`vertex_id[closest_mbd_index]`, MBD z, and `n_eligible_vertices` agree with
`selected_vertex_id`, `mbd_vertex_z`, and `n_eligible_track_vertices` in the
jet tree. The count with closest_mbd_pass_6cm==1 is the predicted count after
the baseline vertex cuts; downstream failures could further reduce jet-tree
entries. Repeat with QA disabled to check production output invariance.

## Batch jobs

Use a distinct OutDir in `scripts/myCondor_TrackCaloMatch.job`, e.g.
`/sphenix/tg/tg01/jets/jlnliu/VertexSelectionQA/vertexqa_v1`. For the dedicated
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
types for nonempty trees, vector lengths, MBD flags, strict cut boundaries,
candidate rankings, tie counts and choice flags by recomputing from the
arrays. Confirm the number of ROOT files and processed entries independently
against the submitted jobs: a glob cannot detect an expected file that was
never produced.

```bash
root -l -b -q 'studies/vertex_selection/validateVertexSelectionQA.C("root/vertexqa_ana585_calo003_smoke/vertex_selection_qa_*.root")'
root -l -b -q 'studies/vertex_selection/plotVertexSelectionQA.C("root/vertexqa_ana585_calo003_smoke/vertex_selection_qa_*.root","studies/vertex_selection/plots/smoke")'
```

Output: 01_vertex_multiplicities.png, 02_choices_all.png,
03_choices_multi.png, 04_agreement_acceptance.png, validation_summary.txt,
and vertex_selection_histograms.root. A zero-entry chain or invalid row
fails validation. Small smoke samples may legitimately have zero eligible
or multi-vertex events; agreement is then undefined, not zero percent.

Agreement fractions are N(same choice)/N(eligible events), evaluated once for
all MBD-accepted events with >=1 eligible vertex and once for the subset
with >=2. Record separate acceptance counts for each ranking and their
overlap. Since the closest distance is minimal, a busiest-only 6 cm pass is
impossible; nonzero counts indicate a bug. Raw occupancy overflow is
reported; no event is dropped from the numerical summary because of histogram
axis limits.

## Initial SDCC smoke-test evidence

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
991-entry tracking DST. The event-limit fix above is intended to avoid
this normal exhaustion; its exit status still needs a fresh SDCC test.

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
  production selection change is implied here.

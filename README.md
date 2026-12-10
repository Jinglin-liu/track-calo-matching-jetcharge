# Track-Calo Matching Tutorial for sPHENIX

Hands-on examples for track projection, calorimeter matching, a
KFParticle photon-conversion analysis, and an event-level calorimeter jet-charge
workflow in sPHENIX.

For the active Run25 jet-charge workflow, see
[analysis/README_JET_CHARGE_INPUTS.md](analysis/README_JET_CHARGE_INPUTS.md),
[analysis/README_JET_CHARGE_PLOTTING.md](analysis/README_JET_CHARGE_PLOTTING.md)
(TChain production QA and separate histogram-making/drawing macros),
and [scripts/CONDOR_TRACKCALO_TEST.md](scripts/CONDOR_TRACKCALO_TEST.md).
For ana585 migration, production-specific lists, CDB selection and validation,
see [scripts/RUN25_PRODUCTION_VALIDATION.md](scripts/RUN25_PRODUCTION_VALIDATION.md).
For the optional pre-selection vertex-choice study, see
[studies/vertex_selection/README.md](studies/vertex_selection/README.md).
The TrackToCalo-only examples below document the older teaching workflow;
the current jet-charge Condor examples disable TrackToCalo.

This repository is organized by file purpose rather than by separate
tutorials.  The same matching concepts are demonstrated in two ways:

1. `TrackToCalo` exposes the track-cluster loop directly and writes the
   accepted track-cluster pairs to a ROOT tree.
2. `KFParticle_sPHENIX` uses track-EMCal matching while reconstructing
   `gamma -> e+ e-` candidates.

The existing HTCondor submission workflow is retained so that the example
remains close to the analysis setup from which it was prepared.

## Repository layout

```text
track-calo-matching-tutorial/
├── module/                       # user-written TrackToCalo package
│   ├── TrackToCalo.h/.cc
│   ├── JetChargeTreeMaker.h/.cc
│   ├── VertexSelection.h/.cc
│   ├── VertexSelectionQA.h/.cc
│   ├── VertexSelectionQACandidates.h
│   └── autogen.sh                # configure the module build
├── macro/                        # ROOT/Fun4All macros
│   ├── Fun4All_TrackCaloMatch.C  # direct matching example
│   ├── Fun4All_KFP_Conv.C        # KFParticle conversion workflow
│   └── KFP_selections.C          # KFParticle configuration and cuts
├── analysis/                     # ROOT macros for both tutorial workflows
│   ├── AnalysisUtils.h           # shared plotting and path helpers
│   ├── plot_track_calo.C         # direct TrackCaloTree example
│   ├── plot_conversion.C         # KFParticle conversion diagnostics
│   ├── skimer_eop.C              # compact charge-ordered E/p tree
│   └── plot_eop.C                # E/p comparisons and eta-phi maps
├── studies/vertex_selection/     # pre-selection QA, plotting and tests
│   ├── README.md
│   ├── plotVertexSelectionQA.C
│   └── validateVertexSelectionQA.C
└── scripts/                      # run, input-list, merge, and Condor scripts
    ├── runTrackCaloMatch.sh
    ├── runConvReco.sh
    ├── getFiles.sh
    ├── getFiles_rawhit.sh
    ├── merge_ee_reco.sh / merge_ee_reco_small.sh
    ├── run.sh                    # run the per-run E/p skimmer
    ├── submitCondorJobs.sh
    └── myCondor.job
```

Runtime directories such as `fileLists/`, `root/`, `log/`, and
`analysis/figure/` are created locally and ignored by Git.

## Prerequisites

The examples are intended to run on an sPHENIX analysis node.  You need:

- a working sPHENIX software environment;
- access to the required sPHENIX DSTs and calibration database;
- a writable local installation area, conventionally `${MYINSTALL}`;
- mutually compatible tracking and calorimeter inputs.

The production tags, segment mapping, CDB configuration, projection radius,
and matching cuts in this repository are starting values for the tutorial.
They must be checked when moving to another production.

## Part 1: direct track-EMCal matching

The minimal matching workflow is:

```text
SvtxTrackMap
    -> track quality and cluster-count cuts
    -> CEMC-projected SvtxTrackState
    -> loop over EMCal clusters
    -> delta-phi and delta-z window
    -> TrackCaloTree in a ROOT file
```

Each accepted track-cluster pair becomes one tree entry.  If several clusters
pass for one track, all pairs are saved rather than silently selecting the
first one.  This keeps matching ambiguities visible for later studies; a
physics analysis can subsequently define a best-match rule if needed.

### Build the module

Use the same pinned environment as the interactive/Condor wrapper. The
user-maintained setup file should initialize the compatible sPHENIX build and
local `MYINSTALL`; it is not stored in this repository.

```bash
source "$HOME/setup_ana585.sh"
test -n "$MYINSTALL" && test -n "$OFFLINE_MAIN"

cd module
./autogen.sh --prefix="$MYINSTALL"
make -j4
make install
cd ..
```

The local library builds `TrackToCalo`, `JetChargeTreeMaker`,
`TriggerSelection`, `VertexSelection`, and `VertexSelectionQA`. Rebuild and
install after adding or changing a compiled module or installed header.
Macro and plotting-only edits do not require rebuilding a current library.

### Configure the matching

The final `TrackToCalo` registration block in
`macro/Fun4All_TrackCaloMatch.C` contains the settings students are expected to
inspect:

```cpp
matcher->setEMcalRadius(102.9);  // cm
matcher->setTrackPtLowCut(0.2);  // GeV/c
matcher->setEmcalELowCut(0.2);   // GeV
matcher->setdphicut(0.10);       // rad
matcher->setdzcut(10.0);         // cm
```

The projection and matching modules must use exactly the same CEMC radius.

### Run a short matching job

From the repository root:

```bash
./scripts/runTrackCaloMatch.sh \
  10 \
  fileLists/file_run79516_00.list \
  root \
  0
```

The full current wrapper takes eight arguments:
`NEVENTS INPUT OUTDIR NSKIP WRITE_JET_TREE JET_MODE ENABLE_TRACK_TO_CALO MIN_TOWER_PT`.
The four-argument command above now uses wrapper defaults, which enable
`JetChargeTreeMaker` and `TrackToCalo`, select unsubtracted jets, and use
no additional constituent cut. To run the **TrackToCalo-only** example,
pass `false unsubtracted true 0.0` as arguments 5–8. For current jet-charge
tests, pass `true unsubtracted false 0.5` instead. If enabled, TrackToCalo
writes `track_calo_pairs_RUN_SEGMENT_SKIP.root` with `TrackCaloTree`;
JetChargeTreeMaker now writes `jet_charge_MODE_RUN_SEGMENT_SKIP.root`, containing the `JetChargeTree` TTree. Legacy Run 79516 outputs remain named `jet_charge_inputs_MODE_RUN_SEGMENT_SKIP.root` and contain `JetChargeInputTree`; the histogram maker accepts both formats, and the group-manifest script finds either filename prefix.
For a reproducible Run25 setup, follow the linked jet-charge guide.

The tree stores event identifiers, track ID, `track_momentum`, the projected
`state_position_emcal` and `state_momentum_emcal`, cluster ID/energy and
`cluster_position`, plus `delta_phi`, `delta_z`, and `e_over_p`.
All four position or momentum quantities are stored as `TVector3` branches.
They provide methods such as `X()`, `Y()`, `Z()`, `Perp()`, `Mag()`, `Eta()`,
and `Phi()` without duplicating derived quantities in separate branches.  For
example:

```bash
root -l root/track_calo_pairs_*.root
TrackCaloTree->Draw("delta_z:delta_phi", "", "colz")
```

The main code sections are:

- `TrackToCalo::Init`: creates the ROOT file and `TrackCaloTree`;
- `TrackToCalo::process_event`: performs the matching loop;
- `passesTrackSelection`: applies track requirements;
- the source-local `piRange` helper wraps the angular residual to `[-pi, pi]`;
- `TrackToCalo::End`: writes and closes the ROOT file.

### Inspect the direct matching output

The tutorial analysis macro draws the matching residuals, E/p, charge
dependence, and the number of accepted clusters per track:

```bash
cd analysis
root -l -b -q 'plot_track_calo.C("../root/track_calo_pairs_*.root")'
```

Because every accepted pair is retained, repeated `(run, event_index,
track_id)` values identify matching ambiguity offline.  The example includes
the input-file index in that key so event indices that restart in separate
files are not mixed.

## Part 2: photon conversions with KFParticle

The second example reconstructs

```text
gamma -> e+ e-
```

and applies the track-calo matching implemented in KFParticle:

```text
tracking DST + calorimeter DST
    -> missing tracking reconstruction stages, if needed
    -> Global_Reco
    -> PHActsTrackProjection
    -> CEMC cluster reconstruction
    -> KFParticle gamma -> e+ e-
    -> track-EMCal matching inside KFParticle
    -> KFParticle ROOT output
    -> analysis/*.C
```

### Inspect the KFParticle configuration

The main configuration is in `macro/KFP_selections.C`:

```cpp
bool run_ee_reco = true;
bool get_calo_info = true;
float cemc_proj_radius = 102.9;
std::string ee_decay_descriptor = "[gamma -> e^+ e^-]cc";
```

`reconstruct_ee_mass()` contains the track requirements, track-calo matching
windows, and conversion-candidate selections.  These cuts should be treated as
analysis starting points rather than universal recommendations.

### Create input lists

For a high-level tracking DST, pass the production tag to
`scripts/getFiles.sh` (see the Run25 production guide). The one-argument
legacy ana581 mode is retained:

```bash
./scripts/getFiles.sh 79516
```

This creates lists such as:

```text
fileLists/run79516/file_run79516_00.list
```

Use `scripts/getFiles_rawhit.sh` only if the exercise is intended to start from
raw-hit DSTs.  That route is considerably slower.

### Run a short KFParticle job

Always validate a few events before submitting a campaign:

```bash
./scripts/runConvReco.sh 10 fileLists/file_run79516_00.list root 0
```

The arguments are:

```text
runConvReco.sh NEVENTS INPUT_FILE_OR_LIST OUTPUT_DIRECTORY NSKIP
```

The wrapper supports both interactive use and the original Condor-scratch
workflow.  It retrieves inputs with `getinputfiles.pl` and calls
`Fun4All_KFP_Conv.C`.

### Submit HTCondor jobs

The established submission procedure is preserved:

1. Set the desired runs in `scripts/submitCondorJobs.sh`.
2. Check that the corresponding files exist under `fileLists/`.
3. From the repository root, submit with:

```bash
source scripts/submitCondorJobs.sh
```

The script creates `log/` and `root/`.  KFParticle output is written below
`root/ee_reco/`.

### Merge and inspect the output

Merge a large campaign in batches with:

```bash
./scripts/merge_ee_reco.sh
```

Then make the basic diagnostic plots:

```bash
cd analysis
root -l -b -q 'plot_conversion.C("../root/ee_reco_merged.root")'
```

The first argument of `plot_conversion.C` is the input ROOT file; the default
is `../root/ee_reco_merged.root`.  The optional second argument selects the
output directory.  Output file names do not carry a run-number suffix.  Its
E/p figure charge-orders the two
tracks, overlays e+ in red and e- in blue, performs separate Gaussian fits,
and reports both fitted means and widths on the canvas.
Every output figure uses the common sPHENIX tag defined in
`analysis/AnalysisUtils.h`.  The `p+p` label is enabled by default; commented
`Au+Au` and `O+O` alternatives are kept next to it for a one-line switch.

For the E/p examples, first create a compact charge-ordered tree.  The skimmer
reads the input file name directly; both arguments have the defaults shown
below:

```bash
root -l -b -q \
  'skimer_eop.C("../root/ee_reco_merged.root","../root/ee_reco_skim.root")'
root -l -b -q \
  'plot_eop.C("../root/ee_reco_skim.root")'
```

The original per-run operation is also retained:

```bash
./scripts/merge_ee_reco_small.sh
./scripts/run.sh
```

In this mode `scripts/run.sh` passes `analysis/all_ee_reco_79516.root` and
`root/ee_reco_skim_79516.root` explicitly to the skimmer.  `plot_eop.C`
directly produces the inclusive tracker-calo comparisons, signed E/p eta-phi
maps, and curvature-residual eta-phi maps.

## Matching conventions

The direct tutorial defines

```text
delta_phi = wrap(phi_track_state - phi_cluster)
delta_z   = z_track_state - z_cluster
```

The track state is evaluated at the configured CEMC radius.  The cluster `z`
position is rescaled to that radius before `delta_z` is calculated.

Always inspect the residual distributions versus charge, transverse momentum,
eta, phi, and run before choosing final matching windows.  Asymmetric
`delta_phi` windows may be appropriate when charge bending and the chosen
residual definition are taken into account.

## Input synchronization

Tracking and calorimeter productions may contain different numbers of events
per segment.  `Fun4All_KFP_Conv.C` and `Fun4All_TrackCaloMatch.C` map tracking
segments to calorimeter segments
using `ratio_nCalo_over_nTrkr`.  Verify this value and the event alignment for
the selected production before submitting many jobs.

## Common problems

### A required node is missing

- Missing `SvtxTrackMap`: use a fitted-track DST or run track fitting first.
- Missing `SvtxVertexMap`: verify that the tracking input contains vertices.
- Missing `CLUSTERINFO_CEMC`: check the calo input, calibration, geometry, and
  cluster builder.
- Missing tracker clusters or dE/dx: load a compatible cluster DST or disable
  the corresponding optional KFParticle information.

### The CEMC track state is missing

Not every track reaches the calorimeter.  Also confirm that
`PHActsTrackProjection` is registered before the matching code and that both
modules use the same radius.

### The KFParticle output is empty

Check, in order, the input track map, projected states, track-calo residuals,
track requirements, and candidate mass window.  Start with a small job and
loose diagnostic selections.

## Status

This is a teaching repository rather than a centrally maintained production
package.  Validate the examples against the current sPHENIX release and data
production before using them in a physics result.


## Run25 pp GL1 + MBD/tracking vertex event selection

Enabled by default in `Fun4All_TrackCaloMatch.C` and its wrapper. The optional
ninth wrapper argument toggles `enableEventSelection` (true/false); the tenth
is the exact run-dependent combined GL1 name. Default name is a **candidate**:
`Jet 10 GeV + MBD NS >= 1`. Verify Run 79516's actual name and bit from the
run trigger table before production; unknown names abort the run (no bit-0
fallback). Events must pass the **scaled** combined Jet10 + MBD trigger.

The official `MbdReco` is registered once, before `Global_Reco()`; its
`createNodes()` detects the existing fitted `MbdRawContainer` from
`DST_CALOFITTING` and automatically enables raw-DST processing. We do not
use `DoOnlyFits()`, `SetCalPass(3)`, or a custom MBD reconstruction.
With event selection enabled, TpcConditionsReco runs after the trigger and
before MbdReco. It vetoes bad GainOK/FieldOK when conditions are available.
VertexSelection uses the first finite crossing-0 MBD vertex with |z| <= 10 cm,
ranks all finite crossing-0 tracking vertices by closest MBD distance (ties
in ascending z, then map order), then rejects the chosen vertex if empty,
|z| > 10 cm or |delta z| > 6 cm. No fallback is performed. The 6 cm cut is
not the GlobalVertexReco match. Nominal remains closest-MBD; see v2 study
guide for the alternative methods. Event-counting and track/jet cuts remain
unchanged.

The JetChargeTree now stores `mbd_vertex_z`, `track_vertex_z`,
`vertex_delta_z`, `selected_vertex_id`, `n_eligible_track_vertices`,
`trigger_bit`, and `jet_vertex_z`. With selection on, the legacy
`vertex_z` records selected tracking z; `jet_vertex_z` preserves the
actual jet reconstruction geometry vertex. Track and jet cuts are unchanged.

For jet-charge jobs, `GlobalVertexReco` is configured MBD-only because
`GlobalVertexv4::get_z()` favors SVTX in a combined global vertex. All
unsubtracted tower inputs and the HIJetReco Sub1 inputs explicitly request
`GlobalVertex::MBD`. With event selection enabled, `jet_vertex_z` should
match `mbd_vertex_z` for the usual single-MBD case; multiple MBD entries need an explicit geometry cross-check. The matched jets may change compared with earlier
outputs because their reconstructed tower directions have changed.

The jet-charge tree additionally records diagnostic track membership via
`track_in_selected_vertex` (1 = in the selected `SvtxVertex` track list,
0 = not in it, -1 = no selected vertex), `selected_vertex_ntracks` (raw
vertex track-list size; -1 when unavailable), and
`n_selected_vertex_tracks_passing_cuts` (accepted tracks in that list).
These membership fields do not remove tracks from the saved track arrays
or legacy `jet_charge`. The separate vertex-associated charge below uses
only tracks flagged as members. Membership uses the track map key rather than
`SvtxTrack::get_vertex_id()`, which may be reassigned by global vertex
reconstruction. The existing `track_vertex_id` branch remains unchanged.

### Configurable vertex-associated jet charge

Both definitions share the same calorimeter jets, the same DeltaR < 0.4
nearest-axis assignments, and the same original accepted-track selection:

- `jet_charge`, `jet_charge_numerator`, and `jet_n_matched_tracks`
  **always** include every accepted geometrically matched track, preserving
  their previous meaning.
- `jet_charge_vertex`, `jet_charge_numerator_vertex`, and
  `jet_n_matched_tracks_vertex` use only matched tracks with
  `track_in_selected_vertex == 1`. If the selected vertex exists but has
  no matched tracks, its jet charge is zero. Without a selected vertex,
  charge and numerator are NaN and matched multiplicity is -1.
- `jet_charge_nominal` selects one of these results according to the
  event-level `require_vertex_membership_nominal` branch (0 = all tracks,
  1 = selected-vertex members). Neither flag setting changes `jet_charge`.

In the Run25 macro and wrapper, the default nominal definition is now
**selected-vertex associated** when event selection is on. Both charges are
written regardless of this choice. The optional `requireVertexMembership`
argument is position 11 in `runTrackCaloMatch.sh` and position 12 in the
ROOT macro (which also takes `convertSeeds`), e.g.:

```bash
./scripts/runTrackCaloMatch.sh 100 /sphenix/lustre01/sphnxpro/production/run3pp/physics/ana585_2026p006_v001/DST_TRKR_TRACKS/79528/DST_TRKR_TRACKS_run3pp_ana585_2026p006_v001-00079528-39555.root "$PWD/root/vertexcharge_test" 0 true unsubtracted false 0.0 true "Jet 10 GeV + MBD NS >= 1" true calo003
```

Set wrapper argument 11 to `false` for an all-track nominal charge.
For Condor, change `VertexMembershipNominal = true` to `false` in
`scripts/myCondor_TrackCaloMatch.job`; its explicit environment setting
`TRACKCALO_REQUIRE_VERTEX_MEMBERSHIP` works with `getenv=False`.
Without event selection, choose `false` explicitly because there is
no selected tracking vertex. Use a **new output directory** when testing
this revision to avoid overwriting previous group-00 results.

Test on SDCC:

```bash
./scripts/runTrackCaloMatch.sh 100 fileLists/file_run79516_00_test.list root 0 true unsubtracted false 0.0 true
```

**Not yet validated on Run 79516:** verify GL1 name/bit, reconstructed
MbdVertexMap quality, cutflow agreement, and cross-stream event synchronization.
The analysis rejects events with missing/invalid vertices; no zero-z fallback
or guessed trigger bit is allowed. For a selection-disabled comparison,
set both wrapper arguments 9 and 11 to `false`.

### Optional vertex-selection-method study

`VertexSelectionQA` writes a separate `VertexSelectionQATree` immediately
after `MbdReco` and before `GlobalVertexReco` or `VertexSelection`. It
compares the busiest and MBD-closest candidates **before** the 6 cm cut,
including the zero-candidate population. v2 aligns the nominal closest-MBD
candidate/cut rules with the QA, but does not switch the nominal method or
change jet-charge computation. Enable it with wrapper argument 13 (after `cdbTag`),
macro argument 14, or `VertexSelectionQA = true` in the Condor template.
Setting `WriteJetChargeTree = false` in that template gives a dedicated
vertex-only job. The QA flag remains off by default.
See [the study guide](studies/vertex_selection/README.md) for branches,
production commands, validation, and interpretation.

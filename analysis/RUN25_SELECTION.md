> For the Run25 C0 production, see [RUN25_ANALYSIS.md](RUN25_ANALYSIS.md) for the tagged group driver, integrated validation and merged summaries.

# Z-first raw jet charge pilot

Rebuild the module after changing branches. Use a fresh destination per setting.
No jet-level calibration, timing cut, or detector-eta correction in this pilot.
The two z windows are inclusive 10 cm. Rank crossing-zero tracking candidates
inside the window by raw occupancy (smaller z, then map order for ties).
Reject an empty winner and optionally reject |dz| above the limit. Never rerank.

Condor template settings and corresponding interactive environment variables:

| Condor | Environment | Default |
|---|---|---|
| VertexMethod | TRACKCALO_VERTEX_METHOD | HighestOccupancy or optionally ClosestMBD |
| EnableDeltaZCut | TRACKCALO_DZ_CUT | true |
| DeltaZMax | TRACKCALO_DZ_MAX | 6 cm |
| EnableC0 | TRACKCALO_C0 | true for vertex membership runs |
| EnableT1 | TRACKCALO_T1 | false |
| EnableFractionCuts | TRACKCALO_FRACTIONS | true |

C0 requires membership, crossing zero, absolute XY/Z DCA <= 0.5/0.2 cm
relative to the selected tracking vertex, INTT/MVTX/TPC >= 1/2/25,
quality < 10 and pT > 0.5. Nonfinite DCA fails. C0 off retains legacy track
preselection. T1 requires C0 and a matching DST_TRKR_SEED. The macro looks up
the corresponding basename or accepts TRACKCALO_SEED_FILE for a single DST.
Missing silicon data for C0 tracks aborts T1. Connected groups sharing a seed
or >=2 silicon keys retain the lowest quality number, first in map order on ties.

Track arrays retain baseline diagnostics. Disabled flags are -1. Jet arrays
retain raw pT >=5. Require jet_pass_analysis for physics (raw pT >=10,
|eta| <=0.7, EM and OH fractions strictly between 0.1 and 0.9 and IH <0.5
when enabled). Fractions use component energies over raw jet energy.
Only enabled tracks and eligible jets participate in unique closest matching
with wrapped delta phi and strict R<0.4. With C0 on the matched sample already
requires membership. Use jet_charge_nominal. Inspect JetChargeSelection
in each file. Do not combine different settings.

From the repo root on SDCC:

~~~bash
source "$HOME/setup_ana585.sh"
(cd module && ./autogen.sh --prefix="$MYINSTALL" && make -j4 && make install)
dst=/sphenix/lustre01/sphnxpro/production/run3pp/physics/ana585_2026p006_v001/DST_TRKR_TRACKS/79528/DST_TRKR_TRACKS_run3pp_ana585_2026p006_v001-00079528-39555.root
out="$PWD/root/charge_c0_pilot"
mkdir -p "$out"
bash scripts/runTrackCaloMatch.sh 1000 "$dst" "$out" 0 true unsubtracted false 0.0 true "Jet 10 GeV + MBD NS >= 1" true calo003 false
find "$out" -name 'jet_charge_*.root' -print
~~~

Run ROOT on each output using analysis/validateJetChargeTree.C("path.root").
Check nonzero aggregate statistics, compare event IDs and counts to the offline
z-first A sample with identical dz, and repeat on 81609 before scaling up.
The validator checks recorded memberships and T1 subset consistency. Independent
seed grouping and DST synchronization require the original inputs. The input
manager checks run/event after successful Fun4All synchronization.

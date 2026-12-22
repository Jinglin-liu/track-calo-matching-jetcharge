# Run 79528 selected-tree analysis

Use the local production lists on SDCC. No reconstruction, module build or TTree merge is needed.
From the repository root in Bash:

~~~bash
source "$HOME/setup_ana585.sh"
tag=ana585_2026p006_v001
input=/sphenix/tg/tg01/jets/jlnliu/JetChargeTree/jetcharge_zfirst_C0_raw_v1_${tag}_calo003_run79528
out="$PWD/analysis/plots/run79528_C0_raw_v1"
args=(--run 79528 --build-tag "$tag" --input-dir "$input" --output-dir "$out" --min-jet-pt 10 --max-abs-eta 0.7)
bash analysis/make_jetcharge_groups.sh "${args[@]}" --group 39
root -l -b -q "analysis/draw_jetcharge_histograms.C(\"$out/groups/group_39/jetcharge_histograms.root\",\"$out/pilot39\")"
~~~

Check the pilot statistics and figures, then in the same shell:

~~~bash
bash analysis/make_jetcharge_groups.sh "${args[@]}" --skip-existing &&
root -l -b -q "analysis/merge_jetcharge_histograms.C(\"$out/groups\",\"$out/jetcharge_histograms.root\")" &&
root -l -b -q "analysis/draw_jetcharge_histograms.C(\"$out/jetcharge_histograms.root\",\"$out/figures\")"
~~~

For style changes repeat just the final command. Keep one output directory per
production and cut set. The plan in groups/expected.txt covers every group in
fileLists/TAG/run79528 even for a pilot. Confirm the merged input count against
39,558 and compare entries with the z-first Method A plus 6 cm selection.
Resume checks paths, lists, parameters and analysis code. If input ROOT files
were replaced in place, use --force. Legacy group folders without a plan need
an explicit expected count as the third merge argument.

## Interpretation

The maker validates selected trees while reading them and checks duplicate
run/event pairs. Group files include compact IDs for cross-group checks.
The merger requires uniform production metadata, plotting cuts and QA version.
Original production files do not encode retower settings. Independently check
production provenance. Old trees without jet_pass_analysis keep legacy plots
only. Do not mix schemas.

The original 45 histograms remain. New figures use event, track, jet,
matching and jet_charge folders. Q3, Q5, Q7 and Q10 denote kappa 0.3, 0.5,
0.7 and 1.0. Baseline rematches **all saved tracks**, including nonmembers,
with the original eligible jet pool before offline cuts. This comparison
combines membership and track quality effects. No discarded tracks are restored.
Single and multi refer to the tracking candidates in the z window.
Zero-track jets contribute zero charge and zero momentum fractions.
Overlays use all entries including flow bins for normalization. Moment graphs
show point estimates without uncertainty bars. Empty ratio bins have no
statistical interpretation. The charge asymmetry is (positive-negative)/total.

The merged summaries/ folder has production and validation text files,
selection_cutflow.csv (counts relative to saved tracks, matched relative
to nominal tracks, selected jets relative to saved jets), matching_efficiency.csv
(fraction of selected jets with a track), jet_charge_statistics.csv (unbinned
moments within half-open pT intervals from 10 to 60 GeV/c, population standard
deviation), and histogram_coverage.csv (weighted integrals including flow).
Inclusive distributions retain jets above 60. Blank CSV ratios or moments
mean empty bins. The C0 cutflow assumes C0 enabled and the stored baseline
already requires crossing zero. Trigger and vertex efficiencies need upstream QA.

Standalone test: g++ -std=c++17 analysis/testJetChargeObservables.cc -o /tmp/testJetChargeObservables && /tmp/testJetChargeObservables

#!/usr/bin/env bash
# Submit Run25 TrackCaloMatch jobs from numbered file_run<run>_<NN>.list groups.
# The *_test.list and *_100Test.list files are intentionally excluded.
#
# Preview (safe default):
#   bash scripts/submitCondorTrackCaloMatch.sh --run 79516
# Submit one group:
#   bash scripts/submitCondorTrackCaloMatch.sh --run 79516 --group 00 --submit
# Submit all numbered groups:
#   bash scripts/submitCondorTrackCaloMatch.sh --run 79516 --submit

set -euo pipefail

script_path=$(readlink -f "${BASH_SOURCE[0]}")
script_dir=$(dirname "$script_path")
repo_dir=$(dirname "$script_dir")
submit_file="$script_dir/myCondor_TrackCaloMatch.job"

submit=false
runs=()
groups=()
build_tag=""
cdb_tag=""

usage() {
  cat <<'EOF'
Usage: bash scripts/submitCondorTrackCaloMatch.sh [--run RUN] [--build-tag TAG] [--cdb-tag TAG] [--group NN] [--submit]

Options:
  --run RUN       Run number, repeatable (default: 79516).
  --build-tag TAG Select fileLists/TAG/runRUN (default: legacy fileLists/runRUN).
  --cdb-tag TAG   Override CdbTag in the job template (default: template value).
  --group NN      Two-digit file-list group, repeatable (default: all).
  --submit        Actually submit jobs. Without this: preflight and preview only.
  -h, --help      Show this message.

Only file_run<run>_<NN>.list is accepted, e.g. file_run79516_00.list.
Files such as file_run79516_00_test.list and _100Test.list are excluded.
The .job template controls JetMode, minTowerPt, base OutDir and memory settings.
The driver appends _<tracking tag>_$(CdbTag)_run<run> to OutDir.
Each line in a numbered list is: EVENTS DST_PATH_OR_BASENAME SKIP.
EOF
}

while (($#)); do
  case "$1" in
    --run)
      (($# >= 2)) || { echo "Missing argument for --run" >&2; exit 2; }
      [[ "$2" =~ ^[0-9]{5,8}$ ]] || { echo "Invalid run number: $2" >&2; exit 2; }
      runs+=("$((10#$2))")
      shift 2
      ;;
    --build-tag|--cdb-tag)
      (($# >= 2)) || { echo "Missing argument for $1" >&2; exit 2; }
      [[ "$2" =~ ^[A-Za-z0-9][A-Za-z0-9_.-]*$ ]] || { echo "Invalid tag: $2" >&2; exit 2; }
      if [[ "$1" == --build-tag ]]; then
        build_tag=$2
      else
        cdb_tag=$2
      fi
      shift 2
      ;;
    --group)
      (($# >= 2)) || { echo "Missing argument for --group" >&2; exit 2; }
      [[ "$2" =~ ^[0-9][0-9]$ ]] || { echo "Invalid group (expected NN): $2" >&2; exit 2; }
      groups+=("$2")
      shift 2
      ;;
    --submit)
      submit=true
      shift
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      usage >&2
      exit 2
      ;;
  esac
done

if (("${#runs[@]}" == 0)); then
  runs=(79516)
fi

[[ -f "$submit_file" ]] || { echo "Submit template missing: $submit_file" >&2; exit 1; }
# We submit from the repository root, matching the established workflow.
cd "$repo_dir"

shopt -s nullglob
selected=()
selected_runs=()
selected_tags=()
counts=()
total_jobs=0

for run in "${runs[@]}"; do
  list_dir="$repo_dir/fileLists/run${run}"
  if [[ -n "$build_tag" ]]; then list_dir="$repo_dir/fileLists/${build_tag}/run${run}"; fi
  run_tag=""
  run_stream=""
  [[ -d "$list_dir" ]] || { echo "Input directory missing: $list_dir" >&2; exit 1; }
  # The bracket expression restricts matches to exactly two digits; *_test
  # and *_100Test cannot match even if they exist in the same directory.
  candidates=("$list_dir"/file_run"${run}"_[0-9][0-9].list)
  matched_for_run=0
  for path in "${candidates[@]}"; do
    group=${path##*/}
    group=${group#file_run${run}_}
    group=${group%.list}

    if (("${#groups[@]}" != 0)); then
      include=false
      for wanted in "${groups[@]}"; do
        if [[ "$group" == "$wanted" ]]; then include=true; break; fi
      done
      [[ "$include" == true ]] || continue
    fi

    printf -v padded_run '%08d' "$((10#$run))"
    # Validate filenames, the requested run and production; accept legacy
    # basenames and absolute paths, but do not silently mix streams.
    validation=$(awk -v run="$padded_run" -v wanted="$build_tag" -v group="$group" '
      /^[[:space:]]*($|#)/ { next }
      {
        file=$2
        sub(/^.*\//, "", file)
        valid=(NF==3 && $1 ~ /^[0-9]+$/ && $1+0>0 &&
          $3 ~ /^[0-9]+$/ &&
          ($2==file || substr($2,1,1)=="/") &&
          file ~ /^DST_TRKR_[A-Z0-9_]+_run[0-9]+(pp|auau)_[A-Za-z0-9_]+-[0-9]+-[0-9]+[.]root$/)
        prefix=file
        sub(/-[0-9]+-[0-9]+[.]root$/, "", prefix)
        tag=prefix
        sub(/^.*_run[0-9]+(pp|auau)_/, "", tag)
        segment=file
        sub(/^.*-/, "", segment)
        sub(/[.]root$/, "", segment)
        if (!valid || length(segment)!=5 || substr(segment,1,2)!=group ||
            file !~ ("-" run "-" segment "[.]root$") ||
            (wanted!="" && tag!=wanted) ||
            (n>0 && (tag!=firsttag || prefix!=firstprefix)) ||
            seen[file SUBSEP $3]++) {
          printf "Invalid, mixed or duplicate queue row %s:%d: %s\n", FILENAME, FNR, $0 > "/dev/stderr"
          errors++
        } else {
          firsttag=tag
          firstprefix=prefix
          n++
        }
      }
      END {
        if (n==0) { print "Input file list is empty" > "/dev/stderr"; errors++ }
        if (errors) exit 1
        print n, firsttag, firstprefix
      }
    ' "$path") || exit 1
    read -r job_count list_tag list_stream <<< "$validation"
    if [[ -n "$run_tag" && ( "$run_tag" != "$list_tag" || "$run_stream" != "$list_stream" ) ]]; then
      echo "Mixed tracking productions or DST types for run $run" >&2
      exit 1
    fi
    run_tag=$list_tag
    run_stream=$list_stream

    selected+=("$path")
    selected_runs+=("$run")
    selected_tags+=("$list_tag")
    counts+=("$job_count")
    ((total_jobs += job_count))
    ((matched_for_run += 1))
  done

  if ((matched_for_run == 0)); then
    echo "No numbered input lists for run $run (or chosen groups)." >&2
    exit 1
  fi
done

# Don't modify the tracked submit template: make a temporary copy with
# run-specific OutDir and the selected input list.
temp_job=$(mktemp "${TMPDIR:-/tmp}/trackcalomatch_submit.XXXXXXXX.job")
trap 'rm -f "$temp_job"' EXIT

make_submit_file() {
  local input_list=$1
  local run=$2
  local tag=$3

  # Only the temporary submit description is changed. Every group of the
  # same run shares one output directory, while different runs are separate.
  awk -v input_list="$input_list" -v run="$run" -v tag="$tag" -v cdb="$cdb_tag" -v repo="$repo_dir" '
    tolower($0) ~ /^[[:space:]]*outdir[[:space:]]*=/ {
      sub(/[[:space:]]*$/, "", $0)
      print $0 "_" tag "_$(CdbTag)_run" run
      found_outdir++
      next
    }
    tolower($0) ~ /^[[:space:]]*repodir[[:space:]]*=/ {
      print "RepoDir = " repo
      found_repo++
      next
    }
    tolower($0) ~ /^[[:space:]]*cdbtag[[:space:]]*=/ {
      if (cdb!="") print "CdbTag = " cdb
      else print
      found_cdb++
      next
    }
    tolower($0) ~ /^[[:space:]]*queue[[:space:]]+events,file,skip[[:space:]]+from[[:space:]]/ {
      print "queue events,file,skip from " input_list
      found_queue++
      next
    }
    { print }
    END {
      if (found_outdir != 1 || found_queue != 1 || found_repo != 1 || found_cdb != 1) {
        print "Expected exactly one OutDir, RepoDir, CdbTag and queue line" > "/dev/stderr"
        exit 1
      }
    }
  ' "$submit_file" > "$temp_job"
}

# Preflight the submit-file template before any jobs are submitted.
make_submit_file "${selected[0]}" "${selected_runs[0]}" "${selected_tags[0]}"
echo "Submit template: $submit_file"
echo "Run(s): ${runs[*]}"
echo "Tracking production: ${build_tag:-inferred from legacy lists}"
echo "Groups: ${#selected[@]}"
echo "Total Condor jobs (queue rows): $total_jobs"
echo "Settings from submit template (OutDir is a base path):"
grep -Ei '^[[:space:]]*(JetMode|minTowerPt|CdbTag|VertexSelectionQA|WriteJetChargeTree|OutDir|RepoDir|arguments)[[:space:]]*=' "$temp_job" || true
for i in "${!selected[@]}"; do
  echo "  Run ${selected_runs[i]}, ${selected[i]##*/} (${selected_tags[i]}): ${counts[i]} jobs"
done

if [[ "$submit" != true ]]; then
  echo
  echo "PREVIEW ONLY: no jobs submitted. Add --submit to launch."
  exit 0
fi

command -v condor_submit >/dev/null || {
  echo "condor_submit not available; run this on an HTCondor submit host." >&2
  exit 1
}

# The template uses shared log/root paths and /tmp/<user> for event logs.
mkdir -p "$repo_dir/log" "$repo_dir/root" "/tmp/$(id -un)"
echo "Submitting ${#selected[@]} groups ($total_jobs jobs)."
for i in "${!selected[@]}"; do
  make_submit_file "${selected[i]}" "${selected_runs[i]}" "${selected_tags[i]}"
  echo "Submitting Run ${selected_runs[i]}, ${selected[i]##*/} (${counts[i]} jobs)"
  condor_submit "$temp_job"
done
echo "Submission complete; check with: condor_q -nobatch"

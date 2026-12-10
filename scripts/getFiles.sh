#!/bin/bash
# Generate three-column TrackCaloMatch queue lists from existing tracking DSTs.
set -euo pipefail
shopt -s nullglob
export LC_ALL=C

script_dir=$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")
repo_dir=$(dirname "$script_dir")
cd "$repo_dir"

usage() {
  echo "Usage: $0 RUN [BUILD_TAG [DST_TYPE [RUN_SPECIES]]]"
  echo "Explicit tags use fileLists/BUILD_TAG/runRUN; RUN alone retains the legacy list directory and ana581 default."
  echo "Optional environment: TRACKCALO_DST_BASE, TRACKCALO_EVENTS_PER_FILE, TRACKCALO_EVENTS_PER_JOB."
}
if [[ ${1:-} == -h || ${1:-} == --help ]]; then usage; exit 0; fi
if (($# < 1 || $# > 4)); then usage >&2; exit 2; fi
run=$1
buildTag=${2:-ana581_2026p005_v001}
dstType=${3:-DST_TRKR_TRACKS}
runSpecies=${4:-run3pp}
[[ "$run" =~ ^[0-9]{5,8}$ ]] || { echo "Invalid run: $run" >&2; exit 2; }
[[ "$buildTag" =~ ^[A-Za-z0-9][A-Za-z0-9_]*$ && "$dstType" =~ ^DST_TRKR_[A-Z0-9_]+$ && "$runSpecies" =~ ^(run2pp|run3pp|run3auau)$ ]] || { echo "Invalid production, DST type or run species" >&2; exit 2; }
run=$((10#$run))
printf -v paddedRun "%08d" "$run"
runStart=$((run / 100 * 100))
printf -v runRange "run_%08d_%08d" "$runStart" "$((runStart + 100))"
baseDir="${TRACKCALO_DST_BASE:-/sphenix/lustre01/sphnxpro/production}/${runSpecies}/physics/${buildTag}/${dstType}"
[[ "$baseDir" == /* && "$baseDir" != *[[:space:]]* ]] || { echo "DST base must be an absolute path without whitespace" >&2; exit 2; }
fileHeader="${dstType}_${runSpecies}_${buildTag}-${paddedRun}-"

printf "Run:        %s\nProduction: %s\nDST type:   %s\n\n" "$run" "$buildTag" "$dstType"
echo "Searching for DST files..."

# Prefer the per-run layout, but do not assume a layout from the ANA number.
candidates=("$baseDir/$run" "$baseDir/$runRange" "$baseDir/$runRange/dst")
files=()
directory=""
for candidate in "${candidates[@]}"; do
  [[ -d "$candidate" ]] || continue
  echo "  Checking: $candidate"
  matches=()
  for f in "$candidate"/"$fileHeader"[0-9][0-9][0-9][0-9][0-9].root; do
    [[ -f "$f" ]] && matches+=("$f")
  done
  if ((${#matches[@]})); then
    if ((${#files[@]})); then
      echo "ERROR: Matching DSTs exist in multiple layouts ($directory and $candidate); refusing ambiguous input." >&2
      exit 1
    fi
    directory=$candidate
    files=("${matches[@]}")
  fi
done
if ((${#files[@]} == 0)); then
  echo "ERROR: No matching DST files found; checked:" >&2
  printf "  %s\n" "${candidates[@]}" >&2
  exit 1
fi

case "$directory" in
  "$baseDir/$run") layout="per-run" ;;
  "$baseDir/$runRange") layout="run-range" ;;
  *) layout="run-range/dst" ;;
esac
echo "Detected directory layout: $layout"
echo "Directory: $directory"
echo "Found ${#files[@]} DST files."

# Preserve the existing 1000-event configuration unless explicitly overridden.
# These are processing limits, not measured ROOT entry counts.
nTotal=${TRACKCALO_EVENTS_PER_FILE:-1000}
nEvents=${TRACKCALO_EVENTS_PER_JOB:-1000}
[[ "$nTotal" =~ ^[1-9][0-9]*$ && "$nEvents" =~ ^[1-9][0-9]*$ ]] || { echo "Event counts must be positive integers" >&2; exit 2; }
outDir="fileLists/${buildTag}/run${run}"
if (($# == 1)); then outDir="fileLists/run${run}"; fi
mkdir -p "$outDir"
existing=("$outDir"/file_run"${run}"_[0-9][0-9].list)
if ((${#existing[@]})); then
  echo "ERROR: Numbered lists already exist in $outDir; archive them before regenerating." >&2
  exit 1
fi

# The glob is sorted (LC_ALL=C), so each existing group is contiguous.
totalGroups=0
previousGroup=""
for filepath in "${files[@]}"; do
  filename=${filepath##*/}
  segment=${filename#"$fileHeader"}
  group=${segment:0:2}
  if [[ "$group" != "$previousGroup" ]]; then
    ((totalGroups+=1))
    previousGroup=$group
  fi
done

echo
echo "Generating file lists..."

# Write to a temporary directory, then publish completed groups.
stage=$(mktemp -d "$outDir/.getFiles.XXXXXXXX")
trap 'rm -rf "$stage"' EXIT
jobs=0
groupIndex=0
previousGroup=""
for filepath in "${files[@]}"; do
  filename=${filepath##*/}
  segment=${filename#"$fileHeader"}
  segment=${segment%.root}
  group=${segment:0:2}
  if [[ "$group" != "$previousGroup" ]]; then
    ((groupIndex+=1))
    printf "[%3d/%d] Writing file_run%s_%s.list\n" "$groupIndex" "$totalGroups" "$run" "$group"
    previousGroup=$group
  fi
  for ((skip=0; skip<nTotal; skip+=nEvents)); do
    count=$nEvents
    if ((skip+count>nTotal)); then count=$((nTotal-skip)); fi
    printf "%s %s %s\n" "$count" "$filepath" "$skip" >> "$stage/file_run${run}_${group}.list"
    ((jobs+=1))
  done
done
for list in "$stage"/*.list; do
  # Do not overwrite if another invocation created a list concurrently.
  ln "$list" "$outDir/${list##*/}"
done
printf "\nFile list generation complete.\nTotal DST files: %s\nTotal jobs:      %s\nTotal groups:    %s\nOutput: %s/\n" "${#files[@]}" "$jobs" "$totalGroups" "$outDir"

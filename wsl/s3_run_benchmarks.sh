#!/usr/bin/env bash
# =============================================================================
# s3_run_benchmarks.sh  --  Stage 3: run all validation cases, several at once.
#
# From Windows, in the project folder:
#     wsl -d Ubuntu-24.04 bash wsl/s3_run_benchmarks.sh            (all 15 cases)
#     wsl -d Ubuntu-24.04 bash wsl/s3_run_benchmarks.sh cavity     (only names containing "cavity")
#
# Each case runs on ONE core; up to N cases run at the same time, where
# N = 6 by default (set e.g. N=3 in front of the command to use fewer:
#     wsl -d Ubuntu-24.04 bash -c "N=3 bash wsl/s3_run_benchmarks.sh").
# The longest cases (cells x expected iterations) are started first, so the
# run finishes sooner.
#
# Run time on the author's laptop: about 20-30 minutes for all 15 cases
# (see the table printed by scripts/s3_01_make_benchmarks.py).
# =============================================================================

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
FILTER="${1:-}"
N="${N:-6}"

if [ -z "${WM_PROJECT_DIR:-}" ]; then
    for rc in /usr/lib/openfoam/openfoam*/etc/bashrc /opt/openfoam*/etc/bashrc \
              /usr/share/openfoam/etc/bashrc; do
        if [ -f "$rc" ]; then
            # shellcheck disable=SC1090
            source "$rc" > /dev/null 2>&1
            break
        fi
    done
fi
if ! command -v buoyantSimpleFoam > /dev/null 2>&1; then
    echo "ERROR: OpenFOAM not found. Run: wsl -d Ubuntu-24.04 bash wsl/install_openfoam.sh"
    exit 1
fi

# The project path contains spaces ("Bernard Frimpong", "PUBLICATIONS ARTICLES"),
# so the case list is kept one folder per line and never split on spaces.
mapfile -t cases < <(ls -d "$PROJECT_DIR"/cases/s3_*"$FILTER"* 2> /dev/null)
if [ "${#cases[@]}" -eq 0 ]; then
    echo "ERROR: no Stage 3 cases found. Run first (Windows): python scripts/s3_01_make_benchmarks.py"
    exit 1
fi

# Longest first: sort by cells x expected iterations from each case_info.json
ordered=$(for c in "${cases[@]}"; do
    n=$(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); m=d['mesh']; \
print(sum(m['nx'][i]*m['ny'][j] for i,j in m['active']) * d['expected_iter'])" "$c/case_info.json")
    printf '%s\t%s\n' "$n" "$c"
done | sort -rn | cut -f2-)

echo "Running $(echo "$ordered" | wc -l) case(s), $N at a time, OpenFOAM ${WM_PROJECT_VERSION:-?}"
start=$(date +%s)
# xargs -d "\n" -I{} takes one whole line (one folder, spaces included) per run
echo "$ordered" | xargs -d '\n' -P "$N" -I{} bash "$PROJECT_DIR/wsl/s3_run_one_case.sh" "{}"
echo "All cases finished in $(( ($(date +%s) - start) / 60 )) min."
echo "Now run (Windows): python scripts/s3_02_analyse_benchmarks.py"

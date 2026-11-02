#!/usr/bin/env bash
# =============================================================================
# s5b_run_cases.sh  --  Stage 5b: run the cases of the second part of the
# design study.
#
# From Windows, in the project folder (AFTER Stage 5a has been run):
#     wsl -d Ubuntu-24.04 bash wsl/s5b_run_cases.sh          (all Stage 5b cases)
#     wsl -d Ubuntu-24.04 bash wsl/s5b_run_cases.sh jet      (names containing "jet")
#
# 1. The steady cases (tile layouts, SST, the lumped racks of the measured
#    room) run up to N at a time (N = 2 by default), longest first, each with
#    wsl/s4_run_room.sh, the Stage 4 run script.
# 2. Then the two cooling-unit failure cases. Each starts from the final
#    fields of a Stage 5a run (s5a_base or s5a_cac, still in ~/dc_cfd_runs from
#    Stage 5a): if that run was split over several cores its last time is first
#    put back together (reconstructPar), then wsl/s5b_start_from_run.py copies
#    its fields into the failure case, which is then run like the others.
# The results go to results/stage5b/runs/<case>/.
# Run time: printed by scripts/s5b_01_make_cases.py before you start.
# =============================================================================

PROJECT_DIR="$(cd "$(dirname "$0")/.." && pwd)"
FILTER="${1:-}"
N="${N:-2}"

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
if ! command -v buoyantPimpleFoam > /dev/null 2>&1; then
    echo "ERROR: OpenFOAM not found. Run: wsl -d Ubuntu-24.04 bash wsl/install_openfoam.sh"
    exit 1
fi

# The project path contains spaces, so the case lists are kept one folder per line.
mapfile -t cases < <(ls -d "$PROJECT_DIR"/cases/s5b_*"$FILTER"* 2> /dev/null)
if [ "${#cases[@]}" -eq 0 ]; then
    echo "ERROR: no Stage 5b cases found. Run first (Windows): python scripts/s5b_01_make_cases.py"
    exit 1
fi
steady=(); fail=()
for c in "${cases[@]}"; do
    if grep -q '"start_from"' "$c/case_info.json"; then fail+=("$c"); else steady+=("$c"); fi
done

start=$(date +%s)
# ---- 1. Steady cases, longest (cells x expected steps) first -------------------
if [ "${#steady[@]}" -gt 0 ]; then
    ordered=$(for c in "${steady[@]}"; do
        n=$(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); \
print(int(d['n_cells'] * d['expected_steps']))" "$c/case_info.json")
        printf '%s\t%s\n' "$n" "$c"
    done | sort -rn | cut -f2-)
    echo "Running $(echo "$ordered" | wc -l) steady case(s), $N at a time, OpenFOAM ${WM_PROJECT_VERSION:-?}"
    echo "$ordered" | xargs -d '\n' -P "$N" -I{} bash "$PROJECT_DIR/wsl/s4_run_room.sh" "{}"
fi

# ---- 2. Failure cases: start each from the end of its Stage 5a run --------------
ready=()
for c in "${fail[@]}"; do
    base=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['variant']['start_from'])" "$c/case_info.json")
    BRUN="$HOME/dc_cfd_runs/$base"
    if [ ! -d "$BRUN" ]; then
        echo "SKIPPED $(basename "$c"): the Stage 5a run $base is not in ~/dc_cfd_runs."
        echo "        Run it first:  wsl -d Ubuntu-24.04 bash wsl/s4_run_room.sh cases/$base"
        continue
    fi
    if [ -d "$BRUN/processor0" ]; then
        (cd "$BRUN" && reconstructPar -latestTime > log.reconstructLatest 2>&1)
    fi
    if python3 "$PROJECT_DIR/wsl/s5b_start_from_run.py" "$BRUN" "$c"; then
        ready+=("$c")
    else
        echo "SKIPPED $(basename "$c"): could not copy the fields of $base"
    fi
done
if [ "${#ready[@]}" -gt 0 ]; then
    echo "Running ${#ready[@]} failure case(s), $N at a time"
    printf '%s\n' "${ready[@]}" | xargs -d '\n' -P "$N" -I{} bash "$PROJECT_DIR/wsl/s4_run_room.sh" "{}"
fi
echo "All cases finished in $(( ($(date +%s) - start) / 60 )) min."
echo "Now run (Windows): python scripts/s5b_02_tracer.py, then python scripts/s5b_03_analyse.py"

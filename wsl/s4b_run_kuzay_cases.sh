#!/usr/bin/env bash
# =============================================================================
# s4b_run_kuzay_cases.sh  --  Stage 4b: run the cases of the measured data
# centre (Kuzay et al. 2022), several at once.
#
# From Windows, in the project folder:
#     wsl -d Ubuntu-24.04 bash wsl/s4b_run_kuzay_cases.sh          (all Stage 4b cases)
#     wsl -d Ubuntu-24.04 bash wsl/s4b_run_kuzay_cases.sh h10cm    (names containing "h10cm")
#
# Each case runs on the number of cores in its case_info.json (6 for the 5 cm
# cases, 2 for the 10 cm ones); up to N cases at a time (N = 2 by default, so
# at most 12 cores are busy; set e.g. wsl -d Ubuntu-24.04 bash -c "N=1 bash wsl/s4b_run_kuzay_cases.sh").
# The longest cases (cells x expected time steps) start first. Every case is
# run by wsl/s4_run_room.sh, the Stage 4 run script; the results go to
# results/stage4b/runs/<case>/.
# Run time: printed by scripts/s4b_03_make_kuzay_cases.py before you start.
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

# The project path contains spaces, so the case list is kept one folder per line.
mapfile -t cases < <(ls -d "$PROJECT_DIR"/cases/s4b_*"$FILTER"* 2> /dev/null)
if [ "${#cases[@]}" -eq 0 ]; then
    echo "ERROR: no Stage 4b cases found. Run first (Windows): python scripts/s4b_03_make_kuzay_cases.py"
    exit 1
fi

ordered=$(for c in "${cases[@]}"; do
    n=$(python3 -c "import json,sys; d=json.load(open(sys.argv[1])); \
print(int(d['n_cells'] * d['expected_steps']))" "$c/case_info.json")
    printf '%s\t%s\n' "$n" "$c"
done | sort -rn | cut -f2-)

echo "Running $(echo "$ordered" | wc -l) case(s), $N at a time, OpenFOAM ${WM_PROJECT_VERSION:-?}"
start=$(date +%s)
echo "$ordered" | xargs -d '\n' -P "$N" -I{} bash "$PROJECT_DIR/wsl/s4_run_room.sh" "{}"
echo "All cases finished in $(( ($(date +%s) - start) / 60 )) min."
echo "Now run (Windows): python scripts/s4b_04_analyse_kuzay.py"

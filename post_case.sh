#!/usr/bin/env bash
# Post-process a run of run_case.sh, inside the container, apart from SPEED:
#
#     bash post_case.sh RUN_DIR [STEP ...]
#     bash post_case.sh output/rialba_ttb_nb/23693063 monitors surface archive
#
# Steps, in the order given (default: monitors surface):
#   monitors       the monitored points, one text file each (monitors.py), in monitors/
#   surface        the fields on the free surface (surface.py), in surface/, log surface.log
#   movie:FIELD    the movie of FIELD (Disp_x ... Vel_z, see movie/speed_movie.py), high
#                  quality, in movie_FIELD/, log movie_FIELD.log; the scene is
#                  SPEED_MOVIE (default scene), relative to the repository
#   movie:FIELD:train  the same movie without the field on the terrain: the train,
#                  and FIELD at the towers in the plot; in movie_FIELD_train/
#   archive        RUN_DIR packed in RUN_DIR.tar.zst, zstd on all the cores
#
# Each step appends a line to RUN_DIR/run_info.txt with what it made and how
# long it took. A failed step is reported there and the next ones still run;
# the exit status is that of the first failure.
# apptainer/submit_slurm.sh runs it in a one-node job after SPEED's when
# SPEED_POST lists the steps, so that the nodes of the SPEED job are not held
# for it: a run on many nodes would otherwise keep all of them for hours of
# single-node work.

set -uo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
if [ $# -lt 1 ] || [ ! -d "$1" ]; then
    echo "usage: bash post_case.sh RUN_DIR [monitors] [surface] [movie:FIELD[:train] ...] [archive]" >&2
    exit 1
fi
run_dir=$(cd "$1" && pwd)
shift
steps=("$@")
[ ${#steps[@]} -eq 0 ] && steps=(monitors surface)
cd "${run_dir}"
echo "post:      ${steps[*]} on $(hostname), $(date '+%F %T')" | tee -a run_info.txt
status=0

fail() {  # step, log file: report the failure and remember it
    echo "$1: FAILED after $(( $(date +%s) - started ))s, last lines of $2:" | tee -a run_info.txt >&2
    tail -n 5 "$2" 2>/dev/null | tee -a run_info.txt >&2
    [ "${status}" -eq 0 ] && status=1
}

for step in "${steps[@]}"; do
    started=$(date +%s)
    case "${step}" in
        monitors)
            if [ ! -d MONITOR ]; then
                echo "monitors:  no MONITOR folder: SPEED.input has no MLST" | tee -a run_info.txt
            elif python3 "${here}/monitors.py" "${run_dir}" > monitors.log 2>&1; then
                echo "monitors:  $(grep -c '^wrote' monitors.log) points in ${run_dir}/monitors," \
                    "$(( $(date +%s) - started ))s $(grep -o 'MISSING.*' monitors.log || true)" | tee -a run_info.txt
            else
                fail monitors monitors.log
            fi ;;
        surface)
            if python3 "${here}/surface.py" "${run_dir}" > surface.log 2>&1; then
                echo "surface:   ${run_dir}/surface, $(( $(date +%s) - started ))s;" \
                    "$(grep -m1 'free surface:' surface.log | cut -c11-)" | tee -a run_info.txt
                grep 'over the run:' surface.log | cut -c11- | sed 's/^/           /' | tee -a run_info.txt || true
            else
                fail surface surface.log
            fi ;;
        movie:*)
            spec=${step#movie:}  # FIELD or FIELD:train
            field=${spec%%:*}
            extra=()
            [ "${spec}" != "${field}" ] && extra=("${spec#*:}")
            scene="${SPEED_MOVIE:-scene}"
            [[ "${scene}" = /* ]] || scene="${here}/${scene}"
            out="movie_${spec//:/_}"
            if python3 "${here}/movie/speed_movie.py" "${run_dir}" "${scene}" "${run_dir}/${out}" high "${field}" \
                    "${extra[@]}" > "${out}.log" 2>&1; then
                video=$(ls "${out}"/speed_high_*.mp4)
                echo "movie:     ${video} ($(du -h "${video}" | cut -f1), $(( $(date +%s) - started ))s), scene ${scene}" \
                    | tee -a run_info.txt
                rm -r "${out}/frames"
            else
                fail "movie ${spec}" "${out}.log"
            fi ;;
        archive)
            archive="${run_dir}.tar.zst"
            if tar -I 'zstd -T0' -cf "${archive}" -C "$(dirname "${run_dir}")" "$(basename "${run_dir}")" 2> archive.log; then
                size=$(du -sk "${run_dir}" | cut -f1)
                packed=$(du -k "${archive}" | cut -f1)
                echo "archive:   ${archive} ($(du -h "${archive}" | cut -f1) from $(du -sh "${run_dir}" | cut -f1)," \
                    "ratio $(awk -v a="${size}" -v b="${packed}" 'BEGIN { printf "%.2f", a / b }')," \
                    "$(( $(date +%s) - started ))s)" | tee -a run_info.txt
            else
                fail archive archive.log
            fi ;;
        *)
            echo "post:      unknown step '${step}': monitors, surface, movie:FIELD[:train] or archive" | tee -a run_info.txt >&2
            [ "${status}" -eq 0 ] && status=1 ;;
    esac
done
echo "post:      done $(date '+%F %T'), exit ${status}" | tee -a run_info.txt
exit "${status}"

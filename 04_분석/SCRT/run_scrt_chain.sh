#!/bin/bash
# Part of the public analysis code for scrub typhus notifications in Korean districts, 2011-2025 (MIT licence). Inputs are read from environment variables; see README.md.
source ${ST_PROJECT}/env.sh
T=SCRT; RS="$SC/rslot.sh"; RCLOG="$L/run_scrt_rc.log"; LG="$L/logs"; mkdir -p "$LG"
export TAG=$T ST_VER=std3 ST_THREADS=1 ST_GRAPH="$L/graph_593.graph" SK_RSLOTS=1 FOCAL=forest_land_share
rcl(){ echo "$(date '+%F %T') rc=$2 $1" >> "$RCLOG"; }
gw(){ while [ $(pgrep -f "lib/R/bin/exec/R" | wc -l) -ge 12 ]; do sleep 60; done; }
R1(){ local nm="$1"; shift; gw; "$RS" "$@" > "$LG/$nm.log" 2>&1; local rc=$?; rcl "$nm" $rc; return $rc; }
bash -n "$0" || { rcl precheck_bash 1; exit 1; }
test -s "$L/gate/tables/G02_outcome_jumps_SCRT.csv" && test -s "$L/gate/G02_outcome_jump_judgement_SCRT.md" || { rcl precheck_G02 1; exit 1; }
for f in 81_fit_inla_scrt.R 81R_scrt_refit_lik.R 85_window_maps.R 88g_sens_suite.R 88h_ppc_varpart.R 88k_struct_kh_scrt.R; do Rscript -e "invisible(parse('$SC/$f'))" || { rcl "precheck_parse_$f" 1; exit 1; }; done
rcl precheck 0
cd "$SC"
ST_MV_DEFER=1 ST_MV_PARTS=2 R1 81_main Rscript 81_fit_inla_scrt.R $T || exit 1
VERS="y24 sc x2021 s8 fix15 s2 s577"
for V in $VERS; do (cd "$SK" && ST_VER=$V python3 01_스크립트/80_build_disease_panel_v.py $T) > "$LG/80_$V.log" 2>&1; rcl "80_$V" $?; done
(cd "$SK" && python3 01_스크립트/87_window_grid.py $T std3) > "$LG/87.log" 2>&1; rcl 87_window_grid $?
(cd "$SK" && python3 01_스크립트/86_yearly_maps_ehsa.py $T std3) > "$LG/86.log" 2>&1; rcl 86_yearly_maps_ehsa $?
(cd "$SK" && ST_VER=std3 python3 01_스크립트/86b_ehsa_modified_mk_tag.py $T) > "$LG/86b.log" 2>&1; rcl 86b_ehsa_mk $?
(cd "$SK" && python3 01_스크립트/88g_sens_prep.py $T std3) > "$LG/88gprep.log" 2>&1; rcl 88g_sens_prep $?
for V in $VERS; do ( [ $V = s577 ] && unset ST_GRAPH; ST_VER=$V ST_MV_N=2 ST_SENS_LITE=1 R1 "81_$V" Rscript 81_fit_inla_scrt.R $T ); done
R1 85_window_maps Rscript 85_window_maps.R $T std3
for G in kh nb struct; do R1 "88k_$G" Rscript 88k_struct_kh_scrt.R $G; done
for R in 1-50 51-100; do ST_MV_RANGE=$R R1 "81_mv_$R" Rscript 81_fit_inla_scrt.R $T; done
ST_MV_PARTS=2 R1 81_S7_merge Rscript 81_fit_inla_scrt.R $T
test -s "$L/results_std3/S7_multiverse_summary.csv" || rcl S7_summary_missing 1
for G in 1 2 3 6 5 4; do GROUP=$G R1 "88g_$G" Rscript 88g_sens_suite.R; done
R1 88h Rscript 88h_ppc_varpart.R
R1 88k_review Rscript 88k_struct_kh_scrt.R review
R1 81R_refit_lik Rscript 81R_scrt_refit_lik.R $T
(cd "$SK" && TAG=$T ST_VER=std3 python3 01_스크립트/89g_sens_combine.py $T std3) > "$LG/89g.log" 2>&1; rcl 89g_sens_combine $?
echo ALL_DONE; rcl ALL_DONE 0

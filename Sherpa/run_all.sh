#!/bin/bash
# Reproduce every run of sherpa.ipynb. Needs Sherpa 3, Rivet 4, a C++ compiler and cmake in the PATH.
# The Sherpa build of conda-forge has no Rivet interface, so events go through a pipe to a separate Rivet process.
#   usage: ./run_all.sh [name ...]      without names, everything
set -eu
here=$(cd "$(dirname "$0")" && pwd)
cards=$here/cards data=$here/data
work=${WORK:-$here/work}
only=" $* "
mkdir -p "$work/logs"

wanted() { [ "$only" = "  " ] || [[ "$only" == *" $1 "* ]]; }

# expand card names into paths, and pass options (with = or :) unchanged
arguments() {
  for a in "$@"; do
    if [ -f "$cards/$a.yaml" ]; then printf '%s\n' "$cards/$a.yaml"; else printf '%s\n' "$a"; fi
  done
}

# generate <name> <folder> <events> <analyses> <cards and options>
generate() {
  local name=$1 folder=$work/$2 events=$3 analyses=$4; shift 4
  wanted "$name" || return 0
  mapfile -t args < <(arguments common "$@")
  mkdir -p "$folder"; cd "$folder"
  local sherpa=(Sherpa "${args[@]}" "EVENTS: $events")
  if [ -n "$analyses" ]; then
    rm -f "$name.pipe"; mkfifo "$name.pipe"
    RIVET_ANALYSIS_PATH=$work rivet -q -a "$analyses" -o "$work/$name.yoda.gz" "$name.pipe" > "$work/logs/$name.rivet" 2>&1 &
    "${sherpa[@]}" "EVENT_OUTPUT: HepMC3_GenEvent[$name.pipe]" > "$work/logs/$name.log" 2>&1
    wait; rm -f "$name.pipe"
  else
    "${sherpa[@]}" > "$work/logs/$name.log" 2>&1 || true
  fi
  python "$here/collect.py" "$name" "$folder" "$work" "$data"
  echo "$(date +%T) $name done"
}

# record <name> <folder> <cards and options>: print one event; its cleaned log goes to data/records
record() {
  generate "$1" "$2" 1 "" no_soft_physics "${@:3}" "OUTPUT: 3"
}

[ -f "$work/RivetW_LEPTON.so" ] || (cd "$work" && rivet-build RivetW_LEPTON.so "$here/analysis/W_LEPTON.cc" > logs/plugin 2>&1)

# --- top pairs: event records, diagrams, width of the top -------------------------------------------------------------
record record_stable ttbar_lo ttbar_lo
record record_decayed ttbar_lo ttbar_lo decays
record record_width ttbar_width ttbar_lo decays "PARTICLE_DATA: {6: {Width: 1.32}}"   # 1.32 GeV is the default
record record_electroweak ttbar_electroweak ttbar_electroweak
record record_merged ttbar_merged ttbar_merged decays

# --- top pairs: shower against merging, statistics --------------------------------------------------------------------
TT=MC_TTBAR,MC_FSPARTICLES
for n in 300 3000; do generate ttbar_lo_$n ttbar_lo $n $TT no_soft_physics ttbar_lo decays "RANDOM_SEED: $n"; done
generate ttbar_lo ttbar_lo 20000 $TT no_soft_physics ttbar_lo decays
generate ttbar_merged ttbar_merged 20000 $TT no_soft_physics ttbar_merged decays

# --- hadronization and multiple interactions --------------------------------------------------------------------------
generate soft_none ttbar_lo 2000 MC_FSPARTICLES:NMAX=1499.5 ttbar_lo decays "MI_HANDLER: None" "FRAGMENTATION: Off"
generate soft_hadrons ttbar_lo 2000 MC_FSPARTICLES:NMAX=1499.5 ttbar_lo decays "MI_HANDLER: None"
generate soft_mpi ttbar_lo 2000 MC_FSPARTICLES:NMAX=1499.5 ttbar_lo decays "FRAGMENTATION: Off"
generate soft_both ttbar_lo 2000 MC_FSPARTICLES:NMAX=1499.5 ttbar_lo decays

# --- W production ------------------------------------------------------------------------------------------------------
W=MC_WINC,MC_WINC:LMODE=MU,W_LEPTON
generate w_lo w_lo 40000 $W no_soft_physics w_common w_lo variations
generate w_merged w_merged 40000 $W no_soft_physics w_common w_merged variations
if wanted w_mcatnlo; then
  generate w_mcatnlo w_mcatnlo 1 "" no_soft_physics w_common w_mcatnlo   # writes the source code and stops
  (cd "$work/w_mcatnlo" && ./makelibs > "$work/logs/makelibs" 2>&1)
fi
generate w_mcatnlo w_mcatnlo 40000 $W no_soft_physics w_common w_mcatnlo variations

# muF = 2 mu in a dedicated run, to test the weights
generate w_lo_muF2 w_lo_muF2 1 "" no_soft_physics w_common w_lo "FACTORIZATION_SCALE_FACTOR: 4"
# without the selector, and with the tau in the container
generate w_no_selector w_no_selector 1 "" no_soft_physics w_lo "PARTICLE_DATA: {15: {Massive: 1}}"

generate w_with_tau w_with_tau 1 "" no_soft_physics w_lo

# other PDFs
for pdf in ct14nn ct14n; do
  generate w_$pdf w_$pdf 40000 W_LEPTON no_soft_physics w_common w_lo pdf_ct14 "PDF_SET: $pdf" "MPI_PDF_SET: $pdf" "RANDOM_SEED: 77"
done

# W mass
for mw in 79.379 79.879 80.879 81.379; do
  generate w_mass_$mw w_mass_$mw 40000 W_LEPTON no_soft_physics w_common w_lo w_mass MW:=$mw "RANDOM_SEED: ${mw//./}"
done

# --- top pairs, dilepton channel with hadronization and multiple interactions, compared with ATLAS ---------------------
ATLAS=ATLAS_2017_I1495243,ATLAS_2019_I1759875,ATLAS_2022_I2152933
generate atlas_lo ttbar_lo 10000 $ATLAS ttbar_lo decays_dilepton
generate atlas_merged ttbar_merged 10000 $ATLAS ttbar_merged decays_dilepton

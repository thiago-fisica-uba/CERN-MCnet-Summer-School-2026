#!/usr/bin/env bash
# Rivet and Contur on the Z' samples. Usage: run_contur.sh <folder with the MadGraph output> <work folder>
# Run inside an environment with Rivet 4 and Contur 3.1, after `contur-init`.
set -e
mg=$(realpath "$1"); mkdir -p "$2"; cd "$2"
here=$(dirname "$(realpath "${BASH_SOURCE[0]}")")
highmass=$CONTUR_RA_ATLAS_13_HMDY,$CONTUR_RA_CMS_13_HMDY   # ATLAS_2019_I1725190 and CMS_2018_I1711625

# The cross section written by the MadGraph-Pythia interface in the HepMC record is not normalized (it is the sum of the
# event weights, read as mb), so Rivet gets the MadGraph value in pb with -x.
sigma() { awk '/Integrated weight \(pb\)/{print $NF}' "$1"/*_banner.txt; }

run_rivet() {  # sample folder, cross section in pb, analyses, output, number of events
  [ -f "$4" ] || rivet --skip-weights -x "$2" -n "$5" -a "$3" -o "$4" "$1"/*.hepmc.gz > "${4%.yoda.gz}.log" 2>&1
}
run_contur() {  # name, options; without and with the reconstruction-level searches
  contur --offline -o "$1"_meas "${@:2}" > contur_"$1"_meas.log 2>&1
  contur --offline -s -o "$1"_search "${@:2}" > contur_"$1"_search.log 2>&1
}

# Z' -> mu+ mu- at 2 TeV with the two high-mass Drell-Yan analyses, and all the decays with every 13 TeV analysis
events="$mg"/out_05_shower/zp_mumu_shower/Events/m2000
run_rivet "$events" $(sigma "$events") "$highmass" zp_mumu.yoda.gz 10000
run_contur zp_mumu zp_mumu.yoda.gz
events="$mg"/out_05_shower/zp_all_shower/Events/m2000
run_rivet "$events" $(sigma "$events") "$CONTUR_RA13TeV" zp_all.yoda.gz 2000
run_contur zp_all zp_all.yoda.gz

# Grid: the events were showered at one coupling; every grid point uses them with its own cross section
model() { awk 'tolower($4)=="mzp"{m=$2} tolower($4)=="kl"{k=$2} END{print m+0, k+0}' "$1"/*_banner.txt; }
i=0
for run in "$mg"/out_06_grid/zp_grid/Events/sigma*/; do
  read -r mass kl <<< "$(model "$run")"
  for shower in "$mg"/out_06_grid/zp_grid/Events/shower*/; do
    read -r shower_mass _ <<< "$(model "$shower")"
    [ "$shower_mass" = "$mass" ] && events=$shower
  done
  name=$(printf "%04d" $i); mkdir -p scan/13TeV/$name
  printf "mzp = %s\nkl = %s\n" "$mass" "$kl" > scan/13TeV/$name/params.dat
  run_rivet "$events" $(sigma "$run") "$highmass" scan/13TeV/$name/runpoint_$name.yoda.gz 10000
  i=$((i + 1))
done
run_contur grid -g scan

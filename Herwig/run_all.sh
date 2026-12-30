#!/bin/bash
# Reproduce every run of herwig.ipynb. Needs Herwig 7.3, Rivet 4 and MadGraph5_aMC@NLO in the PATH, and in LHAPDF_DATA_PATH the sets
# NNPDF31_nnlo_as_0118_mc, and the ones that make_pdf_sets.py makes from the files of Pythia 8.
#   usage: ./run_all.sh [name ...]      without names, everything
set -eu
here=$(cd "$(dirname "$0")" && pwd)
work=${WORK:-$here/work}
share=${HERWIG_SHARE:-$(dirname "$(command -v Herwig)")/../share/Herwig}
only=" $* "
mkdir -p "$work/logs" "$work/repository" "$here/data"

wanted() { [ "$only" = "  " ] || [[ "$only" == *" $1 "* ]]; }

# repository <pdf> [mpi pdf]: Herwig defaults with other PDF sets. The shipped repository cannot be loaded without CT14.
repository() {
  local folder=$work/repository/$1${2:+_$2} mpi=${2:-$1}
  if [ ! -f "$folder/HerwigDefaults.rpo" ]; then
    mkdir -p "$folder"; cp "$share"/defaults/*.in "$folder"
    sed -i -E "s/^(newdef (MPI|Remnant)PDF:PDFName).*/\1 $mpi/; s/^(newdef (Hard|Shower)N?LOPDF:PDFName).*/\1 $1/" "$folder/PDF.in"
    (cd "$folder" && Herwig init HerwigDefaults.in -I "$folder" --repo=HerwigDefaults.rpo) > "$work/logs/init" 2>&1
  fi
  echo "$folder/HerwigDefaults.rpo"
}

# generate <name> <seeds> <events> <analyses> <cards and commands>
# a word is the name of a card (in cards/ or in the Herwig folder), a text with spaces is a command of the repository
generate() {
  local name=$1 seeds=$2 events=$3 analyses=$4 card=$work/$1.in; shift 4
  wanted "$name" || return 0
  local rpo; rpo=$(repository ${PDF:-NNPDF31_nnlo_as_0118_mc} ${MPI_PDF:-})
  {
    for a in "$@"; do if [[ "$a" == *" "* ]]; then echo "$a"; else echo "read $a.in"; fi; done
    [[ " $* " == *Matchbox/* ]] || echo "create ThePEG::RivetAnalysis /Herwig/Analysis/Rivet RivetAnalysis.so"
    for a in $analyses; do echo "insert /Herwig/Analysis/Rivet:Analyses 0 $a"; done
    [ -z "$analyses" ] || echo "insert /Herwig/Generators/EventGenerator:AnalysisHandlers 0 /Herwig/Analysis/Rivet"
    echo "cd /Herwig/Generators"
    echo "saverun $name EventGenerator"
  } > "$card"
  cd "$work"; rm -f "$name".{run,out,log,yoda}
  Herwig read "$card" --repo="$rpo" -I "$here/cards" -i "$share" > "$work/logs/$name" 2>&1
  local seed n tag
  for seed in $seeds; do for n in $events; do
    tag=""; [ "$n" = "${events##* }" ] || tag=n$n
    { TIMEFORMAT="%U s of CPU"; time nice Herwig run "$name.run" -N "$n" -s "$seed" ${tag:+-t "$tag"} -q; } >> "$work/logs/$name" 2>&1
    python "$here/collect.py" "$name" "$work" "$here/data" "$seed" "$n" "$tag"
  done; done
  echo "$(date +%T) $name done"
}

# --- Drell-Yan with the internal matrix element: convergence, showers, hadronization ----------------------------------
Z="MC_ZINC MC_ZJETS ATLAS_2019_I1768911:LMODE=EL"
generate dy_seeds "$(seq -s' ' 101 120)" "1 10 100 1000 10000" "" pp drell_yan hard_only
generate dy_hard 1 100000 "$Z" pp drell_yan hard_only
generate dy_angular 2 60000 "$Z" pp drell_yan no_mpi no_hadronization
generate dy_dipole 3 60000 "$Z" pp drell_yan dipole_shower no_mpi no_hadronization
generate dy_angular_hadrons 4 60000 "$Z" pp drell_yan no_mpi
generate dy_dipole_hadrons 5 60000 "$Z" pp drell_yan dipole_shower no_mpi
generate dy_angular_no_correction 6 60000 "$Z" pp drell_yan no_mpi "set /Herwig/Shower/ShowerHandler:HardEmission None"
generate dy_full 7 10000 "$Z" pp drell_yan

PROCESS="do /Herwig/MatrixElements/Matchbox/Factory:Process" DY="$PROCESS p p -> e+ e-"

# --- Drell-Yan with Matchbox -------------------------------------------------------------------------------------------
generate mb_lo 11 100000 "$Z" matchbox "$DY" Matchbox/LO-NoShower matchbox_end
generate mb_nlo 12 500000 "$Z" matchbox "$DY" Matchbox/NLO-NoShower matchbox_end
# the tune of the dipole shower gives a mass to the b quark, and the shower stops when a b quark comes from the proton
for shower in Default Dipole; do for scheme in LO MCatLO MCatNLO Powheg; do
  massless=; [ $shower = Default ] || massless=snippets/DipoleShowerFiveFlavours
  generate mb_${scheme,,}_${shower,,} 13 25000 "$Z" matchbox "$DY" no_mpi Matchbox/$scheme-${shower}Shower matchbox_end $massless
done; done

# --- minimum bias at 7 TeV ---------------------------------------------------------------------------------------------
SOFT="ATLAS_2010_I882098 ATLAS_2010_I879407 ATLAS_2012_I1084540 CMS_2011_I890166"
FISSION=/Herwig/Hadronization/HadronSelector:PwtSquark SPLITTING=/Herwig/Hadronization/PartonSplitter:Split
generate soft_default 21 20000 "$SOFT" minimum_bias diffraction
generate soft_no_reconnection 22 12000 "$SOFT" minimum_bias diffraction no_colour_reconnection
generate soft_no_diffraction 23 12000 "$SOFT" minimum_bias
generate soft_strange_neither 24 12000 "$SOFT" minimum_bias diffraction "set $SPLITTING ud"
generate soft_strange_fission 25 12000 "$SOFT" minimum_bias diffraction "set $SPLITTING ud" "set $FISSION 0.8"
generate soft_strange_both 26 12000 "$SOFT" minimum_bias diffraction "set $FISSION 0.8"
PDF=NNPDF31_lo_as_0130 generate soft_lo_pdf 27 12000 "$SOFT" minimum_bias diffraction

# --- Les Houches files --------------------------------------------------------------------------------------------------
# lhe <process>: run a MadGraph script once; the files stay in the work folder
lhe() {
  [ -d "$work/$1" ] || (cd "$work" && ${MG5:-mg5_aMC} "$here/cards/$1.mg5") > "$work/logs/madgraph_$1" 2>&1
}
events() { echo "set /Herwig/EventHandlers/LesHouchesReader:FileName $work/$1/Events/$2/unweighted_events.lhe.gz"; }

if wanted dijets_soft || wanted dijets_medium || wanted dijets_hard; then lhe dijets; fi
JETS=ATLAS_2012_I1082936 SEVEN="set /Herwig/EventHandlers/EventHandler:LuminosityFunction:Energy 7000*GeV"
generate dijets_soft 31 "1000 15000" $JETS pp "$SEVEN" les_houches "$(events dijets soft)"
generate dijets_medium 32 10000 $JETS pp "$SEVEN" les_houches "$(events dijets medium)"
generate dijets_hard 33 10000 $JETS pp "$SEVEN" les_houches "$(events dijets hard)"

# --- photon-photon collisions -------------------------------------------------------------------------------------------
if [ "$only" = "  " ] || [[ "$only" == *" photon"* ]]; then lhe photons; fi
LL="MC_DILEPTON ATLAS_2018_I1615866"
PHOTON=NNPDF31_nnlo_as_0118_luxqed INTERACTIONS=/Herwig/Shower/ShowerHandler:Interactions
export PDF=$PHOTON
generate photon_fixed 41 15000 "$LL" pp les_houches les_houches_hard_only "$(events photons luxqed)"
generate photon_angular 42 15000 "$LL" pp les_houches no_mpi "$(events photons luxqed)"
generate photon_dipole 43 15000 "$LL" pp les_houches les_houches_dipole no_mpi "$(events photons luxqed)"
for choice in QCD QED EWOnly ALL; do
  generate photon_${choice,,} 44 15000 "$LL" pp les_houches no_mpi "$(events photons luxqed)" "set $INTERACTIONS $choice"
done
generate photon_internal 45 40000 "$LL" pp gamma_gamma hard_only
# Matchbox has no built-in amplitude for this process: Herwig stops with "No matrix elements have been found"
generate photon_matchbox 46 1000 "$LL" matchbox "$PROCESS gamma gamma -> mu+ mu-" Matchbox/LO-NoShower matchbox_end || true
PDF=CT14qed_proton
generate photon_fixed_ct14qed 47 15000 "$LL" pp les_houches les_houches_hard_only "$(events photons ct14qed)"
generate photon_angular_ct14qed 48 15000 "$LL" pp les_houches no_mpi "$(events photons ct14qed)"
PDF=NNPDF31_nnlo_as_0118_mc
generate photon_elastic 49 40000 "$LL" pp gamma_gamma photons_from_protons hard_only
generate photon_electrons 50 40000 MC_DILEPTON photons_from_electrons gamma_gamma hard_only

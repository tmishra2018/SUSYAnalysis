#!/bin/bash
set -e
cd "$(dirname "$0")"

POSTFITDIR="$(cd ../../fits/postfit_unblind_T5WG && pwd)"   # written by limits/fits/run_postfit.sh
NBIN=18
YEAR_ORDER="2016preVFP 2016postVFP 2017 2018 Run2"
OUTDIR="${ANA_OUT:-/uscms_data/d3/tmishra/Output}"            # set by setup_paths.sh
SIGDIR="${ANA_SIGTREES:-/uscms/home/tmishra/nobackup/signal_trees}"

hadd -f ${OUTDIR}/signalTree_egamma_signal_678.root ${OUTDIR}/signalTree_egamma_signal_201*.root
hadd -f ${OUTDIR}/signalTree_mg_signal_678.root ${OUTDIR}/signalTree_mg_signal_201*.root

hadd -f ${SIGDIR}/signalTree_T5WG_678.root ${SIGDIR}/signalTree_T5WG_20*.root
hadd -f ${SIGDIR}/signalTree_T6WG_678.root ${SIGDIR}/signalTree_T6WG_20*.root
hadd -f ${SIGDIR}/signalTree_TChiWG_678.root ${SIGDIR}/signalTree_TChiWG_20*.root

mkdir -p logs   
for YEAR in ${YEAR_ORDER}; do
  echo ""
  echo "=============================================="
  echo " plot_eventct: ${YEAR}"
  echo "=============================================="
  root -l -b -q "plot_eventct.C(${NBIN}, \"${POSTFITDIR}\", \"${YEAR}\")"
done

echo ""
echo "=== ALL DONE ==="

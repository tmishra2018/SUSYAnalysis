#!/bin/bash
# Fit the e->gamma fake-rate pT/nVtx dependence (fitFakeFunc_pT_nVtx.C) from the merged makeTxt.py files.
# usage: bash runFakeFunc.sh [era]     era: 2016preVFP 2016postVFP 2017 2018 (default: all four)
# Log: runFakeFunc_<era>_<date>.log
set -e
ANA_EOS=${ANA_EOS:-/eos/uscms/store/user/tmishra}   # set by setup_paths.sh
RESULTS="$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../results"

ERAS=${1:-"2016preVFP 2016postVFP 2017 2018"}

for era in ${ERAS}; do
  case ${era} in
    2016preVFP)  args="2016,1" ;;
    2016postVFP) args="2016,0" ;;
    2017|2018)   args="${era},1" ;;
    *) echo "Unknown era ${era}"; exit 1 ;;
  esac
  log=runFakeFunc_${era}_$(date +%F).log
  echo "Running fitFakeFunc_pT_nVtx.C++(${args}) -> ${log}"
  root -l -b -q "fitFakeFunc_pT_nVtx.C++(${args})" > ${log} 2>&1
  if grep -q "Cannot open" ${log}; then
    echo "WARNING: missing input files, see ${log}:"; grep "Cannot open" ${log}
  fi
  # include/analysis_fakes.h compiles in the eta-dependence files from test/eleFakePho/results: copy this era's there
  for d in DATAResult DrellYanResult; do
    for f in ${ANA_EOS}/elefakepho/${d}${era}/result_eta_dependence_*.txt; do
      if [ -f "${f}" ]; then cp -p "${f}" "${RESULTS}/${d}${era}/"; fi
    done
  done
  echo "Copied ${era} result_eta_dependence_*.txt to test/eleFakePho/results: run 'make ana' in include/ and commit them"
done


#root -l -q "fitFakeFunc.C++(2016,1)"
#root -l -q "fitFakeFunc.C++(2016,0)"
#root -l -q "fitFakeFunc.C++(2017,1)"
#root -l -q "fitFakeFunc.C++(2018,1)"
#root -l -q "FakeRates_Data_vs_DY.C++(2016,1)"
#root -l -q "FakeRates_Data_vs_DY.C++(2016,0)"
#root -l -q "FakeRates_Data_vs_DY.C++(2017,1)"
#root -l -q "FakeRates_Data_vs_DY.C++(2018,1)"

#root -l -q "fitFake_HT.C++(2016,1)"
#root -l -q "fitFake_HT.C++(2016,0)"
#root -l -q "fitFake_HT.C++(2017,1)"
#root -l -q "fitFake_HT.C++(2018,1)"

#root -l -q "fitFakeFunc_HT.C++(2016,1)"
#root -l -q "fitFakeFunc_HT.C++(2016,0)"
#root -l -q "fitFakeFunc_HT.C++(2017,1)"
#root -l -q "fitFakeFunc_HT.C++(2018,1)"

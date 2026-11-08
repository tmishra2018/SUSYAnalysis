#!/bin/bash
# Phase 2 (2026-10-31): impacts on the new cards, run one after the other from SUSYAnalysis/limits/fits; GOF held back.
ANA_BASE="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")/../../.." && pwd)"   # SUSYAnalysis
cd ${ANA_BASE}/limits/fits; source /cvmfs/cms.cern.ch/cmsset_default.sh; cd ${ANA_BASE}/.. && eval `scramv1 runtime -sh` 2>/dev/null; cd ${ANA_BASE}/limits/fits
stamp(){ date '+%F %T'; }
echo "[$(stamp)] T5WG 1700/1100 bonly + splusb, 4 eras + Run 2";  bash runImpacts_Run2.sh > ${ANA_BASE}/limits/fits/phase2_2026-10-31/log_t5wg_bonly_splusb.txt 2>&1
echo "[$(stamp)] T6WG 1700/1100 bonly + splusb, Run 2";          bash ${ANA_BASE}/limits/fits/phase2_2026-10-31/impacts_t6wg_bonly_splusb.sh > ${ANA_BASE}/limits/fits/phase2_2026-10-31/log_t6wg_bonly_splusb.txt 2>&1
echo "[$(stamp)] T5WG 1700/1100 unblind, Run 2 + 4 eras";       bash ${ANA_BASE}/limits/fits/phase2_2026-10-31/impacts_t5wg_1700_1100_unblind.sh > ${ANA_BASE}/limits/fits/phase2_2026-10-31/log_t5wg_1700_1100_unblind.txt 2>&1
echo "[$(stamp)] T5WG 1700/200 unblind, Run 2";                 bash ${ANA_BASE}/limits/fits/phase2_2026-10-31/impacts_t5wg_1700_200_unblind.sh > ${ANA_BASE}/limits/fits/phase2_2026-10-31/log_t5wg_1700_200_unblind.txt 2>&1
echo "[$(stamp)] T6WG 1700/1100 unblind, Run 2";                bash ${ANA_BASE}/limits/fits/phase2_2026-10-31/impacts_t6wg_1700_1100_unblind.sh > ${ANA_BASE}/limits/fits/phase2_2026-10-31/log_t6wg_1700_1100_unblind.txt 2>&1
echo "[$(stamp)] r scan T5WG 1700/200, Run 2";                  bash ${ANA_BASE}/limits/fits/phase2_2026-10-31/scan_r_1700_200.sh > ${ANA_BASE}/limits/fits/phase2_2026-10-31/log_scan.txt 2>&1
echo "[$(stamp)] phase 2 (impacts, scan) done"

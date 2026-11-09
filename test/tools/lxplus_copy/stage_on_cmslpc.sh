#!/bin/bash
# Step A of the cmslpc -> lxplus move. Run on cmslpc, before the cmslpc work area is gone.
# Writes to /eos/uscms/store/user/tmishra/lxplus_staging/ (readable from lxplus over xrootd):
#   signal_trees/   the signal trees in use (/uscms_data/d3/tmishra/signal_trees/*.root, 40 files, 66.8 GB;
#                   signal_trees/no-miniIso-cut/ (63 GB) is not read by any script and is left out)
#   tar/<name>.tar + <name>.manifest (one "size path" line per file, written last = tar complete) for folders
#                   with many small files:
#                     work_<d>  : /uscms_data/d3/tmishra/<d>  (not on EOS; lost with the work area)
#                     eos_<d>   : /eos/uscms/store/user/tmishra/<d>  (~50k small files, fast to move as one file)
#   repo/SUSYAnalysis_worktree_<date>.tgz : CMSSW_14_1_0_pre4/src/SUSYAnalysis with .git and git-ignored
#                   outputs (e.g. limits/fits/postfit_unblind_T5WG), without build products
#   archive/work_studies_<date>.tar (only with ARCHIVE=1): the study folders of the work area (~3 GB, read by no
#                   script), kept on cmslpc EOS as an archive; not copied to lxplus by pull_to_lxplus.sh
# Usage:  bash stage_on_cmslpc.sh          (re-running skips what is already staged; REDO=1 re-makes the tarballs)
#         DRY=1 bash stage_on_cmslpc.sh    (only list what would be staged)
set -uo pipefail
W=/uscms_data/d3/tmishra
E=/eos/uscms/store/user/tmishra
SRC=/uscms/homes/t/tmishra/work/CMSSW_14_1_0_pre4/src
HOST=root://cmseos.fnal.gov
STAGE=/store/user/tmishra/lxplus_staging
TMP=${W}/lxplus_staging_tmp; mkdir -p ${TMP}
WORK_TARS="Output Background ISRnlo jetfakepho tnp_work vg_condor tnp_tools"
EOS_TARS="CombinedLimit elefakepho ISRweighting Impacts AN-21-007 SUS17012_limits"
DRY=${DRY:-0}; REDO=${REDO:-0}
nfail=0
gb() { awk -v b=$1 'BEGIN{printf "%.2f GB", b/1e9}'; }
eos_size() { xrdfs ${HOST} stat "$1" 2>/dev/null </dev/null | awk '/^Size:/{print $2}'; }

put() {   # put <local file> <EOS path>: copy (adler32-checked) unless the same size is already there
	local f=$1 dst=$2 size
	size=$(stat -c %s "$f")
	[ "$(eos_size ${dst})" = "${size}" ] && return 0
	if [ "${DRY}" = 1 ]; then echo "  would copy ${f} ($(gb ${size}))"; return 0; fi
	xrdcp -f -p -s --cksum adler32 "${f}" "${HOST}/${dst}" </dev/null || { echo "FAILED ${f}"; nfail=$((nfail+1)); return 1; }
}

mk_tar() {   # mk_tar <parent dir> <folder> <name>
	local p=$1 d=$2 name=$3 man=${TMP}/$3.manifest n bytes
	if [ "${REDO}" != 1 ] && [ -n "$(eos_size ${STAGE}/tar/${name}.manifest)" ]; then echo "  ${name}: already staged"; return 0; fi
	(cd ${p} && find ${d} -type f ! -name '.nfs*' ! -name '.sys.*' -printf '%s %p\n') > ${man}
	n=$(wc -l < ${man}); bytes=$(awk '{s+=$1} END{print s+0}' ${man})
	if [ "${DRY}" = 1 ]; then echo "  would tar ${p}/${d} -> tar/${name}.tar (${n} files, $(gb ${bytes}))"; return 0; fi
	echo "  ${name}: ${n} files, $(gb ${bytes})"
	if tar -C ${p} --exclude='.nfs*' --exclude='.sys.*' -cf - ${d} | xrdcp -f -s - "${HOST}/${STAGE}/tar/${name}.tar" \
	   && [ "$(eos_size ${STAGE}/tar/${name}.tar)" -ge "${bytes}" ]; then
		xrdcp -f -s ${man} "${HOST}/${STAGE}/tar/${name}.manifest" </dev/null || { echo "FAILED ${name}.manifest"; nfail=$((nfail+1)); }
	else echo "FAILED ${name}.tar"; nfail=$((nfail+1)); fi
}

echo "1. signal trees"
for f in ${W}/signal_trees/*.root; do put "${f}" "${STAGE}/signal_trees/$(basename ${f})"; done
echo "2. tarballs of folders with many small files"
for d in ${WORK_TARS}; do mk_tar ${W} ${d} work_${d}; done
for d in ${EOS_TARS};  do mk_tar ${E} ${d} eos_${d}; done
echo "3. repo working tree"
tgz=${TMP}/SUSYAnalysis_worktree_$(date +%F).tgz
if [ "${DRY}" = 1 ]; then echo "  would tar ${SRC}/SUSYAnalysis -> repo/$(basename ${tgz})"
else tar -C ${SRC} --exclude='*.so' --exclude='*.d' --exclude='*.pcm' --exclude='*.o' --exclude='__pycache__' \
         --exclude='.nfs*' -czf ${tgz} SUSYAnalysis && put "${tgz}" "${STAGE}/repo/$(basename ${tgz})"; fi
if [ "${ARCHIVE:-0}" = 1 ]; then
	echo "4. archive of the study folders"
	STUDIES="fracfix_2026-11-02 dphi678_2026-10-27 masked_limits_2026-10-27 PAPER_tmp AN_tmp impacts_1700_200_2026-10-27
	         bin_gap_study_2026-10-27 option1_1700_200_2026-10-27 SFfinal SFsplit SFrederive_20261022 SFbinning_2026-10-31
	         ISRstudy Background_Menglei pMSSM_output vg_condor_test rare_fact_vs_raw_limits_2026-11-04
	         rare_raw_fullgrid_2026-11-04/compare rare_raw_fullgrid_2026-11-04/scripts"
	arc=${STAGE}/archive/work_studies_$(date +%F).tar
	if [ "${DRY}" = 1 ]; then echo "  would tar $(cd ${W} && du -sch ${STUDIES} | tail -1 | cut -f1) -> ${arc}"
	elif [ -z "$(eos_size ${arc})" ]; then
		tar -C ${W} --exclude='.nfs*' -cf - ${STUDIES} | xrdcp -f -s - "${HOST}/${arc}" || { echo "FAILED ${arc}"; nfail=$((nfail+1)); }
	fi
fi
rm -rf ${TMP}
echo "done, failed: ${nfail}"
[ ${nfail} -eq 0 ]

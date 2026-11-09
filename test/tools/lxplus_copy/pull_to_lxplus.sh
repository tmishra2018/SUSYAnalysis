#!/bin/bash
# Step B of the cmslpc -> lxplus move. Run on lxplus, after stage_on_cmslpc.sh has run on cmslpc.
# Copies from cmslpc EOS (read over xrootd) to CERN EOS (written through the /eos mounts of lxplus),
# into the places setup_paths.sh points to:
#   folders with big files, file by file (adler32-checked):
#     /store/user/tmishra/<dir>                        -> $ANA_EOS/<dir>
#     /store/user/tmishra/lxplus_staging/signal_trees  -> $ANA_EOS/signal_trees
#   tarballs from lxplus_staging/tar (streamed and unpacked; every file's size checked against the manifest):
#     eos_<dir>.tar  -> $ANA_EOS/<dir>        work_<dir>.tar -> $ANA_WORK/<dir>
# Not copied (stay on cmslpc EOS, readable from lxplus over xrootd): the input ggNtuples (InputFilesMC,
# lpcsusyphotons/SoftPhoton/Tribeni) and the *_noHLT* data trees (not read by any script).
# Before:  voms-proxy-init -voms cms -valid 192:00 ; source <SUSYAnalysis>/setup_paths.sh
#          long copy: run it in tmux under k5reauth so that the EOS (Kerberos) access stays valid
# Usage:   bash pull_to_lxplus.sh                (re-running skips what is already copied)
#          DRY=1 bash pull_to_lxplus.sh          (only list what would be copied)
#          bash pull_to_lxplus.sh VGamma eos_CombinedLimit   (only these entries)
set -uo pipefail
SRCHOST=root://cmseos.fnal.gov
SRC=/store/user/tmishra
STAGE=${SRC}/lxplus_staging
ANA_EOS=${ANA_EOS:-/eos/cms/store/group/phys_susy/Tribeni/SUSYAnalysis}
ANA_WORK=${ANA_WORK:-/eos/user/t/trmishra/SUSYAnalysis}
DRY=${DRY:-0}
EOSINTERNAL='/\.sys\.[va]#\.|/\.nfs[0-9a-f]+$'   # EOS old versions, partial uploads, stale NFS files: not copied
nfail=0
gb() { awk -v b=$1 'BEGIN{printf "%.2f GB", b/1e9}'; }
want() { [ ${#ONLY[@]} -eq 0 ] || printf '%s\n' "${ONLY[@]}" | grep -qx "$1"; }
ONLY=("$@")

# 1. folders with big files: <cmslpc folder> <destination> <files to leave out (grep -E)>
FILES="
eg_mg_treesData              ${ANA_EOS}/eg_mg_treesData   noHLT
jetfakepho                   ${ANA_EOS}/jetfakepho        ^$
VGamma                       ${ANA_EOS}/VGamma            ^$
Trigger                      ${ANA_EOS}/Trigger           ^$
egMC                         ${ANA_EOS}/egMC              ^$
mgMC                         ${ANA_EOS}/mgMC              ^$
fakeLep                      ${ANA_EOS}/fakeLep           ^$
Background                   ${ANA_EOS}/Background        ^$
TnP_ggNtuple                 ${ANA_EOS}/TnP_ggNtuple      ^$
lxplus_staging/signal_trees  ${ANA_EOS}/signal_trees      ^$
"
while read -r dir dst excl; do
	[ -z "${dir}" ] && continue; want ${dir} || continue
	n=0; bytes=0
	if ! xrdfs ${SRCHOST} stat ${SRC}/${dir} >/dev/null 2>&1 </dev/null; then echo "${dir}: not on cmslpc EOS (not staged yet?)"; continue; fi
	# "<perms> <owner> <group> <size> <date> <time> <path>", files only
	while read -r size path; do
		d=${dst}/${path#${SRC}/${dir}/}
		[ -f "${d}" ] && [ "$(stat -c %s "${d}")" = "${size}" ] && continue
		n=$((n+1)); bytes=$((bytes+size))
		[ "${DRY}" = 1 ] && continue
		mkdir -p "$(dirname "${d}")"
		xrdcp -f -s --cksum adler32 "${SRCHOST}/${path}" "${d}" </dev/null || { echo "FAILED ${path}"; nfail=$((nfail+1)); }
	done < <(xrdfs ${SRCHOST} ls -R -l ${SRC}/${dir} 2>/dev/null </dev/null | awk '$1 ~ /^-/ {print $4, $NF}' | grep -vE "${excl}" | grep -vE "${EOSINTERNAL}")
	printf "%-28s -> %-55s %s %5d files, %s\n" "${dir}" "${dst}" "$([ ${DRY} = 1 ] && echo 'to copy:' || echo 'copied: ')" ${n} "$(gb ${bytes})"
done <<< "${FILES}"

# 2. tarballs
for name in eos_CombinedLimit eos_elefakepho eos_ISRweighting eos_Impacts eos_AN-21-007 eos_SUS17012_limits \
            work_Output work_Background work_ISRnlo work_jetfakepho work_tnp_work work_vg_condor work_tnp_tools; do
	want ${name} || continue
	case ${name} in eos_*) parent=${ANA_EOS} ;; work_*) parent=${ANA_WORK} ;; esac
	if [ -f "${parent}/.copied_${name}" ]; then echo "${name}: already copied"; continue; fi
	man=$(mktemp)
	if ! xrdcp -f -s "${SRCHOST}/${STAGE}/tar/${name}.manifest" ${man} 2>/dev/null </dev/null; then echo "${name}: not staged yet (no manifest)"; rm -f ${man}; continue; fi
	n=$(wc -l < ${man}); bytes=$(awk '{s+=$1} END{print s+0}' ${man})
	if [ "${DRY}" = 1 ]; then printf "%-28s -> %-55s to copy:  %5d files, %s\n" "${name}.tar" "${parent}" ${n} "$(gb ${bytes})"; rm -f ${man}; continue; fi
	mkdir -p ${parent}
	if xrdcp -s "${SRCHOST}/${STAGE}/tar/${name}.tar" - | tar -x -C ${parent}; then
		bad=$(while read -r size path; do [ "$(stat -c %s "${parent}/${path}" 2>/dev/null)" = "${size}" ] || echo x; done < ${man} | wc -l)
		if [ ${bad} -eq 0 ]; then touch "${parent}/.copied_${name}"; echo "${name}: ${n} files, $(gb ${bytes}) -> ${parent}, all sizes match"
		else echo "FAILED ${name}: ${bad} of ${n} files missing or wrong size"; nfail=$((nfail+1)); fi
	else echo "FAILED ${name}: transfer or unpacking"; nfail=$((nfail+1)); fi
	rm -f ${man}
done
echo "done, failed: ${nfail}"
[ ${nfail} -eq 0 ]

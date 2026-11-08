# Storage locations used by the analysis (read by include/analysis_paths.h and by the run scripts).
# Usage (bash):  source <SUSYAnalysis>/setup_paths.sh
# On cmslpc the values are the cmslpc ones (same as the defaults in analysis_paths.h).
# Elsewhere (lxplus) the input ggNtuples are read from cmslpc EOS over xrootd (needs: voms-proxy-init -voms cms)
# and derived trees / outputs go to CERN EOS.

if [ -d /eos/uscms/store ]; then
	# cmslpc
	export LPC_NTUPLE=/eos/uscms/store/group/lpcsusyphotons/SoftPhoton/Tribeni
	export LPC_MC=/eos/uscms/store/user/tmishra/InputFilesMC
	export ANA_EOS=/eos/uscms/store/user/tmishra
	export ANA_XRD=root://cmseos.fnal.gov//store/user/tmishra             # same area over xrootd (condor jobs)
	export ANA_OUT=/uscms_data/d3/tmishra/Output
	export ANA_SIGTREES=/uscms/home/tmishra/nobackup/signal_trees
	export ANA_WORK=/uscms_data/d3/tmishra
else
	# lxplus
	export LPC_NTUPLE=root://cmseos.fnal.gov//store/group/lpcsusyphotons/SoftPhoton/Tribeni
	export LPC_MC=root://cmseos.fnal.gov//store/user/tmishra/InputFilesMC
	export ANA_EOS=/eos/cms/store/group/phys_susy/Tribeni/SUSYAnalysis
	export ANA_XRD=root://eoscms.cern.ch//eos/cms/store/group/phys_susy/Tribeni/SUSYAnalysis   # same area over xrootd (condor jobs)
	export ANA_WORK=/eos/user/t/trmishra/SUSYAnalysis
	export ANA_OUT=$ANA_WORK/Output
	export ANA_SIGTREES=$ANA_EOS/signal_trees
fi

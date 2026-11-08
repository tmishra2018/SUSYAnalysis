#ifndef ANALYSIS_PATHS_H
#define ANALYSIS_PATHS_H
// Where the analysis finds its own area and its storage, so the same code runs on cmslpc and on lxplus.
//   anaBaseDir() : the SUSYAnalysis area that contains the working directory
//   lpcNtupleDir(), lpcMCDir() : input ggNtuples (stay on cmslpc EOS; from lxplus read them as root://cmseos.fnal.gov//store/...)
//   anaEosDir()  : derived trees, fit results, trigger SF files, cards (same sub-folders as /eos/uscms/store/user/tmishra)
//   anaOutDir()  : SR predictions and plots (former /uscms_data/d3/tmishra/Output)
//   anaSignalTreeDir() : signal resTrees and signalTrees (former /uscms/home/tmishra/nobackup/signal_trees)
//   anaWorkDir() : other work-area outputs, e.g. Background/ trees (former /uscms_data/d3/tmishra)
// Each value comes from an environment variable (set by setup_paths.sh); if it is not set, the cmslpc location is used.
#include <cstdlib>
#include <string>
#include <fstream>
#include <iostream>
#include <filesystem>

// SUSYAnalysis area that contains the working directory: walk up until <dir>/include/analysis_commoncode.h exists.
// Works from any folder inside the area (test/..., limits/...), so a copied or moved area reads its own config files.
inline std::string anaBaseDir(){
	std::string dir = std::filesystem::current_path().string();
	while(!dir.empty()){
		std::ifstream probe((dir + "/include/analysis_commoncode.h").c_str());
		if(probe.good()) return dir;
		size_t pos = dir.find_last_of('/');
		if(pos == std::string::npos) break;
		dir = dir.substr(0, pos);
	}
	std::cerr << "analysis_paths.h: no SUSYAnalysis area above " << std::filesystem::current_path().string() << std::endl;
	return "";
}

inline std::string anaPathFromEnv(const char* var, const char* cmslpcDefault){
	const char* v = std::getenv(var);
	return (v && *v) ? std::string(v) : std::string(cmslpcDefault);
}
inline std::string lpcNtupleDir(){ return anaPathFromEnv("LPC_NTUPLE", "/eos/uscms/store/group/lpcsusyphotons/SoftPhoton/Tribeni"); }
inline std::string lpcMCDir()    { return anaPathFromEnv("LPC_MC",     "/eos/uscms/store/user/tmishra/InputFilesMC"); }
inline std::string anaEosDir()   { return anaPathFromEnv("ANA_EOS",    "/eos/uscms/store/user/tmishra"); }
inline std::string anaOutDir()   { return anaPathFromEnv("ANA_OUT",    "/uscms_data/d3/tmishra/Output"); }
inline std::string anaSignalTreeDir(){ return anaPathFromEnv("ANA_SIGTREES", "/uscms/home/tmishra/nobackup/signal_trees"); }
inline std::string anaWorkDir()  { return anaPathFromEnv("ANA_WORK",   "/uscms_data/d3/tmishra"); }

#endif

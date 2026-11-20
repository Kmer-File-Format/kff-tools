#include <iostream>
#include <vector>
#include <sys/resource.h>

#include "kfftools.hpp"

#include "bucket.hpp"
#include "compact.hpp"
#include "datarm.hpp"
#include "disjoin.hpp"
#include "index.hpp"
#include "instr.hpp"
#include "merge.hpp"
#include "outstr.hpp"
#include "shuffle.hpp"
#include "sort.hpp"
#include "split.hpp"
#include "translate.hpp"
#include "validate.hpp"


using namespace std;


/* Versions of kff-tools, of the library kff-cpp-api and of the KFF format of the files */
static string versions() {
	return string("kff-tools ") + KFF_TOOLS_VERSION
		+ " (kff-cpp-api " + to_string(KFF_API_VERSION_MAJOR) + "." + to_string(KFF_API_VERSION_MINOR)
		+ ", KFF format " + to_string(KFF_FORMAT_VERSION_MAJOR) + "." + to_string(KFF_FORMAT_VERSION_MINOR) + ")";
}


KffTool * parse_args(int argc, char** argv, vector<KffTool *> tools) {
	// Main command
	CLI::App app{"kff-tools is a software for kff file manipulations. For more details on kff format, please refer to https://github.com/Kmer-File-Format/kff-reference"};
	app.require_subcommand(1);
	app.set_version_flag("--version", versions(), "Print the versions of kff-tools, of the kff-cpp-api library and of the KFF format, then exit");
	CLI::Option * help =	app.get_help_ptr();

	// Subcommands prepare
	for (KffTool * tool : tools) {
		tool->cli_prepare(&app);
	}

	// Parsing and return status if wrong
	try {
    app.parse(argc, argv);
	} catch (const CLI::ParseError &e) {
    auto val = app.exit(e);
		if (val != 0) {
			exit(val);
		}
	}

	// Help detection
	if (!help->empty()) {
		return nullptr;
	}

	// Read the command line return
	for (KffTool * tool : tools) {
		if (tool->subapp->parsed()) {
			// Help on tool triggered
			if (not tool->subapp->get_help_ptr()->empty()) {
				return nullptr;
			} else {
				return tool;
			}
		}
	}

	return nullptr;
}

int main(int argc, char** argv) {
	// --- System calls for optimization ---
	// Remove interactive synchronization for speedup I/O
	// ios_base::sync_with_stdio(false);
	// Raise the number of simultaneous file descriptors to maximum	
	struct rlimit nb_file_descriptors;
	getrlimit(RLIMIT_NOFILE, &nb_file_descriptors);
	nb_file_descriptors.rlim_cur = nb_file_descriptors.rlim_max;
	setrlimit(RLIMIT_NOFILE, &nb_file_descriptors); 
	

	// --- Prepare tools ---
	vector<KffTool *> tools;
	tools.push_back(new Bucket());
	tools.push_back(new Compact());
	tools.push_back(new DataRm());
	tools.push_back(new Disjoin());
	tools.push_back(new Index());
	tools.push_back(new Instr());
	tools.push_back(new Merge());
	tools.push_back(new Outstr());
	tools.push_back(new Shuffle()); 
	tools.push_back(new Sort()); 
	tools.push_back(new Split());
	tools.push_back(new Translate());
	tools.push_back(new Validate());

	// Get the one selected
	KffTool * tool = parse_args(argc, argv, tools);

	// The errors of kff-cpp-api are exceptions (invalid file, file that cannot be read or written)
	int status = 0;
	if (tool != nullptr) {
		try {
			tool->exec();
		} catch (const kff::Error & error) {
			cerr << "kff-tools: " << error.what() << endl;
			status = 1;
		}
	}

	for (KffTool * tool : tools)
		delete tool;

	return status;
}

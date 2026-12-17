#include <string>
#include <iostream>
#include <vector>

#include "CLI/CLI.hpp"
#include "kfftools.hpp"


#ifndef INSTR_H
#define INSTR_H

class Instr: public KffTool {
private:
	std::string input_filename;
	std::string output_filename;

	unsigned data_size;
	unsigned k;
	unsigned max_kmerseq;

	std::string delimiter;
  std::string data_delimiter;

	void monofile();
	void multifile();

public:
	Instr();
	void cli_prepare(CLI::App * subapp);
	void exec();
};

#endif
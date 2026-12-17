#include <string>
#include <iostream>
#include <vector>
#include <unordered_map>

#include "CLI/CLI.hpp"
#include "kfftools.hpp"


#ifndef BUCKET_H
#define BUCKET_H

class Bucket: public KffTool {
private:
	std::string input_filename;
	std::string output_filename;

  uint8_t * kmer_buffer;
	uint8_t * data_buffer;
	uint8_t * copy_buffer;

	unsigned complement[4];

public:
	unsigned m;
	bool singleside;

	Bucket(uint8_t m=2, bool revcomp=true);
    Bucket(std::string input_filename, std::string output_filename, uint8_t m = 2, bool revcomp = true);
	~Bucket();
	void cli_prepare(CLI::App * subapp);
	void exec();

	void bucketize(uint8_t * kmer, uint8_t * data, uint64_t k);
	unsigned get_minimizer(const uint8_t * kmer, const uint64_t k, int & position) const;
};

#endif
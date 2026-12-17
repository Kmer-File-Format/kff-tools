#include <string>
#include <fstream>
#include <vector>
#include <unordered_map>
#include <queue>
#include <cstring>
#include <cstdio>
#include <cstdlib>

#include "instr.hpp"
#include "encoding.hpp"
#include "merge.hpp"
#include "sequences.hpp"


using namespace std;



Instr::Instr() {
	input_filename = "";
	output_filename = "";
	data_size = 0;
	k = 0;
	max_kmerseq = 255;
	delimiter = " ";
	data_delimiter = ",";
}

void Instr::cli_prepare(CLI::App * app) {
	this->subapp = app->add_subcommand("instr", "Convert a text kmer file or a text sequence file into a kff file. Kmers or sequences must be 1 per line. If data size is more than 0, then the delimiters are used to split each line.");
	CLI::Option * input_option = subapp->add_option("-i, --infile", input_filename, "A text file with one sequence per line (sequence omitted if its size < k). Empty data is added (size defined by -d option).");
	input_option->required();
	input_option->check(CLI::ExistingFile);
	CLI::Option * output_option = subapp->add_option("-o, --outfile", output_filename, "The kff output file name.");
	output_option->required();
	CLI::Option * k_opt = subapp->add_option("-k, --kmer-size", k, "Mandatory kmer size");
	k_opt->required();
	subapp->add_option("-d, --data-size", data_size, "Data size in Bytes (Default 0, max 8).");
	subapp->add_option("--delimiter", this->delimiter, "Character used as a delimiter between the sequence and the data (default ' ').");
	subapp->add_option("--data-delimiter", this->data_delimiter, "Character used as a delimiter between two kmers data from the same sequence (default ',').");
	subapp->add_option("-m, --max-kmer-seq", max_kmerseq, "The maximum number of kmer that can be inside of sequence in the output (default 255).");
}


/** Read txt sequence file (1 sequence per line)
 */
class TxtSeqStream : public SequenceStream {
private:
  std::fstream fs;
  Binarizer bz;

  unsigned buffer_size;
  uint8_t * seq_buffer;
  uint8_t * data_buffer;

  unsigned k;
  unsigned data_size;
  bool data_present;

  string delimiter;
  string data_delimiter;

  // Current line (kept to reuse its memory)
  string line;
  // Data of the kmers of the current line
  vector<uint8_t> line_data;

public:
  TxtSeqStream(const std::string filename, const uint8_t encoding[4], unsigned k, unsigned data_size, string delim, string data_delim) 
      : fs(filename, std::fstream::in)
      , bz(encoding)
      , buffer_size(1024)
      , seq_buffer(new uint8_t[1024])
      , data_buffer(new uint8_t[(1024 * 4 - k + 1	) * data_size])
      , k(k)
      , data_size(data_size)
      , delimiter(delim)
      , data_delimiter(data_delim)
  {};
  ~TxtSeqStream() {
    this->fs.close();
    delete[] this->seq_buffer;
    delete[] this->data_buffer;
  }

	unsigned next_sequence(uint8_t * & seq, uint8_t * & data) {
		// Verify stream integrity
		if (not this->fs)
			return 0;

		// read next sequence
		getline(this->fs, line);
		if (line.size() == 0)
			return 0;

		// Get the split limit
		size_t seq_size = 0;
		if (this->data_size == 0)
			seq_size = line.size();
		else {
			seq_size = line.find(this->delimiter);
			if (seq_size == string::npos) {
				cerr << "Delimiter not found in" << endl << "\t" << line << endl;
				exit(1);
			}
		}

		unsigned nb_kmers = seq_size - k + 1;

		// Update buffers
		if (seq_size > this->buffer_size * 4) {
			delete[] this->seq_buffer;
			this->buffer_size = (seq_size + 3) / 4;
			this->seq_buffer = new uint8_t[this->buffer_size];

			delete[] this->data_buffer;
			this->data_buffer = new uint8_t[(seq_size - k + 1) * this->data_size];
		}
		// convert/copy the sequence
		this->bz.translate(line, seq_size, this->seq_buffer);
		seq = this->seq_buffer;

		// If counts (one value per kmer, stored in a buffer sized for the line)
		if (this->data_size > 0 and seq_size >= k) {
			this->line_data.resize((size_t)nb_kmers * this->data_size);
			data = this->line_data.data();
			char * str_data = (char *)line.c_str() + seq_size + 1;

			for (unsigned i=0 ; i<nb_kmers ; i++) {
				unsigned long count = strtoul(str_data, &str_data, 10);
				str_data += 1;
				for (unsigned d=0 ; d<this->data_size ; d++) {
					data[data_size * i + (data_size-1-d)] = (uint8_t)count & 0xFF;
					count >>= 8;
				}
			}
		}

		return seq_size;
	}

	int next_sequence(uint8_t * & seq, unsigned max_seq_size, uint8_t * & data, unsigned max_data_size) {
		return this->next_sequence(seq, data);
  }
};



void Instr::exec() {
	// Open a KFF for output
	Kff_file outfile(this->output_filename, "w");
	// Write needed variables
	Section_GV sgv(&outfile);
	sgv.write_var("k", this->k);
	sgv.write_var("data_size", this->data_size);
	sgv.write_var("ordered", 0);
	sgv.write_var("max", this->max_kmerseq);
	sgv.close();

	// Open the input seq stream
	const uint8_t encoding[4] = {0, 1, 3, 2};
	TxtSeqStream stream(input_filename, encoding, this->k, this->data_size, this->delimiter, this->data_delimiter);

	// Write the sequences inside of a raw section
	Section_Raw sr(&outfile);

	uint8_t * seq;
	// Slices of max kmers: max + k - 1 nucleotides (+ 1 byte needed by subsequence())
	uint8_t * sub_seq = new uint8_t[(max_kmerseq + k - 1 + 3) / 4 + 1];
	// Data of the kmers of the line (array owned by the stream)
	uint8_t * data = nullptr;
	unsigned seq_size = 0;
	// read the next line from the txt file
	while ((seq_size = stream.next_sequence(seq, data)) > 0) {
		// Sequence too small
		if (seq_size < k)
			continue;
		
		unsigned nb_kmers = seq_size - this->k + 1;
		// Full sequence copy
		if (nb_kmers <= this->max_kmerseq) {
			sr.write_compacted_sequence(seq, seq_size, data);
		} else {
			// Sequence saved slice per slice
			unsigned first_nucl = 0;
			while (nb_kmers > 0) {
				unsigned nb_kmer_copied = min(nb_kmers, this->max_kmerseq);
				unsigned copy_size = nb_kmer_copied + (k - 1);
				
				unsigned last_nucl = first_nucl + (copy_size - 1);
				subsequence(seq, seq_size, sub_seq, first_nucl, last_nucl);
				// Data of the kmers of the slice (the first kmer starts at first_nucl)
				uint8_t * slice_data = data == nullptr ? nullptr : data + (size_t)first_nucl * data_size;
				first_nucl = last_nucl + 1 - (k - 1);

				// Write the sequence
				sr.write_compacted_sequence(sub_seq, copy_size, slice_data);

				// reduce the number of remaining kmers
				nb_kmers -= nb_kmer_copied;
			}
		}
	}
	sr.close();

	delete[] sub_seq;
	outfile.close();
}


// void Instr::exec() {
// 	// reset data size to 0 if data are not counts
// 	if (this->is_counts) {
// 		this->max_kmerseq = 1;
// 	} else
// 		this->data_size = 0;

// 	// Open a KFF for output
// 	Kff_file outfile(this->output_filename, "w");
// 	// Write needed variables
// 	Section_GV sgv(&outfile);
// 	sgv.write_var("k", this->k);
// 	sgv.write_var("data_size", this->data_size);
// 	sgv.write_var("ordered", 0);
// 	sgv.write_var("max", this->max_kmerseq);
// 	sgv.close();

// 	// Open the input seq stream
// 	const uint8_t encoding[4] = {0, 1, 3, 2};
// 	TxtSeqStream stream(input_filename, encoding);
// 	if (this->is_counts)
// 		stream.set_counts(this->k, this->data_size);

// 	// Write the sequences inside of a raw section
// 	Section_Raw sr(&outfile);

// 	uint8_t * seq;
// 	uint8_t * sub_seq = new uint8_t[(max_kmerseq + 3) / 4];
// 	uint8_t * data = new uint8_t[data_size];
// 	unsigned seq_size = 0;
// 	// read the next line from the txt file
// 	while ((seq_size = stream.next_sequence(seq, data)) > 0) {
// 		// Sequence too small
// 		if (seq_size < k)
// 			continue;
		
// 		unsigned nb_kmers = seq_size - this->k + 1;
// 		// Full sequence copy
// 		if (nb_kmers <= this->max_kmerseq) {
// 			sr.write_compacted_sequence(seq, seq_size, data);
// 			continue;
// 		}

// 		// Sequence saved slice per slice
// 		unsigned first_nucl = 0;
// 		while (nb_kmers > 0) {
// 			unsigned nb_kmer_copied = min(nb_kmers, this->max_kmerseq);
// 			unsigned copy_size = nb_kmer_copied + (k - 1);
			
// 			unsigned last_nucl = first_nucl + (copy_size - 1);
// 			subsequence(seq, seq_size, sub_seq, first_nucl, last_nucl);
// 			first_nucl = last_nucl + 1 - (k - 1);

// 			// Write the sequence
// 			sr.write_compacted_sequence(sub_seq, copy_size, data);

// 			// reduce the number of remaining kmers
// 			nb_kmers -= nb_kmer_copied;
// 		}
// 	}
// 	sr.close();

// 	delete[] sub_seq;
// 	delete[] data;
// 	outfile.close();
// }


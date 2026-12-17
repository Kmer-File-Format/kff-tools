#include <vector>
#include <string>

#include <charconv>

#include "validate.hpp"


using namespace std;


/* Appends the decimal value to text (as cout << value) */
static inline void append_uint(string & text, uint64_t value) {
	char digits[24];
	text.append(digits, to_chars(digits, digits + sizeof(digits), value).ptr - digits);
}

/* Appends the nucleotides of the sequence (as Stringifyer::translate()) */
static inline void append_nucleotides(string & text, const Stringifyer & strif, const uint8_t * sequence, size_t nucl_length) {
	const size_t start = text.size();
	text.resize(start + nucl_length + 4);
	char * end = strif.write(sequence, nucl_length, &text[start]);
	text.resize(end - text.data());
}




Validate::Validate() : input_filename(" ")
										 , index_only(false)
										 , verbose(false)
{};

void Validate::cli_prepare(CLI::App * app) {
	this->subapp = app->add_subcommand("validate", "Read the input file and tell if some values are unexpected.");
	CLI::Option * input_option = subapp->add_option("-i, --infile", input_filename, "The file to copy");
	input_option->required();
	input_option->check(CLI::ExistingFile);

	subapp->add_flag("--index-only", index_only, "Restrict the verification to the index only.");
	subapp->add_flag("-v, --verbose", verbose, "Print all the validation process instead of only unexpected values.");
}

void Validate::exec() {
	try {
		Kff_file infile(input_filename, "r");
		this->strif = Stringifyer(infile.encoding);

		if (verbose) {
			cout << "=== Header ===" << '\n';
			// Important values
			cout << "-> KFF file version " << (unsigned)infile.major_version << "." << (unsigned)infile.minor_version << '\n';
			cout << "-> Encoding: A=" << (unsigned)infile.encoding[0] << " C=" << (unsigned)infile.encoding[1] << " G=" << (unsigned)infile.encoding[2] << " T=" << (unsigned)infile.encoding[3] << '\n';
			cout << "-> Uniqueness: " << (unsigned)infile.uniqueness << '\n';
			cout << "-> Canonicity: " << (unsigned)infile.canonicity << '\n';


			// Metadata
			cout << "-> Metadata (" << ((unsigned)infile.metadata_size) << "B)" << '\n';
			uint8_t * metadata = new uint8_t[infile.metadata_size];
			infile.read_metadata(metadata);
			for (unsigned i=0 ; i<infile.metadata_size ; i++) {
				cout << (unsigned)metadata[i] << "\t";
				if (i % 16 == 15)
					cout << '\n';
			}
			if (infile.metadata_size % 16 != 0)
				cout << '\n';
			delete[] metadata;

			cout << '\n';
		}

		char section_type = infile.read_section_type();
		while(infile.tellp() < infile.end_position) {
			if (verbose)
				cout << "=== Section " << section_type << " ===" << '\n';

			// Global variable section
			if (section_type == 'v') {
				Section_GV sgv(&infile);

				if (verbose) {
					cout << "Start Byte " << sgv.beginning << '\n';
					cout << "-> " << sgv.nb_vars << " variables" << '\n';
					for (auto tuple : sgv.vars) {
						cout << tuple.first << " = " << tuple.second << '\n';
					}
				}

				sgv.close();
			}
			// Index section
			else if (section_type == 'i') {
				if (not this->is_valid_i_section(infile))
					exit(1);
			}
			// Raw sequence section
			else if (section_type == 'r') {
				if (not this->is_valid_r_section(infile))
					exit(1);
			}
			// Minimizer sequence section
			else if (section_type == 'm') {
				if (not this->is_valid_m_section(infile))
					exit(1);
			}
			// Unknown section
			else {
				cerr << "/!\\ Unknown section " << section_type << " (uint value " << (unsigned)section_type << ")" << endl;
				exit(1);
			}

			if (verbose)
				cout << '\n';
			section_type = infile.read_section_type();
		}

		char kff[3];
		infile.read((uint8_t *)kff, 3);
		if (kff[0] != 'K' or kff[1] != 'F' or kff[2] !='F')
			cout << "No KFF signature found at the end of the file. The file must be corrupted." << '\n';

		if (infile.tellp() < infile.end_position + 3) {
			cout << "/!\\ Remaining bytes at the end of the file !" << '\n';
		}
		infile.close();
		if (verbose)
			cout << "=== End of the file ===" << "\n\n";

		cout << "No problem detected" << '\n';
	} catch (const kff::Error & error) {
		// Invalid file (kff::FormatError) or file that cannot be read (kff::IoError)
		cerr << "/!\\ " << error.what() << endl;
		exit(1);
	}
}

bool Validate::is_valid_r_section(Kff_file & infile) {
	Section_Raw sr(&infile);

	unsigned k = infile.global_vars["k"];
	unsigned max = infile.global_vars["max"];
	unsigned data_size = infile.global_vars["data_size"];

	if (verbose) {
		cout << "Start Byte " << sr.beginning << '\n';
		cout << "-> Number of blocks: " << sr.nb_blocks << '\n';
	}

	unsigned max_nucl = k + max - 1;
	uint8_t * seq_bytes = new uint8_t[max_nucl / 4 + 1];
	uint8_t * data_bytes = new uint8_t[data_size * max];
	string text;

	for (uint64_t i=0 ; i<sr.nb_blocks ; i++) {
		if (infile.tellp() >= infile.end_position) {
			cerr << "/!\\ End of the file reached before the end of the section." << endl;
			exit(1);
		}
		unsigned nb_kmers = sr.read_compacted_sequence(seq_bytes, data_bytes);

		if (nb_kmers == 0) {
			cerr << "Block containing 0 kmer detected." << endl;
			exit(1);
		}

		if (verbose) {
			// The lines of the block in a buffer, written at once
			text.clear();
			text += "* Number of kmers: ";
			append_uint(text, nb_kmers);
			text += '\n';
			append_nucleotides(text, strif, seq_bytes, k + nb_kmers - 1);
			text += '\n';

			if (data_size != 0) {
				text += "data array: ";
				for (unsigned i_data=0 ; i_data<nb_kmers ; i_data++) {
					if (i_data > 0)
						text += ",\t";

					text += '[';
					for (unsigned b_idx=0 ; b_idx<data_size ; b_idx++) {
						if (b_idx > 0)
							text += '\t';
						append_uint(text, data_bytes[data_size*i_data+b_idx]);
					}
					text += ']';
				}
				text += '\n';
			}
			cout.write(text.data(), text.size());
		}
	}

	delete[] seq_bytes;
	delete[] data_bytes;

	return true;
}


bool Validate::is_valid_m_section(Kff_file & infile) {
	Section_Minimizer sm(&infile);

	unsigned k = infile.global_vars["k"];
	unsigned m = infile.global_vars["m"];
	unsigned max = infile.global_vars["max"];
	unsigned data_size = infile.global_vars["data_size"];

	if (verbose) {
		cout << "Start Byte " << sm.beginning << '\n';
		cout << "-> Minimizer: " << strif.translate(sm.minimizer, m) << '\n';
		cout << "-> Number of blocks: " << sm.nb_blocks << '\n';
		cout << '\n';
	}

	unsigned max_nucl = k - m + max - 1;
	uint8_t * seq_bytes = new uint8_t[max_nucl / 4 + 1];
	uint8_t * data_bytes = new uint8_t[data_size * max];
	string text, seq;

	for (unsigned i=0 ; i<sm.nb_blocks ; i++) {
		if (infile.tellp() >= infile.end_position) {
			cerr << "/!\\ End of the file reached before the end of the section." << endl;
			return false;
		}
		uint64_t mini_pos;
		unsigned nb_kmers = sm.read_compacted_sequence_without_mini(seq_bytes, data_bytes, mini_pos);

		if (nb_kmers == 0) {
			cerr << "Block containing 0 kmer detected." << endl;
			return false;
		}

		if (mini_pos > k - m + nb_kmers) {
			cerr << "* minimizer position out of sequence. position=" << mini_pos << " , skmer_size=" <<  (k-m+nb_kmers) << endl;
		}

		if (verbose) {
			// Lines of the block in a buffer. The part before the second substr() (which can throw
			// for an invalid position) is written first, as the chain of << did.
			text.clear();
			text += "* minimizer position: ";
			append_uint(text, mini_pos);
			text += "\tNumber of kmers: ";
			append_uint(text, nb_kmers);
			text += '\n';
			seq.clear();
			append_nucleotides(seq, strif, seq_bytes, k - m + nb_kmers - 1);
			text.append(seq, 0, mini_pos);
			text += '|';
			cout.write(text.data(), text.size());
			text.clear();
			text += seq.substr(mini_pos, k - m + nb_kmers - 1 - mini_pos);
			text += '\n';
			if (data_size != 0) {
				text += "data array: ";
				for (unsigned i_data=0 ; i_data<nb_kmers ; i_data++) {
					text += '[';
					for (unsigned b_idx=0 ; b_idx<data_size ; b_idx++) {
						if (b_idx > 0)
							text += '\t';
						append_uint(text, data_bytes[data_size*i_data+b_idx]);
					}
					text += "],\t";
				}
				text += '\n';
			}
			cout.write(text.data(), text.size());
		}
	}

	delete[] seq_bytes;
	delete[] data_bytes;

	return true;		
}


bool Validate::is_valid_i_section(Kff_file & infile) {
	Section_Index si(&infile);
	long end_byte = si.beginning + 17 + 9 * si.index.size();

	if (this->verbose) {
		cout << "Start Byte " << si.beginning << '\n';
		cout << "Section\trelative\tabsolute" << '\n';
	}

	for (const auto & pair : si.index) {
		if (this->verbose)
			cout << pair.second << "\t" << pair.first << "\t" << (end_byte + pair.first) << '\n';

		// Jump to the section
		long section_pos = end_byte + pair.first;
		long current_pos = infile.tellp();
		infile.jump_to(section_pos);
		// Read the byte at this position
		uint8_t type = 0;
		infile.read(&type, 1);
		if (type != pair.second) {
			cerr << "Wrong section at position " << section_pos << ". Found a section " << type << endl;
			return false;
		}
		// Go back to previous position
		infile.jump_to(current_pos);
	}

	if (this->verbose) {
		cout << "Next index position " << si.next_index << '\n';
	}
	
	if (si.next_index != 0) {
		// Jump to the section
		long section_pos = end_byte + si.next_index;
		long current_pos = infile.tellp();
		infile.jump_to(section_pos);
		// Read the byte at this position
		uint8_t type = 0;
		infile.read(&type, 1);
		if (type != 'i') {
			cerr << end_byte << " " << si.next_index << endl;
			cerr << "No index found at position " << section_pos << "." << endl;
			return false;
		}
		// Go back to previous position
		infile.jump_to(current_pos);
	}

	si.close();
	return true;
}


#include <cstring>
#include <cassert>
#include <algorithm>

#include "sequences.hpp"
#include "skmers.hpp"


using namespace std;


/* Bitshift to the left all the bits in the array with a maximum of 7 bits.
 * Overflow on the left will be set into the previous cell.
 */
void leftshift8(uint8_t * bitarray, size_t length, size_t bitshift) {
	assert(bitshift < 8);

	for (uint64_t i=0 ; i<length-1 ; i++) {
		bitarray[i] = (bitarray[i] << bitshift) | (bitarray[i+1] >> (8-bitshift));
	}
	bitarray[length-1] <<= bitshift;
}

/* Similar to the previous function but on the right */
void rightshift8(uint8_t * bitarray, size_t length, size_t bitshift) {
	assert(bitshift < 8);

	for (uint64_t i=length-1 ; i>0 ; i--) {
		bitarray[i] = (bitarray[i-1] << (8-bitshift)) | (bitarray[i] >> bitshift);
	}
	bitarray[0] >>= bitshift;
}

/* Fusion to bytes into one.
 * The merge_index higher bits are from left_bits the others from right_bits
 */
uint8_t fusion8(uint8_t left_bits, uint8_t right_bits, size_t merge_index) {
	uint8_t mask = 0xFF << (8-merge_index);
	return (left_bits & mask) | (right_bits & ~mask);
}

int KffSeqStream::next_sequence(uint8_t * & seq, unsigned max_seq_size, uint8_t * & data, unsigned max_data_size) {
// int KffSeqStream::next_sequence(uint8_t * & seq, unsigned max_seq_size, uint8_t * & data, unsigned max_data_size) {
	if (this->reader.has_next()) {
		unsigned max_seq = this->reader.k + this->reader.max - 1;
		unsigned max_data = this->reader.max * this->reader.data_size;
		if (max_seq_size < max_seq or max_data_size < max_data)
			return -1;
		else
			return this->reader.next_block(seq, data);
	}

	return 0;
}




// #include <iostream>
void subsequence(const uint8_t * sequence, const unsigned seq_size, uint8_t * extracted, const unsigned begin_nucl, const unsigned end_nucl) {
	// Extract the correct slice
	unsigned seq_left_offset = (4 - seq_size % 4) % 4;
	unsigned extract_start_byte = (seq_left_offset + begin_nucl) / 4;
	unsigned extract_stop_byte = (seq_left_offset + end_nucl) / 4;

	memcpy(extracted, sequence + extract_start_byte, extract_stop_byte - extract_start_byte + 1);

	// Align the bits
	unsigned extract_left_offset = (seq_left_offset + begin_nucl) % 4;
	unsigned extract_right_offset = (seq_size - end_nucl - 1) % 4;

	if (extract_right_offset < 4 - extract_left_offset) {
		rightshift8(extracted, extract_stop_byte - extract_start_byte + 1, extract_right_offset * 2);
	} else {
		leftshift8(extracted, extract_stop_byte - extract_start_byte + 1, (4 - extract_right_offset) * 2);
	}
}


int sequence_compare(const uint8_t * seq1, const unsigned seq1_size,
											const unsigned seq1_start, const unsigned seq1_stop,
											const uint8_t * seq2, const unsigned seq2_size,
											const unsigned seq2_start, const unsigned seq2_stop) {

	// If inequal size
	if (seq1_stop - seq1_start != seq2_stop - seq2_start)
		return (seq1_stop - seq1_start) < (seq2_stop - seq2_start) ? -1 : 1;

	// Extraction of the subsequences, right aligned (subsequence() needs one more byte)
	unsigned subseq_size = seq1_stop - seq1_start + 1;
	unsigned subseq_bytes = (subseq_size + 3) / 4;

	// Stack memory for the usual sizes (up to 120 nucleotides)
	uint8_t local1[32], local2[32];
	uint8_t * heap = subseq_bytes + 1 > 32 ? new uint8_t[2 * (subseq_bytes + 1)] : nullptr;
	uint8_t * subseq1 = heap ? heap : local1;
	uint8_t * subseq2 = heap ? heap + subseq_bytes + 1 : local2;

	subsequence(seq1, seq1_size, subseq1, seq1_start, seq1_stop);
	subsequence(seq2, seq2_size, subseq2, seq2_start, seq2_stop);

	// comparison of the subsequences (same size), the padding bits of the first byte are ignored
	int return_val = 0;
	uint8_t mask = subseq_size % 4 == 0 ? 0xFF : (1 << (2 * (subseq_size % 4))) - 1;
	if ((subseq1[0] & mask) != (subseq2[0] & mask))
		return_val = (subseq1[0] & mask) < (subseq2[0] & mask) ? -1 : 1;

	// All following bytes
	for (unsigned b=1 ; b<subseq_bytes and return_val==0 ; b++) {
		if (subseq1[b] != subseq2[b]) {
			return_val = subseq1[b] < subseq2[b] ? -1 : 1;
		}
	}

	delete[] heap;
	return return_val;
}


SlidingWindow::SlidingWindow(uint64_t window_size, const uint8_t * seq, uint64_t seq_size, uint64_t start_idx, uint8_t encoding[4])
							: fwd(0), rev(0), seq(seq), window_size(window_size)
{
	this->seq_offset = (4 - (seq_size % 4)) % 4;
	this->idx = this->seq_offset + start_idx;

	// Init a mask of the window size
	if (window_size == 32)
		this->mask = 0xFFFFFFFFFFFFFFFFul;
	else
		this->mask = (1ul << (2 * window_size)) - 1;

	// Prepare the complement table
	this->complement[encoding[0]] = encoding[3];
	this->complement[encoding[1]] = encoding[2];
	this->complement[encoding[2]] = encoding[1];
	this->complement[encoding[3]] = encoding[0];

	// Init the first w-mer
	for (uint64_t i=0 ; i<window_size ; i++)
		this->next_char();
};


/** Compute the next forward and reverse sequence. You have to be sure that there are remaining nucleotides in the sequence.
**/
void SlidingWindow::next_char()
{
	// Extract nucleotide
	uint64_t byte_idx = this->idx / 4;
	uint64_t bit_shift = 2 * (3 - (this->idx % 4));
	uint64_t nucl = (this->seq[byte_idx] >> bit_shift) & 0b11;

	// Update candidate
	this->fwd <<= 2;
	this->fwd  += nucl;
	this->fwd  &= this->mask;

	nucl = this->complement[nucl];
	this->rev >>= 2;
	this->rev += nucl << (2 * (window_size - 1));

	this->idx += 1;
};


/** Copy and return the input kmer without its minimizer.
 * @param The sequence containing the kmer.
 * @param seq_size Sequence size. Allows to know the number of useless bits at the begining.
 * @param start_idx Start (in nucleotides) of the kmer inside of the sequence.
 * @param k kmer size
 * @param mini_pos Minimizer position inside of the sequence
 * @param m Minimizer size
 * @return A memory allocated sequence of size k-m
 **/
uint8_t * remove_mini(const uint8_t * seq, uint64_t seq_size, uint64_t start_idx, uint64_t k, uint64_t mini_pos, uint64_t m)
{
	uint64_t seq_offset = (4 - (seq_size % 4)) % 4;
	uint64_t subseq_offset = (4 - ((k - m) % 4)) % 4;

	// init the sub sequence
	uint8_t * subseq = new uint8_t[(k - m + 3) / 4];
	memset(subseq, 0, (k - m + 3) / 4);

	// Prefix
	for (uint64_t nucl_idx=0 ; nucl_idx<mini_pos ; nucl_idx++)
	{
		uint64_t seq_idx = start_idx + nucl_idx;
		uint64_t abs_seq_idx = seq_idx + seq_offset;

		// Extract the nucleotide
		uint64_t seq_byte = abs_seq_idx / 4;
		uint64_t seq_bit = 2 * (3 - (abs_seq_idx % 4));
		uint64_t nucl = (seq[seq_byte] >> seq_bit) & 0b11;

		uint64_t subseq_idx = nucl_idx;
		uint64_t abs_subseq_idx = subseq_idx + subseq_offset;

		// Insert the nucleotide
		uint64_t subseq_byte = abs_subseq_idx / 4;
		uint64_t subseq_bit = 2 * (3 - (abs_subseq_idx % 4));
		subseq[subseq_byte] |= nucl << subseq_bit;
	}

	// Suffix
	for (uint64_t nucl_idx=mini_pos+m ; nucl_idx<k ; nucl_idx++)
	{
		uint64_t seq_idx = start_idx + nucl_idx;
		uint64_t abs_seq_idx = seq_idx + seq_offset;

		// Extract the nucleotide
		uint64_t seq_byte = abs_seq_idx / 4;
		uint64_t seq_bit = 2 * (3 - (abs_seq_idx % 4));
		uint64_t nucl = (seq[seq_byte] >> seq_bit) & 0b11;

		uint64_t subseq_idx = nucl_idx-m;
		uint64_t abs_subseq_idx = subseq_idx + subseq_offset;

		// Insert the nucleotide
		uint64_t subseq_byte = abs_subseq_idx / 4;
		uint64_t subseq_bit = 2 * (3 - (abs_subseq_idx % 4));
		subseq[subseq_byte] |= nucl << subseq_bit;
	}

	return subseq;
};


/** Compute the position of the minimizer inside of the kmer starting at position start_idx
 * @param seq A 2-bits encoded sequence of nucleotides
 * @param seq_size Size of the sequence in nucleotides. If not multiple of 4, the first seq byte
 * contains non used bits.
 * @param start_idx First nucleotide to look at inside the sequence. Non used bits are 
 * automatically skipped.
 * @return index of the minimizer in the sequence. If the minimizer is on the reverse side, the 
 * return value is (- 1 - index)
 **/
int64_t MinimizerSearcher::kmer_minimizer_compute(const uint8_t * seq, uint64_t seq_size, uint64_t start_idx)
{
	uint64_t mini = 0;
	bool multi_mini = false;
	uint64_t leftmost_mini = 0;

	return this->kmer_minimizer_compute(seq, seq_size, start_idx, mini, multi_mini, leftmost_mini);
}

/** Compute the position of the minimizer inside of the kmer starting at position start_idx
 * @param seq A 2-bits encoded sequence of nucleotides
 * @param seq_size Size of the sequence in nucleotides. If not multiple of 4, the first seq byte
 * contains non used bits.
 * @param start_idx First nucleotide to look at inside the sequence. Non used bits are 
 * automatically skipped.
 * @param mini_value Minimizer value
 * @param multiple_mini True if the minimizer value is present at multiple spots
 * @return index of the minimizer in the sequence. If the minimizer is on the reverse side, the 
 * return value is (- 1 - index)
 **/
int64_t MinimizerSearcher::kmer_minimizer_compute(const uint8_t * seq, uint64_t seq_size, uint64_t start_idx, uint64_t & mini_value, bool & multiple_mini, uint64_t & leftmost_mini)
{
	// Values of the k - m + 1 m-mers of the kmer
	this->kmer_fwd.resize(k - m + 1);
	this->kmer_rev.resize(k - m + 1);
	SlidingWindow window(m, seq, seq_size, start_idx, this->encoding);
	for (uint64_t i=0 ; i<=k-m ; i++) {
		if (i > 0)
			window.next_char();
		this->kmer_fwd[i] = window.fwd;
		this->kmer_rev[i] = window.rev;
	}
	return this->kmer_minimizer_of(this->kmer_fwd.data(), this->kmer_rev.data(), seq, seq_size, start_idx,
	                               mini_value, multiple_mini, leftmost_mini);
}


int64_t MinimizerSearcher::kmer_minimizer_of(const uint64_t * fwd_values, const uint64_t * rev_values, const uint8_t * seq, uint64_t seq_size, uint64_t start_idx, uint64_t & mini_value, bool & multiple_mini, uint64_t & leftmost_mini)
{
	uint64_t fwd_mini = fwd_values[0];
	int64_t fwd_idx = 0;
	uint64_t rev_mini = rev_values[0];
	int64_t rev_idx = 0;

	// Compute all the candidates
	for (int64_t i=1 ; i<=k-m ; i++)
	{
		const uint64_t window_fwd = fwd_values[i];
		const uint64_t window_rev = rev_values[i];
		
		// --- Forward testing ---
		// New minimizer
		if (window_fwd < fwd_mini)
		{
			fwd_mini = window_fwd;
			fwd_idx = i;
		}
		// Equivalent value
		else if (window_fwd <= rev_mini and window_fwd == fwd_mini)
		{
			uint64_t window_interleaved = interleaved_size(k, m, i);
			uint64_t fwd_interleaved = interleaved_size(k, m, fwd_idx);

			// Prefer the longest interleaved (the more central minimizer)
			if (window_interleaved > fwd_interleaved)
			{
				fwd_mini = window_fwd;
				fwd_idx = i;
			}
		}

		// --- Reverse testing ---
		// New minimizer
		if (window_rev < rev_mini)
		{
			rev_mini = window_rev;
			rev_idx = i;
		}
		// Equivalent value
		else if (window_rev <= fwd_mini and window_rev == rev_mini)
		{
			uint64_t window_interleaved = interleaved_size(k, m, k-m-i);
			uint64_t rev_interleaved = interleaved_size(k, m, k-m-rev_idx);

			// Prefer the longest interleaved (the more central minimizer)
			if (window_interleaved > rev_interleaved)
			{
				rev_mini = window_rev;
				rev_idx = i;
			}
		}
	}

	// Final selection fwd/rev
	if (fwd_mini < rev_mini) {
		mini_value = fwd_mini;
		multiple_mini = false;
		return fwd_idx + start_idx;
	}
	else if (rev_mini < fwd_mini) {
		mini_value = rev_mini;
		multiple_mini = false;
		return -1 - rev_idx - start_idx;
	}

	// Equality hell
	uint64_t fwd_interleaved = interleaved_size(k, m, fwd_idx);
	uint64_t rev_interleaved = interleaved_size(k, m, k-m-rev_idx);

	multiple_mini = true;
	mini_value = fwd_mini;
	leftmost_mini = min(fwd_idx, rev_idx);

	if (fwd_interleaved > rev_interleaved)
		return fwd_idx + start_idx;
	else if (rev_interleaved > fwd_interleaved)
		return -1 - rev_idx - start_idx;

	// Minimizer + position equality hell
	// remove_mini(uint8_t * seq, uint64_t seq_size, uint64_t start_idx, uint64_t k, uint64_t mini_pos, uint64_t m)
	uint8_t * fwd_seq = remove_mini(seq, seq_size, start_idx, k, fwd_idx, m);
	uint8_t * rev_seq = remove_mini(seq, seq_size, start_idx, k, rev_idx, m);
	this->rc.rev_comp(rev_seq, k-m);

	// Compare sequences
	int cmp_res = sequence_compare(
						fwd_seq, k-m, 0, k-m-1,
						rev_seq, k-m, 0, k-m-1
	);

	delete[] fwd_seq;
	delete[] rev_seq;

	if (cmp_res <= 0)
		return fwd_idx + start_idx;
	else
		return -1 - rev_idx - start_idx;
}


/* Sliding window on precomputed forward and reverse values of the m-mers */
struct ValuesWindow {
	const uint64_t * fwd_values;
	const uint64_t * rev_values;
	uint64_t pos;
	uint64_t fwd;
	uint64_t rev;

	ValuesWindow(const uint64_t * fwd_values, const uint64_t * rev_values)
		: fwd_values(fwd_values), rev_values(rev_values), pos(0), fwd(fwd_values[0]), rev(rev_values[0]) {}

	void next_char() {
		this->pos += 1;
		this->fwd = this->fwd_values[this->pos];
		this->rev = this->rev_values[this->pos];
	}
};


/* Superkmers of get_skmers(): window gives the forward and reverse values of the m-mers (next_char()
 * moves it to the next one), kmer_minimizer(start, value, multiple, leftmost) computes the
 * minimizer of the kmer at start (kmer_minimizer_compute()). */
template <typename Window, typename KmerMinimizer>
static vector<skmer> split_skmers(Window & window, unsigned k, unsigned m, unsigned seq_size, KmerMinimizer kmer_minimizer) {
	uint64_t unused_mini = 0;
	bool unused_multi = false;
	uint64_t unused_leftmost = 0;

	// Init the first minimizer value
	uint64_t minimizer = min(window.fwd, window.rev);
	int64_t mini_pos = window.fwd < window.rev ? 0 : -1;
	bool multi_mini = window.fwd == window.rev;
	uint64_t left_multi_idx = 0;

	// --- Init the first kmer minimizer ---
	for (uint64_t idx=1 ; idx<=k-m ; idx++)
	{
		window.next_char();

		// Get the last minimizer candidate values
		uint64_t current_mini = min(window.fwd, window.rev);
		bool current_rev = window.rev < window.fwd;
		int64_t current_mini_pos = idx;
		bool current_double_mini = window.rev == window.fwd;

		// New minimizer
		if (current_mini < minimizer)
		{
			mini_pos = current_rev ? -1 -current_mini_pos : current_mini_pos;
			minimizer = current_mini;
			multi_mini = current_double_mini;
			left_multi_idx = idx;
		}
		// Multiple minimizer in the same kmer
		else if (current_mini == minimizer)
		{
			multi_mini = true;
			left_multi_idx = mini_pos;
		}
	}

	// Skmer variables init
	vector<skmer> skmers;
	uint64_t skmer_start = 0;

	// Go through all the kmers to split super kmers
	for(int64_t idx=k-m+1 ; idx<=seq_size-m ; idx++)
	{
		window.next_char();

		// Get the last minimizer candidate values
		uint64_t current_mini = window.fwd;
		int64_t current_mini_pos = idx;
		bool current_double_mini = false;
		if (window.rev <= window.fwd)
		{
			current_mini = window.rev;
			current_mini_pos = -1 - idx;

			if (window.rev == window.fwd)
				current_double_mini = true;
		}

		// New minimizer
		if (current_mini < minimizer)
		{
			// Add the previous skmer to the list
			skmers.push_back({skmer_start, static_cast<uint64_t>(idx+m-2), mini_pos, minimizer});
			// Update the values
			skmer_start = idx + m - k;
			minimizer = current_mini;
			mini_pos = current_mini_pos;
			multi_mini = current_double_mini;
			left_multi_idx = idx;
		}
		// Minimizer out of window
		else if ( ((mini_pos >= 0) and (idx >  mini_pos   + k - m))
			 or   ((mini_pos <  0) and (idx > -mini_pos-1 + k - m)) )
		{
			// Save the previous skmer
			skmers.push_back({skmer_start, static_cast<uint64_t>(idx+m-2), mini_pos, minimizer});
			skmer_start = idx + m - k;

			// Compute new minimizer values
			mini_pos = kmer_minimizer(idx+m-k, minimizer, multi_mini, left_multi_idx);
		}
		// Same minimizer than previously
		else if (current_mini == minimizer)
		{
			// No change on minimizer value
			multi_mini = true;
			left_multi_idx = current_double_mini ? idx : mini_pos;
			
			current_mini_pos = kmer_minimizer(idx+m-k, unused_mini, unused_multi, unused_leftmost);
			// Verify previous skmer continuity
			if (current_mini_pos != mini_pos)
			{
				// Add the previous skmer to the list
				skmers.push_back({skmer_start, static_cast<uint64_t>(idx+m-2), mini_pos, minimizer});
				// Update the values
				skmer_start = idx + m - k;
				mini_pos = current_mini_pos;
			}
		}
		// Cursed case. Recompute everything on each loop (small probability)
		else if (multi_mini)
		{
			// No minimizer value change
			current_mini_pos = kmer_minimizer(idx+m-k, unused_mini, unused_multi, unused_leftmost);
			// Verify previous skmer continuity
			if (current_mini_pos != mini_pos)
			{
				// Add the previous skmer to the list
				skmers.push_back({skmer_start, static_cast<uint64_t>(idx+m-2), mini_pos, minimizer});
				// Update the values
				skmer_start = idx + m - k;
				mini_pos = current_mini_pos;
			}
		}
	}

	// Add last skmer
	skmers.push_back({skmer_start, static_cast<uint64_t>(seq_size-1), mini_pos, minimizer});

	return skmers;
}


vector<skmer> MinimizerSearcher::get_skmers(const uint8_t * seq, const unsigned seq_size) {
	// Forward and reverse values of all the m-mers of the sequence, for the minimizers of kmers
	// computed again
	auto fill_values = [&]() {
		this->window_fwd.resize(seq_size - m + 1);
		this->window_rev.resize(seq_size - m + 1);
		SlidingWindow values(this->m, seq, seq_size, 0, this->encoding);
		for (uint64_t pos=0 ; pos<=seq_size-m ; pos++) {
			if (pos > 0)
				values.next_char();
			this->window_fwd[pos] = values.fwd;
			this->window_rev[pos] = values.rev;
		}
	};
	auto minimizer_from_values = [&](uint64_t start, uint64_t & mini_value, bool & multiple_mini, uint64_t & leftmost_mini) {
		return this->kmer_minimizer_of(this->window_fwd.data() + start, this->window_rev.data() + start, seq, seq_size,
		                               start, mini_value, multiple_mini, leftmost_mini);
	};

	// Long sequences (more kmers than m-mers in a kmer, minimizers computed again on the way):
	// the values are computed first and read by the window
	if (seq_size - k + 1 > k - m) {
		fill_values();
		ValuesWindow window(this->window_fwd.data(), this->window_rev.data());
		return split_skmers(window, k, m, seq_size, minimizer_from_values);
	}

	// Short sequences: sliding window, values computed at the first minimizer computed again
	SlidingWindow window(this->m, seq, seq_size, 0, this->encoding);
	bool values_ready = false;
	auto kmer_minimizer = [&](uint64_t start, uint64_t & mini_value, bool & multiple_mini, uint64_t & leftmost_mini) {
		if (not values_ready) {
			fill_values();
			values_ready = true;
		}
		return minimizer_from_values(start, mini_value, multiple_mini, leftmost_mini);
	};
	return split_skmers(window, k, m, seq_size, kmer_minimizer);
}


vector<skmer> MinimizerSearcher::get_skmers_old(const uint8_t * seq, const unsigned seq_size) {
	this->compute_candidates(seq, seq_size);
	unsigned nb_kmers = seq_size - k + 1;
	this->compute_minimizers(nb_kmers);
	this->compute_skmers(nb_kmers);

	vector<skmer> skmers(this->skmers.size(), {0,0,0,0});

	for (unsigned sk_idx=0 ; sk_idx<this->skmers.size() ; sk_idx++) {
		uint64_t start = this->skmers[sk_idx].first;
		skmers[sk_idx].start_position = start;
		skmers[sk_idx].stop_position = this->skmers[sk_idx].second;
		int64_t mini_pos = this->mini_pos[start];
		skmers[sk_idx].minimizer_position = mini_pos;
		if (mini_pos >= 0)
			skmers[sk_idx].minimizer = this->mini_buffer[mini_pos];
		else {
			mini_pos = - mini_pos - 1;
			skmers[sk_idx].minimizer = this->mini_buffer[this->mini_buffer.size() / 2 + mini_pos];
		}
	}

	return skmers;
}


void MinimizerSearcher::compute_candidates(const uint8_t * seq, const unsigned seq_size) {
	if (seq_size > this->max_seq_size) {
		this->max_seq_size = seq_size;
		this->mini_buffer.resize((max_seq_size - m + 1) * 2, 0);
		this->minis.resize(this->max_seq_size - k + 1, 0);
		this->mini_pos.resize(this->max_seq_size - k + 1, 0);
	}

	unsigned offset = (4 - (seq_size % 4)) % 4;
	uint64_t current_value = 0;
	uint64_t current_rev_value = 0;
	// Compute prefix of first candidate
	for (unsigned i=0 ; i<this->m-1 ; i++) {
		unsigned idx = offset + i;
		unsigned byte_idx = idx/4;
		unsigned nucl_shift = 3 - (idx % 4);

		unsigned nucl = (seq[byte_idx] >> (nucl_shift * 2)) & 0b11;
		current_value = (current_value << 2) + nucl;
		current_rev_value = (current_rev_value >> 2) + (this->rc.reverse[nucl] << (2 * (this->m - 1)));
	}
	
	// Compute minimizer candidates
	uint64_t m_mask = (1 << (this->m*2)) - 1;
	for (unsigned i=this->m-1, kmer_idx=0 ; i<seq_size ; i++, kmer_idx++) {
		unsigned idx = offset + i;
		unsigned byte_idx = idx/4;
		unsigned nucl_shift = 3 - (idx % 4);

		unsigned nucl = (seq[byte_idx] >> (nucl_shift * 2)) & 0b11;
		current_value = ((current_value << 2) + nucl) & m_mask;
		current_rev_value = (current_rev_value >> 2) + this->nucl_rev[idx%4][seq[byte_idx]];//(this->rc.reverse[nucl] << (2 * (m - 1)));
		this->mini_buffer[kmer_idx] = current_value;
		this->mini_buffer[this->mini_buffer.size()/2 + kmer_idx] = current_rev_value;
    }
}


void MinimizerSearcher::compute_minimizers(const unsigned nb_kmers) {
    // Compute the minimizer of each sliding window of size k - m
    unsigned max_nb_candidates = this->mini_buffer.size()/2;
    for (unsigned i=0 ; i<nb_kmers ; i++) {
        auto smallest_fwd = min_element(
			this->mini_buffer.begin() + i,
			this->mini_buffer.begin()+i+(k-m)+1
		);
        auto smallest_rev = smallest_fwd;
        if (not this->single_side) {
            smallest_rev = min_element(
				this->mini_buffer.begin()+max_nb_candidates+i,
				this->mini_buffer.begin()+max_nb_candidates+i+(k-m)+1
			);
        }

        int64_t mini_pos = INT64_MAX;


		if (this->single_side or (*smallest_fwd) < (*smallest_rev)) {
			mini_pos = smallest_fwd - this->mini_buffer.begin();
		}

		else if ((*smallest_fwd) == (*smallest_rev)) {
			if (smallest_fwd < smallest_rev) {
				mini_pos = smallest_fwd - this->mini_buffer.begin();
			} else if (smallest_fwd > smallest_rev) {
				mini_pos = - (smallest_rev - (this->mini_buffer.begin() + this->mini_buffer.size() / 2)) - 1;
			} else { // smallest_fwd == smallest_rev, taking the smallest one
                for (uint64_t j = 0; j < k - m + 1; j++) {
                    if (mini_buffer[i + j] < mini_buffer[i + max_nb_candidates + j]) {
                        mini_pos = smallest_fwd - this->mini_buffer.begin();
                        break;
                    } else if (mini_buffer[i + j] > mini_buffer[i + max_nb_candidates + j]) {
                        mini_pos = - (smallest_rev - (this->mini_buffer.begin() + this->mini_buffer.size() / 2)) - 1;
                        break;
                    }
                }
            }
		}

        else {
            mini_pos = - (smallest_rev - (this->mini_buffer.begin() + this->mini_buffer.size() / 2)) - 1;
        }

        this->mini_pos[i] = mini_pos;
    }
}

void MinimizerSearcher::compute_skmers(const unsigned nb_kmers) {
	this->skmers.clear();

	unsigned last_mini_start = 0;
	for (unsigned idx=1 ; idx<nb_kmers ; idx++) {
		if (this->mini_pos[idx] != this->mini_pos[last_mini_start]) {
			this->skmers.emplace_back(last_mini_start, idx - 1 + this->k - 1);
			last_mini_start = idx;
		}
	}
	this->skmers.emplace_back(last_mini_start, nb_kmers - 1 + this->k - 1);
}


uint64_t seq_to_uint(const uint8_t * seq, unsigned seq_size) {
	unsigned nucl_to_extract = seq_size;
	if (nucl_to_extract > 32)
		nucl_to_extract = 32;

	unsigned seq_offset = (4 - (seq_size % 4)) % 4;
	unsigned seq_bytes = (seq_size + 3) / 4;
	unsigned useless_seq_nucl = seq_size - nucl_to_extract;

	unsigned suff_offset = (4 - (nucl_to_extract % 4)) % 4;
	unsigned mask = (1 << (2 * (4 - suff_offset))) - 1;
	unsigned suff_first_byte = (seq_offset + useless_seq_nucl) / 4;

	uint64_t val = seq[suff_first_byte] & mask;
	for (unsigned idx=suff_first_byte+1 ; idx<seq_bytes ; idx++) {
		val <<= 8;
		val += seq[idx];
	}

	return val;
}


uint64_t subseq_to_uint(const uint8_t * seq, unsigned seq_size, unsigned start_nucl, unsigned end_nucl) {
	// Trunkate too long sequences
	if (end_nucl - start_nucl + 1 > 32)
		start_nucl = end_nucl - 31;

	// Determine boundary bytes
	unsigned seq_offset = (4 - (seq_size % 4)) % 4;
	unsigned first_sub_byte = (seq_offset + start_nucl) / 4;
	unsigned last_sub_byte = (seq_offset + end_nucl) / 4;

	if (first_sub_byte == last_sub_byte) {
		uint64_t val = seq[first_sub_byte];
		unsigned shift = 2 * (3 - (seq_offset + end_nucl) % 4);
		unsigned mask = (1 << ((end_nucl - start_nucl + 1) * 2)) - 1;
		return (val >> shift) & mask;
	}

	// First byte integration
	unsigned mask = (1 << (2 * (4 - ((seq_offset + start_nucl) % 4)))) - 1;
	uint64_t sub_val = seq[first_sub_byte] & mask;

	// Middle bytes
	for (unsigned b=first_sub_byte+1 ; b<last_sub_byte ; b++) {
		sub_val <<= 8;
		sub_val += seq[b];
	}

	// End byte
	unsigned last_shift = (seq_size - end_nucl - 1) % 4;
	uint8_t end_byte = seq[last_sub_byte] >> (2 * last_shift);
	sub_val <<= 2 * (4 - last_shift);
	sub_val += end_byte;

	return sub_val;
}


void uint_to_seq(unsigned seq, uint8_t * bin_seq, unsigned size) {
	unsigned seq_bytes = (size + 3) / 4;

	for (int idx=seq_bytes-1 ; idx>=0 ; idx--) {
		bin_seq[idx] = seq & 0b11111111;
		seq >>= 8;
	}
}
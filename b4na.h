#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>


enum b4na_na {
	B4NA_A = 1,
	B4NA_C = 2,
	B4NA_G = 4,
	B4NA_T = 8,
	B4NA_R = B4NA_A | B4NA_G,
	B4NA_Y = B4NA_C | B4NA_T,
	B4NA_K = B4NA_G | B4NA_T,
	B4NA_M = B4NA_A | B4NA_C,
	B4NA_S = B4NA_C | B4NA_G,
	B4NA_W = B4NA_A | B4NA_T,
	B4NA_B = 15 & ~B4NA_A,
	B4NA_D = 15 & ~B4NA_C,
	B4NA_H = 15 & ~B4NA_G,
	B4NA_V = 15 & ~B4NA_T,
	B4NA_N = 15
	// in base 4 representations, A, C, G, and T are represented by
	// 0, 1, 2, and 3, respectively.
};

struct b4na_dict {
	uint32_t	 index;	// index of Nucleic Acid
	uint32_t	 value;	// value (except A, C, G, T)
	// values bigger than 15 are used for NNN...NNN blocks:
	// 16 = NN    at indices index, index + 1
	// 17 = NNN   at indices index, index + 1, index + 2
	// ...
};

struct b4na {
	char		 magic[4];	// "B4NA"
	uint32_t	 last_na_index;	// index of last NA
	uint32_t	 left_mask;	// see below
	uint32_t	 index_count;	// total number of indices
	uint32_t	 max_ig_length;	// max index group length
	int32_t		 nseq;		// number of sequences
	int32_t		 _shift;	// see below
	int32_t		 ndict;		// number of non-ACGTs
	struct b4na_dict dict[];	// non-ACGTs
	// data are stored in this schema:
	// struct b4na
	// struct b4na_dict array of length b4na.ndict
	// struct b4na_seq array of length b4na.nseq (see below)
	// uint32_t array of length b4na.index_length
	// uint8_t array of length b4na.last_na_index / 4 + 1
	//
	// b4na.left_mask represents a pattern for kmer selection.
	// for kmer calculation at an index, NAs are selected by
	// left_mask's pattern, then we assign A/C/G/T to 0-3 values in
	// base 4, and finally prepend a 3 to the left side:
	//     index   = 10
	//     mask    = 110101  (bit #i is related to NA at index +- i)
	//     pattern = ##_#_#_#_##  (pattern is always palindrome)
	//
	//                0    5   10   15
	//     sequence = ACCGTATTACGGCAATGTAC...
	//                     ##_#_#_#_##
	//                     AT A G C AT
	//     kmer =       3  03 0 2 1 03   (base 4)
	//     kmer =      1100110010010011  (base 2)
	//
	// invalid kmers are represented by zero value.
	// length of a valid kmer is always an odd integer between
	// 1 and 31, inclusive (length of sample kmer above is 7).
};

struct b4na_seq {
	uint32_t	 first_index;	// index of first part 
	uint32_t	 last_index;	// index of last part
	char		 description[];	// sequence's description
	// actual size of struct is (1 << b4na._shift) bytes
};

struct b4na_group {
	const uint32_t	*index;		// indices
	uint32_t	 length;	// number of indices
};

struct b4na_ii {
	uint32_t	 cum_size[1 << 30];
	uint32_t	 high_key[];
	// index for indices.
	// cum_size determines end of each group.
	// groups will be determined by replacing
	// all Cs by T and all Gs by A in uniform kmers.
	// high_key determines C and G values of uniform kmers.
	// so C/T or G/A are determined by group indices,
	// while C/A or T/G are determind by high_key values.
};

const struct b4na *b4na_cast(const void *p, size_t size);
int32_t		 b4na_find_seq(const struct b4na *b, uint32_t index);
enum b4na_na	 b4na_get_na(const struct b4na *b, uint32_t index);
bool		 b4na_check_mask(
		    const struct b4na *b, uint32_t index, uint32_t mask);
uint64_t	 b4na_get_kmer_nocheck(
		    const uint8_t *data, uint32_t index, uint32_t mask);
uint64_t	 b4na_make_kmer(const char *str, int pos, uint32_t mask);
uint8_t		 b4na_get_kmer_length(uint64_t kmer);
uint32_t	 b4na_get_kmer_key(uint64_t kmer);
uint64_t	 b4na_reverse_kmer(uint64_t kmer);
uint64_t	 b4na_uniform_kmer(uint64_t kmer);
void		 b4na_ii_init(const struct b4na *b, struct b4na_ii *ii);
struct b4na_group b4na_get_group(const struct b4na *b, uint32_t kmer_key);
bool		 b4na_is_unique(
		    const struct b4na *b, uint64_t kmer, uint32_t *index);
bool		 b4na_is_c2t_unique(
		    const struct b4na *b, uint64_t kmer, uint32_t *index);
bool		 b4na_is_strong(
		    const struct b4na *b, uint64_t kmer, uint32_t index);
bool		 b4na_is_c2t_strong(
		    const struct b4na *b, uint64_t kmer, uint32_t index);

static inline const struct b4na_seq *
b4na_get_seq(const struct b4na *b, int32_t iseq)
{
	if (iseq < 0 || iseq >= b->nseq)
		return NULL;
	const char *seq = (const char *) &b->dict[b->ndict];
	return (const struct b4na_seq *) &seq[iseq << b->_shift];
}

static inline const uint32_t *
b4na_get_indices(const struct b4na *b)
{
	const char *seq = (const char *) &b->dict[b->ndict];
	return (const uint32_t *) &seq[b->nseq << b->_shift];
}

static inline const uint8_t *
b4na_get_data(const struct b4na *b)
{
	const uint32_t	*indices = b4na_get_indices(b);
	return (const uint8_t *) &indices[b->index_count];
}

static inline uint64_t
b4na_get_kmer(const struct b4na *b, uint32_t index, uint32_t mask)
{
	if (!b4na_check_mask(b, index, mask))
		return 0;
	return b4na_get_kmer_nocheck(b4na_get_data(b), index, mask);
}

static inline uint64_t
b4na_c2t(uint64_t kmer_part)
{
	uint64_t mask = 0xaaaaaaaaaaaaaaaa;
	mask &= ~kmer_part;
	mask &= kmer_part << 1;
	return kmer_part | mask;
}

static inline uint64_t
b4na_g2a(uint64_t kmer_part)
{
	uint64_t mask = 0xaaaaaaaaaaaaaaaa;
	mask &= kmer_part;
	mask &= ~kmer_part << 1;
	return kmer_part & ~mask;
}

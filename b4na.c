#include <stdint.h>
#include <stdlib.h>

#include "b4na.h"

const struct b4na *
b4na_cast(const void *p, size_t size)
{
	const struct b4na *b = (const struct b4na *)p;
	if (p != (const void *)b || size < sizeof(*b) ||
	    b->magic[0] != 'B' || b->magic[1] != '4' ||
	    b->magic[2] != 'N' || b->magic[3] != 'A' || b->ndict < 0 ||
	    ((b->index_count == 0) ^ (b->left_mask == 0)) ||
	    b->nseq < 1 || b->_shift < 2 || b->_shift > 31 ||
	    (((uint64_t) b->nseq << b->_shift) >> 31) != 0 ||
	    size != (const char *) b->dict - (const char *)b +
	    (uint64_t) b->ndict * sizeof(struct b4na_dict) +
	    (uint64_t) b->index_count * sizeof(uint32_t) +
	    ((uint64_t) b->nseq << b->_shift) +
	    (b->last_na_index >> 2) + 1)
		return NULL;
	// struct b4na_dict
	for (int32_t i = 0; i < b->ndict; ++i) {
		uint32_t	 i1 = b->dict[i].index, i2;
		uint32_t	 value = b->dict[i].value;
		i2 = value > 15 ? i1 + value - 15 : i1;
		if (i2 < i1 || b->last_na_index < i2 ||
		    (i + 1 < b->ndict && i2 >= b->dict[i + 1].index) ||
		    value < 3 || value == 4 || value == 8)
			return NULL;
	}
	// struct b4na_seq
	uint64_t	 length = 0;
	for (int32_t i = 0; i < b->nseq; ++i) {
		const struct b4na_seq *ps = b4na_get_seq(b, i);
		const char *next = (const char *) ps + (1 << b->_shift);
		if (ps->description >= next || next[-1] != 0 ||
		    ps->first_index != length ||
		    ps->last_index < ps->first_index)
			return NULL;
		length = (uint64_t) ps->last_index + 1;
	}
	if (b->last_na_index != length - 1)
		return NULL;
	// indices
	const uint32_t	*indices = b4na_get_indices(b);
	uint32_t	 last_key = 0, last_count = 0, max_count = 0;
	for (uint32_t i = 0; i < b->index_count; ++i) {
		uint64_t	 kmer;
		uint32_t	 key;
		kmer = b4na_get_kmer(b, indices[i], b->left_mask);
		key = b4na_get_kmer_key(b4na_uniform_kmer(kmer));
		if (kmer == 0 || key < last_key)
			return NULL;
		if (key != last_key)
			last_count = 0;
		last_key = key;
		if (last_count++ == max_count)
			++max_count;
	}
	if (b->max_ig_length != max_count)
		return NULL;
	return b;
}

int32_t
b4na_find_seq(const struct b4na *b, uint32_t index)
{
	const char	*seq = (const char *) &b->dict[b->ndict];
	uint8_t		 ss = (uint8_t) b->_shift;
	int32_t		 low = 0, high = b->nseq;
	while (low < high) {
		const struct b4na_seq *ps;
		int32_t mid = low + ((high - low) >> 1);
		ps = (const struct b4na_seq *) &seq[mid << ss];
		if (ps->last_index >= index)
			high = mid;
		else
			low = mid + 1;
	}
	return high < b->nseq ? high : -1;
}

enum b4na_na
b4na_get_na(const struct b4na *b, uint32_t index)
{
	if (b->last_na_index < index)
		return (enum b4na_na) 0;
	int32_t		 low = 0, high = b->ndict;
	while (low < high) {
		int32_t mid = low + ((high - low) >> 1);
		if (index >= b->dict[mid].index)
			low = mid + 1;
		else
			high = mid;
	}
	if (low > 0) {
		const struct b4na_dict *pd = &b->dict[low - 1];
		if (pd->value > 15) {
			if (pd->index + pd->value - 15 >= index)
				return B4NA_N;
		} else if (pd->index == index)
			return (enum b4na_na) pd->value;
	}
	uint8_t		 value = b4na_get_data(b)[index >> 2];
	value >>= 2 * (3 - (index & 3));
	return (enum b4na_na) (1 << (value & 3));
}

bool
b4na_check_mask(const struct b4na *b, uint32_t index, uint32_t mask)
{
	const int32_t	 iseq = b4na_find_seq(b, index);
	const struct b4na_seq *ps = b4na_get_seq(b, iseq);
	const int32_t	 ndict = b->ndict;
	int32_t		 low = 0, high = ndict;
	if ((mask & 1) == 0 || ps == NULL ||
	    index < ps->first_index || index > ps->last_index)
		return false;
	while (low < high) {
		int32_t mid = low + ((high - low) >> 1);
		if (index >= b->dict[mid].index)
			low = mid + 1;
		else
			high = mid;
	}
	if (low > 0)
		high = --low;
	for (uint8_t i = 0, bits = 0; (mask >> i); ++i) {
		if (((mask >> i) & 1) == 0)
			continue;
		const uint32_t left = index - i, right = index + i;
		if (++bits > 16 ||
		    left < ps->first_index || right > ps->last_index)
			return false;
		if (low < ndict) {
			const struct b4na_dict *pd = &b->dict[low];
			while (left < pd->index && low > 0)
				pd = &b->dict[--low];
			if (left == pd->index)
				return false;
			else if (left >= pd->index && pd->value > 15
			    && left <= pd->index + pd->value - 15)
				return false;
		}
		if (high < ndict) {
			const struct b4na_dict *pd = &b->dict[high];
			while (right < pd->index && high + 1 < ndict)
				pd = &b->dict[++high];
			if (right == pd->index)
				return false;
			else if (right >= pd->index && pd->value > 15
			    && right <= pd->index + pd->value - 15)
				return false;
		}
	}
	return true;
}

#define LEFT_1 do { --left; \
	if (mask & 1) { \
		kmer |= (uint64_t) (data[left] & 3) << shift; \
		kmer = (kmer << 2) | (data[right] & 3); \
		shift += 4; \
	} \
	if (!(mask >>= 1)) goto ret; } while (0)

#define RIGHT_1 do { ++right; \
	if (mask & 1) { \
		kmer |= (uint64_t) (data[left] >> 6) << shift; \
		kmer = (kmer << 2) | (data[right] >> 6); \
		shift += 4; \
	} \
	if (!(mask >>= 1)) goto ret; } while (0)

#define LEFT_3 do { --left; \
	if (mask & 1) { \
		if (mask & 2) { \
			if (mask & 4) { \
				kmer |= (uint64_t) (data[left] & 63) << shift; \
				kmer = (kmer << 6) | (data[right] & 63); \
				shift += 12; \
			} else { \
				kmer |= (uint64_t) (data[left] & 15) << shift; \
				kmer = (kmer << 4) | ((data[right] >> 2) & 15); \
				shift += 8; \
			} \
		} else { \
			kmer |= (uint64_t) (data[left] & 3) << shift; \
			kmer = (kmer << 2) | ((data[right] >> 4) & 3); \
			shift += 4; \
			if (mask & 4) { \
				kmer |= (uint64_t) ((data[left] >> 4) & 3) << shift; \
				kmer = (kmer << 2) | (data[right] & 3); \
				shift += 4; \
			} \
		} \
	} else if (mask & 2) { \
		if (mask & 4) { \
			kmer |= (uint64_t) ((data[left] >> 2) & 15) << shift; \
			kmer = (kmer << 4) | (data[right] & 15); \
			shift += 8; \
		} else { \
			kmer |= (uint64_t) ((data[left] >> 2) & 3) << shift; \
			kmer = (kmer << 2) | ((data[right] >> 2) & 3); \
			shift += 4; \
		} \
	} else if (mask & 4) { \
		kmer |= (uint64_t) ((data[left] >> 4) & 3) << shift; \
		kmer = (kmer << 2) | (data[right] & 3); \
		shift += 4; \
	} \
	if (!(mask >>= 3)) goto ret; } while (0)

#define RIGHT_3 do { ++right; \
	if (mask & 1) { \
		if (mask & 2) { \
			if (mask & 4) { \
				kmer |= (uint64_t) (data[left] >> 2) << shift; \
				kmer = (kmer << 6) | (data[right] >> 2); \
				shift += 12; \
			} else { \
				kmer |= (uint64_t) ((data[left] >> 2) & 15) << shift; \
				kmer = (kmer << 4) | (data[right] >> 4); \
				shift += 8; \
			} \
		} else { \
			kmer |= (uint64_t) ((data[left] >> 2) & 3) << shift; \
			kmer = (kmer << 2) | (data[right] >> 6); \
			shift += 4; \
			if (mask & 4) { \
				kmer |= (uint64_t) (data[left] >> 6) << shift; \
				kmer = (kmer << 2) | ((data[right] >> 2) & 3); \
				shift += 4; \
			} \
		} \
	} else if (mask & 2) { \
		if (mask & 4) { \
			kmer |= (uint64_t) (data[left] >> 4) << shift; \
			kmer = (kmer << 4) | ((data[right] >> 2) & 15); \
			shift += 8; \
		} else { \
			kmer |= (uint64_t) ((data[left] >> 4) & 3) << shift; \
			kmer = (kmer << 2) | ((data[right] >> 4) & 3); \
			shift += 4; \
		} \
	} else if (mask & 4) { \
		kmer |= (uint64_t) (data[left] >> 6) << shift; \
		kmer = (kmer << 2) | ((data[right] >> 2) & 3); \
		shift += 4; \
	} \
	if (!(mask >>= 3)) goto ret; } while (0)

uint64_t
b4na_get_kmer_nocheck(const uint8_t *data, uint32_t index, uint32_t mask)
{
	uint32_t	 left = index >> 2, right = left;
	uint64_t	 kmer;
	uint8_t		 shift;
	if (index & 1) {
		if (index & 2) {
			kmer = data[left] & 3;
			shift = 2;
			if (!(mask >>= 1))
				goto ret;
		} else {
			if (mask & 2) {
				kmer = data[left] >> 2;
				shift = 6;
			} else {
				kmer = (data[left] >> 4) & 3;
				shift = 2;
			}
			if (!(mask >>= 2))
				goto ret;
			LEFT_1;
		}
		for (;;) {
			RIGHT_3;
			LEFT_1;
		}
	} else {
		if (index & 2) {
			if (mask & 2) {
				kmer = data[left] & 63;
				shift = 6;
			} else {
				kmer = (data[left] >> 2) & 3;
				shift = 2;
			}
			if (!(mask >>= 2))
				goto ret;
			RIGHT_1;
		} else {
			kmer = data[left] >> 6;
			shift = 2;
			if (!(mask >>= 1))
				goto ret;
		}
		for (;;) {
			LEFT_3;
			RIGHT_1;
		}
	}
ret:
	return kmer | ((uint64_t) 3 << shift);
}

uint64_t
b4na_make_kmer(const char *str, int pos, uint32_t mask)
{
	unsigned	 left_pos = (unsigned)pos, right_pos = left_pos;
	uint8_t		 shift = 0, value;
	uint64_t	 kmer = 0;
	if (pos < 0 || (mask & 1) == 0)
		return 0;
	for (; mask; mask >>= 1, --left_pos, ++right_pos) {
		if (left_pos < 0 || str[right_pos] == '\0')
			return 0;
		if ((mask & 1) == 0)
			continue;
		switch (str[right_pos]) {
		case 'a': case 'A': value = 0; break;
		case 'c': case 'C': value = 1; break;
		case 'g': case 'G': value = 2; break;
		case 't': case 'T': value = 3; break;
		default:
			return 0;
		}
		kmer = (kmer << 2) | value;
		switch (str[left_pos]) {
		case 'a': case 'A': value = 0; break;
		case 'c': case 'C': value = 1; break;
		case 'g': case 'G': value = 2; break;
		case 't': case 'T': value = 3; break;
		default:
			return 0;
		}
		kmer |= (uint64_t) value << shift;
		shift += 4;
	}
	if (shift > 64)
		return 0;
	return kmer | ((uint64_t) 3 << (shift - 2));
}

uint8_t
b4na_get_kmer_length(uint64_t kmer)
{
	if (kmer >> 32) {
		if (kmer >> 48) {
			if (kmer >> 56) {
				if (kmer >> 60)
					return 31;
				else
					return 29;
			} else {
				if (kmer >> 52)
					return 27;
				else
					return 25;
			}
		} else {
			if (kmer >> 40) {
				if (kmer >> 44)
					return 23;
				else
					return 21;
			} else {
				if (kmer >> 36)
					return 19;
				else
					return 17;
			}
		}
	} else {
		if (kmer >> 16) {
			if (kmer >> 24) {
				if (kmer >> 28)
					return 15;
				else
					return 13;
			} else {
				if (kmer >> 20)
					return 11;
				else
					return 9;
			}
		} else {
			if (kmer >> 8) {
				if (kmer >> 12)
					return 7;
				else
					return 5;
			} else {
				if (kmer >> 4)
					return 3;
				else
					return 1;
			}
		}
	}
}

static inline uint64_t
reverse_base4(uint64_t x)
{
	x = ((x >> 2) & 0x3333333333333333)
	    | ((x & 0x3333333333333333) << 2);
	x = ((x >> 4) & 0xf0f0f0f0f0f0f0f)
	    | ((x & 0xf0f0f0f0f0f0f0f) << 4);
	x = ((x >> 8) & 0xff00ff00ff00ff)
	    | ((x & 0xff00ff00ff00ff) << 8);
	x = ((x >> 16) & 0xffff0000ffff)
	    | ((x & 0xffff0000ffff) << 16);
	return (x >> 32) | (x << 32);
}

uint64_t
b4na_reverse_kmer(uint64_t kmer)
{
	uint8_t		 len = b4na_get_kmer_length(kmer);
	return (~reverse_base4(kmer) >> (64 - 2 * len))
	    | ((uint64_t) 3 << (2 * len));
}

uint64_t
b4na_uniform_kmer(uint64_t kmer)
{
	uint8_t		 len = b4na_get_kmer_length(kmer);
	if ((kmer >> (len - 1)) & 1)
		kmer = (~reverse_base4(kmer) >> (64 - 2 * len))
		    | ((uint64_t) 3 << (2 * len));
	return kmer;
}

uint32_t
b4na_get_kmer_key(uint64_t kmer)
{
	kmer &= 0x5555555555555555;
	kmer = ((kmer >> 1) | kmer) & 0x3333333333333333;
	kmer = ((kmer >> 2) | kmer) & 0xf0f0f0f0f0f0f0f;
	kmer = ((kmer >> 4) | kmer) & 0xff00ff00ff00ff;
	kmer = ((kmer >> 8) | kmer) & 0xffff0000ffff;
	return (uint32_t) ((kmer >> 16) | kmer);
}

struct b4na_group
b4na_get_group(const struct b4na *b, uint32_t kmer_key)
{
	const uint32_t	*indices = b4na_get_indices(b);
	const uint8_t	*data = b4na_get_data(b);
	const uint32_t	 mask = b->left_mask;
	uint32_t	 low = 0, high = b->index_count;
	while (low < high) {
		uint32_t mid = low + ((high - low) >> 1);
		uint64_t mid_key = b4na_get_kmer_key(b4na_uniform_kmer(
		    b4na_get_kmer_nocheck(data, indices[mid], mask)));
		if (mid_key < kmer_key)
			low = mid + 1;
		else
			high = mid;
	}
	uint32_t	 first = low;
	if (b->index_count - low < b->max_ig_length)
		high = b->index_count;
	else
		high = low + b->max_ig_length;
	while (low < high) {
		uint32_t mid = low + ((high - low) >> 1);
		uint64_t mid_key = b4na_get_kmer_key(b4na_uniform_kmer(
		    b4na_get_kmer_nocheck(data, indices[mid], mask)));
		if (mid_key == kmer_key)
			low = mid + 1;
		else
			high = mid;
	}
	struct b4na_group group = { indices + first, high - first };
	return group;
}

bool
b4na_is_unique(const struct b4na *b, uint64_t kmer, uint32_t *index)
{
	const uint8_t	*data = b4na_get_data(b);
	const uint32_t	 mask = b->left_mask;
	const uint64_t	 ukmer = b4na_uniform_kmer(kmer);
	const uint64_t	 ukmer_rc = kmer == ukmer ?
			    b4na_reverse_kmer(kmer) : kmer;
	bool		 found = false;
	const struct b4na_group group = b4na_get_group(
	    b, b4na_get_kmer_key(ukmer));
	for (uint32_t i = 0; i < group.length; ++i) {
		uint64_t item = b4na_get_kmer_nocheck(
		    data, group.index[i], mask);
		if (item == ukmer || item == ukmer_rc) {
			if (found)
				return false;
			found = true;
			if (index != NULL)
				*index = group.index[i];
		}
	}
	return found;
}

bool
b4na_is_c2t_unique(const struct b4na *b, uint64_t kmer, uint32_t *index)
{
	const uint8_t	*data = b4na_get_data(b);
	const uint32_t	 mask = b->left_mask;
	const uint64_t	 ukmer = b4na_uniform_kmer(kmer);
	const uint64_t	 c2t = b4na_c2t(ukmer);
	const uint64_t	 g2a = b4na_g2a(ukmer);
	bool		 found = false;
	const struct b4na_group group = b4na_get_group(
	    b, b4na_get_kmer_key(ukmer));
	for (uint32_t i = 0; i < group.length; ++i) {
		const uint64_t item = b4na_uniform_kmer(
		    b4na_get_kmer_nocheck(data, group.index[i], mask));
		if (b4na_c2t(item) == c2t || b4na_g2a(item) == g2a) {
			if (found)
				return false;
			found = true;
			if (index != NULL)
				*index = group.index[i];
		}
	}
	return found;
}

static inline bool
b4na_eq_1(uint64_t k1, uint64_t k2)
{
	uint64_t diff = k1 ^ k2;
	diff |= diff >> 1;
	diff &= 0x5555555555555555;
	return diff == (diff & (0u - diff));
}

bool
b4na_is_strong(const struct b4na *b, uint64_t kmer, uint32_t index)
{
	const uint8_t	*data = b4na_get_data(b);
	const uint32_t	 mask = b->left_mask;
	const uint64_t	 ukmer = b4na_uniform_kmer(kmer);
	const uint64_t	 ukmer_rc = kmer == ukmer ?
			    b4na_reverse_kmer(kmer) : kmer;
	const uint32_t	 key = b4na_get_kmer_key(ukmer);
	const uint8_t	 len = b4na_get_kmer_length(ukmer);
	struct b4na_group group = b4na_get_group(b, key);
	for (uint32_t i = 0; i < group.length; ++i) {
		uint32_t item_index = group.index[i];
		if (item_index == index)
			continue;
		uint64_t item = b4na_uniform_kmer(
		    b4na_get_kmer_nocheck(data, item_index, mask));
		if (b4na_eq_1(item, ukmer))
			return false;
	}
	group = b4na_get_group(b, b4na_get_kmer_key(
	    ukmer_rc ^ ((uint64_t) 3u << (len - 1))));
	for (uint32_t i = 0; i < group.length; ++i) {
		uint64_t item = b4na_uniform_kmer(
		    b4na_get_kmer_nocheck(data, group.index[i], mask));
		if (b4na_eq_1(item, ukmer_rc))
			return false;
	}
	for (uint8_t bit = 0; bit < len; ++bit) {
		if (len == 2 * bit + 1)
			continue;
		group = b4na_get_group(b, key ^ (1u << bit));
		for (uint32_t i = 0; i < group.length; ++i) {
			uint64_t item = b4na_uniform_kmer(
			    b4na_get_kmer_nocheck(
			    data, group.index[i], mask));
			if (b4na_eq_1(item, ukmer))
				return false;
		}
	}
	return true;
}

bool
b4na_is_c2t_strong(const struct b4na *b, uint64_t kmer, uint32_t index)
{
	const uint8_t	*data = b4na_get_data(b);
	const uint32_t	 mask = b->left_mask;
	const uint64_t	 ukmer = b4na_uniform_kmer(kmer);
	const uint64_t	 ukmer_rc = kmer == ukmer ?
			    b4na_reverse_kmer(kmer) : kmer;
	const uint64_t	 c2t = b4na_c2t(ukmer);
	const uint64_t	 g2a = b4na_g2a(ukmer);
	const uint64_t	 c2t_rc = b4na_c2t(ukmer_rc);
	const uint64_t	 g2a_rc = b4na_g2a(ukmer_rc);
	const uint32_t	 key = b4na_get_kmer_key(ukmer);
	const uint8_t	 len = b4na_get_kmer_length(ukmer);
	struct b4na_group group = b4na_get_group(b, key);
	for (uint32_t i = 0; i < group.length; ++i) {
		uint32_t item_index = group.index[i];
		if (item_index == index)
			continue;
		uint64_t item = b4na_uniform_kmer(
		    b4na_get_kmer_nocheck(data, item_index, mask));
		if (b4na_eq_1(b4na_c2t(item), c2t) ||
		    b4na_eq_1(b4na_g2a(item), g2a))
			return false;
	}
	group = b4na_get_group(b, b4na_get_kmer_key(
	    ukmer_rc ^ ((uint64_t) 3u << (len - 1))));
	for (uint32_t i = 0; i < group.length; ++i) {
		uint64_t item = b4na_uniform_kmer(
		    b4na_get_kmer_nocheck(data, group.index[i], mask));
		if (b4na_eq_1(b4na_c2t(item), c2t_rc) ||
		    b4na_eq_1(b4na_g2a(item), g2a_rc))
			return false;
	}
	for (uint8_t bit = 0; bit < len; ++bit) {
		if (len == 2 * bit + 1)
			continue;
		group = b4na_get_group(b, key ^ (1u << bit));
		for (uint32_t i = 0; i < group.length; ++i) {
			uint64_t item = b4na_uniform_kmer(
			    b4na_get_kmer_nocheck(
			    data, group.index[i], mask));
			if (b4na_eq_1(b4na_c2t(item), c2t) ||
			    b4na_eq_1(b4na_g2a(item), g2a))
				return false;
		}
	}
	return true;
}

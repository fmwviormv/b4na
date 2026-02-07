#include <sys/mman.h>
#include <sys/stat.h>

#include <ctype.h>
#include <err.h>
#include <fcntl.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "b4na_internal.h"

static uint64_t	 get_kmer(const uint8_t *, uint32_t, uint32_t);

int
b4na_repair(const char *prog, int argc, const char *const argv[])
{
	int		 fd;
	size_t		 size;
	struct b4na	*b;
	bool		 f_dry = false;

	if (argc == 3) {
	    f_dry = (strcmp(argv[1], "dry") == 0);
	}
	if (argc < 2 || argc > 3 || (argc == 3 && !f_dry)) {
		fprintf(stderr, "usage:  %s %s [dry] file\n",
		    prog, argv[0]);
		return 1;
	}
	if ((fd = open(argv[argc - 1], f_dry? O_RDONLY : O_RDWR)) == -1)
		err(1, "open");
	if (pledge("stdio", NULL))
		err(1, "pledge");
	b = b4na_load_and_repair(fd, &size, !f_dry);
	if (b != NULL) {
		if (munmap(b, size))
			err(1, "munmap");
	}
	if (close(fd))
		err(1, "close");
	return 0;
}

struct b4na *
b4na_load_and_repair(int fd, size_t *size, bool repair)
{
	uint32_t	 index_count;
	struct stat	 st;
	if (fstat(fd, &st))
		err(1, "fstat");
	if (st.st_size < 0 || (off_t) (size_t) st.st_size != st.st_size)
		errx(1, "too big");
	*size = (size_t) st.st_size;
	void *p = mmap(NULL, (size_t) st.st_size, PROT_READ |
	    (repair ? PROT_WRITE : 0), repair ? MAP_SHARED : 0, fd, 0);
	if (p == MAP_FAILED)
		err(1, "mmap");
	// header
	struct b4na *b = (struct b4na *) p;
	if (p != (const void *) b || (size_t) st.st_size < sizeof(*b) ||
	    b->magic[0] != 'B' || b->magic[1] != '4' ||
	    b->magic[2] != 'N' || b->magic[3] != 'A' || b->ndict < 0 ||
	    b->nseq < 1 || b->_shift < 2 || b->_shift > 31 ||
	    (((uint64_t) b->nseq << b->_shift) >> 31) != 0)
		errx(1, "unknown file");
	uint64_t size_except_index = (char *) b->dict - (char *)b +
	    (uint64_t) b->ndict * sizeof(struct b4na_dict) +
	    ((uint64_t) b->nseq << b->_shift) +
	    (b->last_na_index >> 2) + 1;
	if ((size_t) st.st_size < size_except_index)
		errx(1, "file is at least %lld bytes short", (long long)
		    (size_except_index - (size_t) st.st_size));
	index_count = ((size_t) st.st_size - size_except_index)
	    / sizeof(uint32_t);
	if ((size_t) st.st_size != size_except_index +
	    (uint64_t) index_count * sizeof(uint32_t))
		errx(1, "could not find correct index count");
	// struct b4na_dict
	for (int32_t i = 0; i < b->ndict; ++i) {
		uint32_t	 i1 = b->dict[i].index, i2;
		uint32_t	 value = b->dict[i].value;
		i2 = value > 15 ? i1 + value - 15 : i1;
		if (i2 < i1 || b->last_na_index < i2 ||
		    (i + 1 < b->ndict && i2 >= b->dict[i + 1].index) ||
		    value < 3 || value == 4 || value == 8)
			errx(1, "corrupted dictionary");
	}
	// struct b4na_seq
	uint64_t	 length = 0;
	for (int32_t i = 0; i < b->nseq; ++i) {
		const struct b4na_seq *ps = b4na_get_seq(b, i);
		const char *next = (const char *) ps + (1 << b->_shift);
		if (ps->description >= next || next[-1] != 0 ||
		    ps->first_index != length ||
		    ps->last_index < ps->first_index)
			errx(1, "corrupted sequence info");
		length = (uint64_t) ps->last_index + 1;
	}
	if (b->last_na_index != length - 1)
		errx(1, "NA count missmatch");
	// indices
	const uint32_t	*indices = b4na_get_indices(b);
	const uint8_t	*data = (const uint8_t *) &indices[index_count];
	uint32_t	 last_key = 0, last_count = 0, max_count = 0;
	const uint32_t	 progress = index_count / 100 + 1;
	int		 dp = -1;
	for (uint32_t i = 0; i < index_count; ++i) {
		uint32_t index = indices[i];
		if (!b4na_check_mask(b, index, b->left_mask)) {
			putc('\n', stderr);
			fflush(stderr);
			errx(1, "invalid index %u", index);
		}
		uint64_t kmer = get_kmer(data, index, b->left_mask);
		uint32_t k = b4na_get_kmer_key(b4na_uniform_kmer(kmer));
		if (kmer == 0 || k < last_key) {
			putc('\n', stderr);
			fflush(stderr);
			errx(1, "wrong order for indices");
		}
		if (k != last_key)
			last_count = 0;
		last_key = k;
		if (last_count++ == max_count)
			++max_count;
		if ((i & 255) == 0) {
			int p = (int) (i / progress);
			if (dp != p) {
				dp = p;
				fprintf(stderr, "\rcheck %d %% ", dp);
				fflush(stderr);
			}
		}
	}
	putc('\r', stderr);
	fflush(stderr);
	int problems = (index_count == 0 && b->left_mask) +
	    (b->index_count != index_count) +
	    (b->max_ig_length != max_count);
	if (problems > 0)
		warnx("file has %d repairable problems:", problems);
	if (index_count == 0 && b->left_mask) {
		warnx("  left_mask: %08x -> %08x", b->left_mask, 0);
		if (repair)
			b->left_mask = 0;
	}
	if (b->index_count != index_count) {
		warnx("  index_count: %u -> %u",
		    b->index_count, index_count);
		if (repair)
			b->index_count = index_count;
	}
	if (b->max_ig_length != max_count) {
		warnx("  max_ig_length: %u -> %u",
		    b->max_ig_length, max_count);
		if (repair)
			b->max_ig_length = max_count;
	}
	if (problems == 0) {
		if (repair)
			warnx("file is just fine; no repair needed");
		return b;
	}
	if (!repair) {
		if (munmap(b, (size_t) st.st_size))
			err(1, "munmap");
		return NULL;
	}
	if (msync(p, (size_t) st.st_size, MS_SYNC))
		err(1, "msync");
	warnx("the file has been repaired");
	return b;
}

static uint64_t
get_kmer(const uint8_t *data, uint32_t index, uint32_t mask)
{
	uint64_t kmer = b4na_get_kmer_slow(data, index, mask);
	if (kmer != b4na_get_kmer_nocheck(data, index, mask)) {
		putc('\n', stderr);
		fflush(stderr);
		errx(1, "b4na_get_kmer_nocheck BUG @%u", index);
	}
	return kmer;
}

uint64_t
b4na_get_kmer_slow(const uint8_t *data, uint32_t index, uint32_t mask)
{
	uint32_t	 left_index = index, right_index = index;
	uint8_t		 shift = 0, value;
	uint64_t	 kmer = 0;
	for (uint8_t i = 0; mask >> i; ++i, --left_index, ++right_index) {
		if (((mask >> i) & 1) == 0)
			continue;
		value = data[right_index >> 2];
		value >>= 2 * (3 - (right_index & 3));
		kmer = (kmer << 2) | (value & 3);
		value = data[left_index >> 2];
		value >>= 2 * (3 - (left_index & 3));
		kmer |= (uint64_t) (value & 3) << shift;
		shift += 4;
	}
	return kmer | ((uint64_t) 3 << (shift - 2));
}

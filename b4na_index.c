#include <sys/mman.h>
#include <sys/stat.h>
#include <sys/resource.h>

#include <err.h>
#include <fcntl.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "b4na_internal.h"

enum {
	HEAP_SIZE = 1 << 30,
	BUCKETS = 1 << 30,
	DATA_EXTRA = 1 << 24
};

enum heap_value {
	LEFT_ONLY = 0,
	RIGHT_ONLY = 1,
	LEFT_THEN_RIGHT = 2,
	RIGHT_THEN_LEFT = 3
};

struct bucket {
	uint32_t	 off[BUCKETS];
	uint32_t	 indices[];
};

static void		 parse_pattern(const char *);
static void		 increase_limit(size_t);
static uint32_t		 make_heap(void);
static uint64_t		 extract_min(void);
static uint32_t		 make_bucket(uint32_t *);
static void		 dump_head(FILE *, uint32_t, uint32_t);
static uint32_t		 dump_index(FILE *, uint32_t);
static void		 dump_tail(FILE *);

static struct b4na	*b;
static const uint8_t	*data;
static uint8_t		*heap;
static struct bucket	*bucket;
static uint32_t		 mask;

static inline size_t
get_bucket_size(const struct b4na *raw_b)
{
	const uint64_t size = sizeof(struct bucket) +
	    (1u + (uint64_t) raw_b->last_na_index) * sizeof(uint32_t);
	if (size == (size_t) size)
		return (size_t) size;
	return 0;
}

static inline uint8_t
get(uint32_t index)
{
	return (heap[index >> 2] >> (2 * (index & 3))) & 3;
}

static inline void
xor(uint32_t index, uint8_t value)
{
	heap[index >> 2] ^= (uint8_t) (value << (2 * (index & 3)));
}

static inline uint32_t
iheap_to_index(uint32_t iheap)
{
	uint32_t index = iheap;
	while ((index >> 31) == 0)
		index = 2 * index + (get(index) & 1);
	index = 2 * index + (get(index) & 1);
	return index;
}

static inline uint64_t
create_item(uint32_t index)
{
	uint64_t kmer = b4na_get_kmer(b, index, mask);
	if (!kmer)
		return 0;
	uint32_t key = b4na_get_kmer_key(b4na_uniform_kmer(kmer));
	return ((uint64_t) key << 32) | index;
}

static inline uint64_t
get_item_from_heap(uint32_t iheap)
{
	uint32_t index = iheap_to_index(iheap);
	uint64_t kmer = b4na_get_kmer_nocheck(data, index, mask);
	uint32_t key = b4na_get_kmer_key(b4na_uniform_kmer(kmer));
	return ((uint64_t) key << 32) | index;
}

int
b4na_index(const char *prog, int argc, const char *const argv[])
{
	int		 fd;
	size_t		 size;
	bool		 f_big;
	size_t		 big_size = 0;
	unsigned	 eat;
	uint32_t	 index_count, max_ig_length = 0;
	struct timespec	 now = { 0, 0 };

	f_big = argc > 1 && strcmp(argv[1], "big") == 0;
	if (argc - f_big != 3) {
		fprintf(stderr, "usage:  %s %s [big]"
		    " pattern file > B4NA\n", prog, argv[0]);
		return 1;
	}
	if ((fd = open(argv[argc - 1], O_RDONLY)) == -1)
		err(1, "open");
	if (pledge("stdio proc", NULL))
		err(1, "pledge");
	parse_pattern(argv[argc - 2]);
	if ((b = b4na_load_and_repair(fd, &size, false)) == NULL)
		errx(1, "bad file: maybe you need to repair it");
	warnx("loaded in %u seconds", duration(&now));
	if (f_big) {
		big_size = get_bucket_size(b);
		increase_limit(big_size);
	}
	if (pledge("stdio", NULL))
		err(1, "pledge");
	data = b4na_get_data(b);
	eat = (unsigned) (((big_size >> 29) + 1) >> 1);
	if (eat < 2)
		eat = 0;
	else
		warnx("I'm going to eat %u GB of your memory!", eat);
	if (big_size) {
		void *big_mem = mmap(NULL, big_size, PROT_READ |
		    PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
		if (big_mem == MAP_FAILED)
			warn("mmap");
		else
			bucket = (struct bucket *) big_mem;
	}
	if (bucket == NULL) {
		if (eat)
			warnx("I couldn't eat your memory :|");
		heap = (uint8_t *) mmap(NULL, HEAP_SIZE, PROT_READ |
		    PROT_WRITE, MAP_PRIVATE | MAP_ANON, -1, 0);
		if (heap == MAP_FAILED)
			err(1, "mmap");
		index_count = make_heap();
		warnx("heap created (%u indices) in %u seconds",
		    index_count, duration(&now));
	} else {
		index_count = make_bucket(&max_ig_length);
		warnx("buckets populated (%u indices) in %u seconds",
		    index_count, duration(&now));
	}
	if (index_count < 1)
		errx(1, "no index found");
	dump_head(stdout, index_count, max_ig_length);
	if (bucket == NULL)
		max_ig_length = dump_index(stdout, index_count);
	else if (fwrite(bucket->indices, sizeof(*bucket->indices),
	    index_count, stdout) != index_count)
		err(1, "fwrite");
	warnx("indices (max_ig_length: %u) written in %u seconds",
	    max_ig_length, duration(&now));
	if (bucket != NULL) {
		if (munmap(bucket, big_size))
			err(1, "munmap");
	} else if (munmap(heap, HEAP_SIZE))
		err(1, "munmap");
	dump_tail(stdout);
	warnx("NAs written in %u seconds", duration(&now));
	if (munmap(b, size))
		err(1, "munmap");
	if (close(fd))
		err(1, "close");
	if (bucket == NULL)
		fprintf(stderr, "remember to repair index file\n");
	return 0;
}

void
parse_pattern(const char *str)
{
	char		 ch = *str;
	if (ch >= '1' && ch <= '9') {
		mask = *str - '0';
		while ((ch = *++str) != '\0') {
			if (ch < '0' || ch > '9')
				errx(1, "bad pattern");
			uint64_t t = 10 * (uint64_t) mask + ch - '0';
			mask = (uint32_t) t;
			if (mask != t)
				errx(1, "mask is too big");
		}
	} else if (ch == '#') {
		const char *rev = strchr(str, '\0') - 1;
		for (mask = 0; str < rev; ++str, --rev) {
			ch = *str;
			if (ch != *rev || (ch != '#' && ch != '_'))
				errx(1, "bad pattern");
			mask <<= 1;
			if (ch == '#')
				mask |= 1;
			if (mask >> 31)
				errx(1, "pattern is too big");
		}
		if (str != rev || *str != '#')
			errx(1, "bad pattern");
		mask = (mask << 1) | 1;
	} else
		errx(1, "bad pattern");
	uint8_t bits = 0;
	for (uint8_t i = 0; i < 32; ++i)
		if ((mask >> i) & 1)
			++bits;
	if ((mask & 1) == 0 || bits > 16)
		errx(1, "bad mask");
}

static void
increase_limit(const size_t size)
{
	struct rlimit rl;
	rl.rlim_cur = size + DATA_EXTRA;
	if (rl.rlim_cur != size + DATA_EXTRA)
		rl.rlim_cur = RLIM_INFINITY;
	rl.rlim_max = rl.rlim_cur;
	if (setrlimit(RLIMIT_DATA, &rl))
		warn("setrlimit");
}

static inline void
set_availability(uint32_t i, bool available, uint64_t left)
{
	while ((i & 1) == 0) {
		uint64_t	 right;
		switch (get(i >>= 1)) {
		case 0:
			// keep left
			break;
		case RIGHT_ONLY:
			right = get_item_from_heap(2 * i + 1);
			if (!available) {
				// already RIGHT_ONLY
				available = true;
				left = right;
			} else if (left < right) {
				xor(i, RIGHT_ONLY ^ LEFT_THEN_RIGHT);
			} else {
				xor(i, RIGHT_ONLY ^ RIGHT_THEN_LEFT);
				left = right;
			}
			break;
		default:
			errx(1, "unexpected");
		}
	}
	if (available)
		xor(i >> 1, RIGHT_ONLY);
}

static uint32_t
make_heap(void)
{
	long long	 count = 0;
	int		 dp = -1;
	const uint32_t	 progress = b->last_na_index / 200 + 1;
	const uint32_t	 last = (b->last_na_index >> 1) + (1u << 31);
	memset(heap, LEFT_ONLY, HEAP_SIZE);
	uint32_t i = last;
	do {
		if ((i & 255) == 0) {
			int p = (int) ((last - i) / progress);
			if (dp != p) {
				dp = p;
				fprintf(stderr, "\rheap %d %% ", dp);
				fflush(stderr);
			}
		}
		uint64_t left = create_item(2 * i);
		uint64_t right = create_item(2 * i + 1);
		if (left) {
			++count;
			if (right) {
				++count;
				if (left < right)
					xor(i, LEFT_THEN_RIGHT);
				else
					xor(i, RIGHT_THEN_LEFT);
			}
		} else if (right) {
			++count;
			xor(i, RIGHT_ONLY);
		}
		set_availability(i, left || right,
		    (get(i) & 1) ? right : left);
	} while (--i >> 31);
	putc('\r', stderr);
	fflush(stderr);
	if ((uint32_t) count != count)
		errx(1, "too many indices");
	return (uint32_t) count;
}

static uint64_t
extract_min(void)
{
	uint32_t	 i;
	uint64_t	 res, x, y;
	if (!*heap)
		return 0;
	i = 1;
	while ((i >> 31) == 0)
		i = 2 * i + (get(i) & 1);
	res = get_item_from_heap(i);
	// while all siblings are empty, move to parent
	for (; i; i >>= 1) {
		enum {
			value = LEFT_THEN_RIGHT ^ RIGHT_ONLY,
			old = ((RIGHT_THEN_LEFT ^ LEFT_ONLY) == value &&
			    LEFT_ONLY < 2 && RIGHT_ONLY < 2) ? 2 : -1
		};
		if (get(i) >= old) {
			xor(i, value);
			break;
		}
	}
	// if it reached the root, no index is available
	if (!i) {
		*heap = 0;
		return res;
	}
	x = get_item_from_heap(i);
	// reorder siblings if needed
	enum { reverse = LEFT_THEN_RIGHT ^ RIGHT_THEN_LEFT };
	while (i >>= 1) {
		switch (get(i)) {
		case LEFT_ONLY: case RIGHT_ONLY: continue;
		case LEFT_THEN_RIGHT:
			if ((y = get_item_from_heap(2 * i + 1)) < x) {
				xor(i, reverse);
				x = y;
			}
			break;
		case RIGHT_THEN_LEFT:
			if ((y = get_item_from_heap(2 * i)) < x) {
				xor(i, reverse);
				x = y;
			}
			break;
		default: errx(1, "unexpected");
		}
	}
	return res;
}

static uint32_t
make_bucket(uint32_t *max_ig_length)
{
	long long	 count = 0;
	int		 dp = -1;
	uint8_t		 half_len = 0;
	uint32_t	 i, k, left_mask, right_mask = mask;
	uint32_t	 ig_length;
	const uint32_t	 progress = b->last_na_index / 50 + 1;
	while (right_mask >>= 1)
		half_len += right_mask & 1;
	if (half_len > 15)
		errx(1, "fatal");
	right_mask = (1 << half_len) - 1;
	left_mask = right_mask << half_len;
	memset(bucket->off, 0, sizeof(bucket->off));
	i = 0u - 1u;
	do {
		if ((++i & 255) == 0) {
			int p = (int) (i / progress);
			if (dp != p) {
				dp = p;
				fprintf(stderr, "\rbucket %d %% ", dp);
				fflush(stderr);
			}
		}
		const uint64_t kmer = b4na_get_kmer(b, i, mask);
		if (!kmer)
			continue;
		k = b4na_get_kmer_key(b4na_uniform_kmer(kmer));
		k = ((k >> 1) & left_mask) | (k & right_mask);
		++bucket->off[k];
		++count;
	} while (i != b->last_na_index);
	putc('\r', stderr);
	fflush(stderr);
	if ((uint32_t) count != count)
		errx(1, "too many indices");
	for (uint32_t k = ig_length = 0; k < BUCKETS; ++k) {
		if (ig_length < bucket->off[k])
			ig_length = bucket->off[k];
		if (k > 0)
			bucket->off[k] += bucket->off[k - 1];
	}
	*max_ig_length = ig_length;
	i = b->last_na_index + 1;
	do {
		if ((--i & 255) == 0) {
			int p = 99 - (int) (i / progress);
			if (dp != p) {
				dp = p;
				fprintf(stderr, "\rbucket %d %% ", dp);
				fflush(stderr);
			}
		}
		const uint64_t kmer = b4na_get_kmer(b, i, mask);
		if (!kmer)
			continue;
		k = b4na_get_kmer_key(b4na_uniform_kmer(kmer));
		k = ((k >> 1) & left_mask) | (k & right_mask);
		bucket->indices[--bucket->off[k]] = i;
	} while (i != 0);
	putc('\r', stderr);
	fflush(stderr);
	return (uint32_t) count;
}

static void
dump_head(FILE *f, uint32_t index_count, uint32_t max_ig_length)
{
	struct b4na	 new;
	memcpy(&new, b, sizeof(new));
	new.left_mask = mask;
	new.index_count = index_count;
	new.max_ig_length = max_ig_length;
	if (fwrite(&new, sizeof(new), 1, f) != 1)
		err(1, "fwrite");
	const char *start = (const char *) b->dict;
	const char *end = (const char *) b4na_get_indices(b);
	if (fwrite(start, end - start, 1, f) != 1)
		err(1, "fwrite");
}

static uint32_t
dump_index(FILE *f, uint32_t heap_count)
{
	uint32_t	 index_count, max_ig_length;
	uint32_t	 last_count, progress = heap_count / 100 + 1;
	uint64_t	 item;
	int		 dp = -1;
	index_count = max_ig_length = 0;
	for (uint64_t prev = 0; (item = extract_min()); prev = item) {
		uint32_t index = (uint32_t) item;
		if (item < prev)
			errx(1, "FATAL: heap is buggy");
		if (fwrite(&index, sizeof(index), 1, f) != 1)
			err(1, "fwrite");
		if ((item >> 32) != (prev >> 32))
			last_count = 0;
		if (last_count++ == max_ig_length)
			++max_ig_length;
		if ((++index_count & 255) == 0) {
			int p = (int) (index_count / progress);
			if (dp != p) {
				dp = p;
				fprintf(stderr, "\rindex %d %% ", dp);
				fflush(stderr);
			}
		}
	}
	putc('\r', stderr);
	fflush(stderr);
	if (index_count != heap_count)
		errx(1, "index count missmatch (%u != %u)",
		    index_count, heap_count);
	return max_ig_length;
}

static void
dump_tail(FILE *f)
{
	if (fwrite(data, (b->last_na_index >> 2) + 1, 1, f) != 1)
		err(1, "fwrite");
}

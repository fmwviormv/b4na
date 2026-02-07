#include <sys/mman.h>
#include <sys/stat.h>

#include <err.h>
#include <fcntl.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "b4na_internal.h"

struct kmer_set {
	uint64_t	 n;
	uint64_t	 items[];
};

static struct kmer_set	*set_alloc(void);
static void		 set_free(struct kmer_set *);
static bool		 set_add(struct kmer_set *, uint64_t);
static void		 dump_head(FILE *);
static unsigned		 dump_index(FILE *, unsigned *);
static void		 dump_tail(FILE *);

static struct b4na	*b;
static struct kmer_set	*normal, *c2t, *g2a;
static bool		 keep2;

int
b4na_uniq(const char *prog, int argc, const char *const argv[])
{
	int		 fd;
	size_t		 size;
	bool		 f_c2t;
	unsigned	 index_count, max_ig_length;
	struct timespec	 now = { 0, 0 };

	keep2 = argc >= 3 && strcmp(argv[1], "keep2") == 0;
	f_c2t = argc == 4 && strcmp(argv[2], "c2t") == 0;
	if (argc - f_c2t != 3 || (!keep2 && strcmp(argv[1], "keep1"))) {
		fprintf(stderr, "usage:  %s %s keep1|keep2 [c2t]"
		    " file > B4NA\n", prog, argv[0]);
		return 1;
	}
	if ((fd = open(argv[argc - 1], O_RDONLY)) == -1)
		err(1, "open");
	if (pledge("stdio", NULL))
		err(1, "pledge");
	if ((b = b4na_load_and_repair(fd, &size, false)) == NULL)
		errx(1, "bad file: maybe you need to repair it");
	warnx("loaded in %u seconds", duration(&now));
	if (f_c2t) {
		c2t = set_alloc();
		g2a = set_alloc();
	} else
		normal = set_alloc();
	dump_head(stdout);
	index_count = dump_index(stdout, &max_ig_length);
	warnx("%u / %u indices (max_ig_length: %u) in %u seconds",
	    index_count, b->index_count, max_ig_length, duration(&now));
	set_free(normal);
	set_free(c2t);
	set_free(g2a);
	dump_tail(stdout);
	warnx("NAs written in %u seconds", duration(&now));
	if (munmap(b, size))
		err(1, "munmap");
	if (close(fd))
		err(1, "close");
	fprintf(stderr, "remember to repair index file\n");
	return 0;
}

static struct kmer_set *
set_alloc(void)
{
	uint64_t size = b->max_ig_length * (uint64_t) sizeof(uint64_t);
	if ((size_t) size != size)
		errx(1, "not supported");
	void *p = mmap(NULL, (size_t) size, PROT_READ | PROT_WRITE,
	    MAP_PRIVATE | MAP_ANON, -1, 0);
	if (p == MAP_FAILED)
		err(1, "mmap");
	struct kmer_set *s = (struct kmer_set *) p;
	s->n = 0;
	return s;
}

static void
set_free(struct kmer_set *p)
{
	size_t size = b->max_ig_length * sizeof(uint64_t);
	if (p != NULL && munmap(p, size))
		err(1, "munmap");
}

static bool
set_add(struct kmer_set *p, uint64_t item)
{
	unsigned low = 0, high = (unsigned) p->n;
	while (low < high) {
		unsigned mid = low + ((high - low) >> 1);
		if (p->items[mid] < item)
			low = mid + 1;
		else
			high = mid;
	}
	if (keep2 && high < p->n && p->items[high] == item)
		++high;
	if (high < p->n && p->items[high] == item)
		return false;
	if (high < p->n)
		memmove(&p->items[high + 1], &p->items[high],
		    (p->n - high) * sizeof(*p->items));
	p->items[high] = item;
	++p->n;
	return true;
}

static void
dump_head(FILE *f)
{
	const char *start = (const char *) b;
	const char *end = (const char *) b4na_get_indices(b);
	if (fwrite(start, end - start, 1, f) != 1)
		err(1, "fwrite");
}

static unsigned
dump_index(FILE *f, unsigned *max_ig_length)
{
	unsigned	 index_count, ig_length, last_key, last_count;
	const uint32_t	*indices = b4na_get_indices(b);
	const uint8_t	*data = b4na_get_data(b);
	const uint32_t	 progress = b->index_count / 100 + 1;
	int		 dp = -1;
	index_count = ig_length = last_key = last_count = 0;
	for (unsigned i = 0; i < b->index_count; ++i) {
		if ((i & 255) == 0) {
			int p = (int) (i / progress);
			if (dp != p) {
				dp = p;
				fprintf(stderr, "\runiq %d %% ", dp);
				fflush(stderr);
			}
		}
		uint32_t index = indices[i];
		uint64_t kmer = b4na_uniform_kmer(
		    b4na_get_kmer_nocheck(data, index, b->left_mask));
		uint32_t key = b4na_get_kmer_key(kmer);
		if (key != last_key) {
			last_key = key;
			last_count = 0;
			if (normal != NULL) normal->n = 0;
			if (c2t != NULL) c2t->n = 0;
			if (g2a != NULL) g2a->n = 0;
		}
		int uniq = 0;
		if (normal != NULL)
			uniq += set_add(normal, kmer);
		if (c2t != NULL)
			uniq += set_add(c2t, b4na_c2t(kmer));
		if (g2a != NULL)
			uniq += set_add(g2a, b4na_g2a(kmer));
		if (!uniq)
			continue;
		if (last_count++ == ig_length)
			++ig_length;
		if (fwrite(&index, sizeof(index), 1, f) != 1)
			err(1, "fwrite");
		++index_count;
	}
	putc('\r', stderr);
	fflush(stderr);
	*max_ig_length = ig_length;
	return index_count;
}

static void
dump_tail(FILE *f)
{
	const uint8_t	*data = b4na_get_data(b);
	if (fwrite(data, (b->last_na_index >> 2) + 1, 1, f) != 1)
		err(1, "fwrite");
}

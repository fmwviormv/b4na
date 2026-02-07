#include <sys/mman.h>
#include <sys/stat.h>

#include <err.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#include "b4na_internal.h"


int
b4na_info(const char *prog, int argc, const char *const argv[])
{
	int		 fd;
	size_t		 size;
	struct b4na	*b;
	struct timespec	 now = { 0, 0 };

	if (argc != 2) {
		fprintf(stderr, "usage:  %s %s file > ENTRIES\n",
		    prog, argv[0]);
		return 1;
	}
	if ((fd = open(argv[1], O_RDONLY)) == -1)
		err(1, "open");
	if (pledge("stdio", NULL))
		err(1, "pledge");
	if ((b = b4na_load_and_repair(fd, &size, false)) == NULL)
		errx(1, "bad file: maybe you need to repair it");
	warnx("loaded in %u seconds", duration(&now));
	long long non_acgts = b->ndict;
	for (int i = 0; i < b->ndict; ++i) {
		if (b->dict[i].value > 15)
			non_acgts += b->dict[i].value - 15;
	}
	printf("Total number of NAs: %lld\n"
	    "Number of ACGTs: %lld\n",
	    1LL + b->last_na_index,
	    1LL + b->last_na_index - non_acgts);
	if (b->index_count) {
		printf("Number of indices: %u\tmax_ig_length = %u\n"
		    "left_mask = %u\tpattern = ", b->index_count,
		    b->max_ig_length, b->left_mask);
		int i = 0;
		while (b->left_mask >> i)
			++i;
		while (--i > 0)
			putchar((b->left_mask >> i) & 1 ? '#' : '_');
		for (; b->left_mask >> i; ++i)
			putchar((b->left_mask >> i) & 1 ? '#' : '_');
		putchar('\n');
	}
	printf("\n"
	    "index   length    description\n"
	    "=====  ========  =============\n"
	);
	for (int i = 0; i < b->nseq; ++i) {
		const struct b4na_seq *ps = b4na_get_seq(b, i);
		printf("%-5d %9lld  %s\n", i,
		    1LL + ps->last_index - ps->first_index,
		    ps->description);
	}
	if (munmap(b, size))
		err(1, "munmap");
	if (close(fd))
		err(1, "close");
	return 0;
}

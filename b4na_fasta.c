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
b4na_fasta(const char *prog, int argc, const char *const argv[])
{
	int		 fd;
	size_t		 size;
	struct b4na	*b;
	struct timespec	 now = { 0, 0 };

	if (argc != 2) {
		fprintf(stderr, "usage:  %s %s file > FASTA\n",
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
	for (int i = 0; i < b->nseq; ++i) {
		const struct b4na_seq *ps = b4na_get_seq(b, i);
		printf(">%s\n", ps->description);
		uint32_t	 index = ps->first_index;
		int		 ch, col = 0;
		do {
			switch (b4na_get_na(b, index)) {
			case B4NA_A: ch = 'A'; break;
			case B4NA_C: ch = 'C'; break;
			case B4NA_G: ch = 'G'; break;
			case B4NA_T: ch = 'T'; break;
			case B4NA_R: ch = 'R'; break;
			case B4NA_Y: ch = 'Y'; break;
			case B4NA_K: ch = 'K'; break;
			case B4NA_M: ch = 'M'; break;
			case B4NA_S: ch = 'S'; break;
			case B4NA_W: ch = 'W'; break;
			case B4NA_B: ch = 'B'; break;
			case B4NA_D: ch = 'D'; break;
			case B4NA_H: ch = 'H'; break;
			case B4NA_V: ch = 'V'; break;
			case B4NA_N: ch = 'N'; break;
			default:
				errx(1, "damaged database");
			}
			putchar(ch);
			if (++col == 80) {
				putchar('\n');
				col = 0;
			}
		} while (index++ != ps->last_index);
		if (col != 0)
			putchar('\n');
	}
	if (munmap(b, size))
		err(1, "munmap");
	if (close(fd))
		err(1, "close");
	warnx("fasta generated in %u seconds", duration(&now));
	return 0;
}

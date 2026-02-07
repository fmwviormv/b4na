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


int
b4na_verify(const char *prog, int argc, const char *const argv[])
{
	bool		 nl = 1;
	int		 fd, nseq = 0;
	uint32_t	 next = 0;
	size_t		 size;
	struct b4na	*b;
	const struct b4na_seq *ps = NULL;
	struct timespec	 now = { 0, 0 };

	if (argc != 2) {
		fprintf(stderr, "usage:  %s %s file < FASTA\n",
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
	for (int ch; (ch = getchar()) != EOF; ) {
		if (nl && ch == '>') {
			char *line = NULL;
			size_t linesize = 0;
			if (getline(&line, &linesize, stdin) == -1)
				err(1, "getline");
			linesize = strlen(line);
			if (linesize < 1 || line[linesize - 1] != '\n')
				errx(1, "unexpected end of file");
			line[linesize - 1] = 0;
			ps = b4na_get_seq(b, nseq++);
			if (ps == NULL || next != ps->first_index ||
			    strcmp(line, ps->description) != 0)
				errx(1, "different");
		} else {
			enum b4na_na na = (enum b4na_na) 0;
			switch (toupper(ch)) {
			case 'A': na = B4NA_A; break;
			case 'C': na = B4NA_C; break;
			case 'G': na = B4NA_G; break;
			case 'T': na = B4NA_T; break;
			case 'R': na = B4NA_R; break;
			case 'Y': na = B4NA_Y; break;
			case 'K': na = B4NA_K; break;
			case 'M': na = B4NA_M; break;
			case 'S': na = B4NA_S; break;
			case 'W': na = B4NA_W; break;
			case 'B': na = B4NA_B; break;
			case 'D': na = B4NA_D; break;
			case 'H': na = B4NA_H; break;
			case 'V': na = B4NA_V; break;
			case 'N': na = B4NA_N; break;
			case '\n': /* ignore */ break;
			default:
				errx(1, "unrecognized character '%c'"
				    " (code: 0x%02x)", ch, ch);
			}
			if (na && na != b4na_get_na(b, next++))
				errx(1, "different");
		}
		nl = (ch == '\n');
	}
	if (ps == NULL || next != ps->last_index + 1 || nseq != b->nseq)
		errx(1, "different");
	if (munmap(b, size))
		err(1, "munmap");
	if (close(fd))
		err(1, "close");
	warnx("verified in %u seconds", duration(&now));
	printf("VERIFIED\n");
	return 0;
}

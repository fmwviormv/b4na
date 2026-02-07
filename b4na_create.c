#include <sys/mman.h>

#include <ctype.h>
#include <err.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "b4na_internal.h"


enum {
	DATA_SIZE = 1 << 30
};

static void		 read_seq_name(void);
static void		 finalize_last_seq(void);
static void		 drop_last_seq(const char *);
static void		 append_na(enum b4na_na);
static void		 dump_b4na(FILE *);

static struct b4na	*b = NULL;
static struct b4na_seq **seq = NULL;
static uint8_t		*data = NULL;
static bool		 ignore_seq = 0, seq_is_empty = 0;


int
b4na_create(const char *prog, int argc, const char *const argv[])
{
	bool		 nl = 1;
	(void) argv;
	if (argc != 1) {
		fprintf(stderr, "usage:  %s %s < FASTA > B4NA\n",
		    prog, argv[0]);
		return 1;
	}
	if (pledge("stdio", NULL))
		err(1, "pledge");
	if ((b = (struct b4na *) calloc(1, sizeof(*b))) == NULL)
		err(1, "calloc");
	data = (uint8_t *) mmap(NULL, DATA_SIZE, PROT_READ | PROT_WRITE,
	    MAP_PRIVATE | MAP_ANON, -1, 0);
	if (data == MAP_FAILED)
		err(1, "mmap");
	for (int ch; (ch = getchar()) != EOF; ) {
		if (nl && ch == '>') {
			read_seq_name();
		} else if (ignore_seq) {
			/* ignore data */
		} else if (b->nseq < 1) {
			errx(1, "unexpected NA data");
		} else {
			switch (toupper(ch)) {
			case 'A': append_na(B4NA_A); break;
			case 'C': append_na(B4NA_C); break;
			case 'G': append_na(B4NA_G); break;
			case 'T': append_na(B4NA_T); break;
			case 'R': append_na(B4NA_R); break;
			case 'Y': append_na(B4NA_Y); break;
			case 'K': append_na(B4NA_K); break;
			case 'M': append_na(B4NA_M); break;
			case 'S': append_na(B4NA_S); break;
			case 'W': append_na(B4NA_W); break;
			case 'B': append_na(B4NA_B); break;
			case 'D': append_na(B4NA_D); break;
			case 'H': append_na(B4NA_H); break;
			case 'V': append_na(B4NA_V); break;
			case 'N': append_na(B4NA_N); break;
			case '\n':
				/* ignore */
				break;
			default:
				errx(1, "unrecognized character '%c'"
				    " (code: 0x%02x)", ch, ch);
			}
		}
		nl = (ch == '\n');
	}
	finalize_last_seq();
	dump_b4na(stdout);
	if (munmap(data, DATA_SIZE))
		err(1, "munmap");
	for (int i = 0; i < b->nseq; ++i)
		free(seq[i]);
	if (seq != NULL)
		free(seq);
	free(b);
	return 0;
}

static void
read_seq_name(void)
{
	char		*line = NULL;
	size_t		 linesize = 0;
	int32_t		 i = b->nseq;
	finalize_last_seq();
	if (getline(&line, &linesize, stdin) == -1)
		err(1, "getline");
	linesize = strlen(line);
	if (linesize < 1 || line[linesize - 1] != '\n')
		errx(1, "unexpected end of file");
	line[linesize - 1] = 0;
	seq = reallocarray(seq, ++b->nseq, sizeof(*seq));
	if (seq == NULL || (seq[i] = (struct b4na_seq *)
	    calloc(1, sizeof(struct b4na_seq) + linesize)) == NULL)
		err(1, "memory allocation");
	memcpy(seq[i]->description, line, linesize);
	free(line);
	if (i > 0)
		seq[i]->first_index = seq[i - 1]->last_index + 1;
	else
		seq[i]->first_index = 0;
	if (i > 0 && seq[i]->first_index == 0) {
		drop_last_seq("out of index");
	} else {
		seq[i]->last_index = seq[i]->first_index;
		ignore_seq = 0;
		seq_is_empty = 1;
	}
}

static void
finalize_last_seq(void)
{
	if (b->nseq < 1 || ignore_seq)
		return;
	const struct b4na_seq *ps = seq[b->nseq - 1];
	uint64_t len = (uint64_t) ps->last_index - ps->first_index + 1;
	if (seq_is_empty)
		drop_last_seq("empty sequence");
	else if (len != (uint32_t) len)
		drop_last_seq("big sequence");
}

static void
drop_last_seq(const char *reason)
{
	if (b->nseq < 1 || ignore_seq)
		errx(1, "drop_last_seq");
	int32_t		 i = --b->nseq;
	warnx("'%s' is dropped due to %s", seq[i]->description, reason);
	uint32_t	 first = seq[i]->first_index;
	while (b->ndict > 0 && b->dict[b->ndict - 1].index >= first)
		--b->ndict;
	free(seq[i]);
	if (i > 0) {
		uint32_t	 last = seq[i - 1]->last_index;
		uint8_t		 shift = 2 * (3 - (last & 3));
		data[last >> 2] &= (uint8_t) (0xffU << shift);
	}
	ignore_seq = 1;
}

static void
append_na(enum b4na_na na)
{
	if (b->nseq < 1 || ignore_seq)
		errx(1, "append_na");
	uint32_t	 last;
	if (seq_is_empty) {
		seq_is_empty = 0;
		last = seq[b->nseq - 1]->last_index;
	} else {
		last = ++seq[b->nseq - 1]->last_index;
		if (last == 0) {
			drop_last_seq("too many NAs");
			return;
		}
	}
	uint8_t		 value;
	if (na < 1 || na > 15) {
		errx(1, "append_na");
	} else if (na == 1) {
		value = 0;
	} else if (na == 2) {
		value = 1;
	} else if (na == 4) {
		value = 2;
	} else if (na == 8) {
		value = 3;
	} else {
		value = 0;
		struct b4na_dict	*pd;
		if (na == B4NA_N && b->ndict > 0 &&
		    (pd = &b->dict[b->ndict - 1])->value >= 15 &&
		    pd->index + pd->value - 15 == last - 1) {
			++pd->value;
		} else {
			if ((b = realloc(b, (char *)
			    &b->dict[++b->ndict] - (char *) b)) == NULL)
				err(1, "realloc");
			pd = &b->dict[b->ndict - 1];
			pd->index = last;
			pd->value = (uint32_t) na;
		}
	}
	if ((last & 3) == 0) {
		data[last >> 2] = value << 6;
	} else {
		uint8_t		 shift = 2 * (3 - (last & 3));
		data[last >> 2] |= value << shift;
	}
}

static void
dump_b4na(FILE *f)
{
	if (b->nseq < 1)
		errx(1, "no sequence found");
	b->magic[0] = 'B';
	b->magic[1] = '4';
	b->magic[2] = 'N';
	b->magic[3] = 'A';
	b->last_na_index = seq[b->nseq - 1]->last_index;
	size_t		 max_namelen = 0;
	for (int32_t i = 0; i < b->nseq; ++i) {
		size_t namelen = strlen(seq[i]->description);
		if (max_namelen < namelen)
			max_namelen = namelen;
	}
	uint8_t		 ss = 2;
	size_t		 size = sizeof(struct b4na_seq) + max_namelen;
	while ((size >> ss) != 0)
		++ss;
	b->_shift = ss;
	if (fwrite(b, (char *) &b->dict[b->ndict] - (char *) b, 1, f)
	    != 1)
		err(1, "fwrite");
	for (int32_t i = 0; i < b->nseq; ++i) {
		size = strchr(seq[i]->description, 0) - (char *) seq[i];
		if ((size >> ss) != 0)
			errx(1, "dump_b4na");
		if (fwrite(seq[i], size, 1, f) != 1)
			err(1, "fwrite");
		while ((size >> ss) == 0) {
			if (putc(0, f) == EOF)
				err(1, "putc");
			++size;
		}
	}
	if (fwrite(data, (b->last_na_index >> 2) + 1, 1, f) != 1)
		err(1, "fwrite");
	warnx("%d sequences have been read (total length = %lld)",
	    (int) b->nseq, (long long) b->last_na_index + 1);
}

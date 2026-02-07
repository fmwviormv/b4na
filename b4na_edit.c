#include <sys/mman.h>
#include <sys/stat.h>

#include <err.h>
#include <errno.h>
#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "b4na_internal.h"

static void		 read_seq_names(void);
static void		 append_dict(uint32_t, uint32_t);
static void		 dump_b4na(FILE *);

static struct b4na	*old = NULL, *new = NULL;
static struct b4na_seq **seq = NULL;

int
b4na_edit(const char *prog, int argc, const char *const argv[])
{
	int		 fd;
	size_t		 size;
	struct timespec	 now = { 0, 0 };

	if (argc != 2) {
		fprintf(stderr, "usage:  %s %s file < ENTRIES > B4NA\n",
		    prog, argv[0]);
		return 1;
	}
	if ((fd = open(argv[1], O_RDONLY)) == -1)
		err(1, "open");
	if (pledge("stdio", NULL))
		err(1, "pledge");
	if ((old = b4na_load_and_repair(fd, &size, false)) == NULL)
		errx(1, "bad file: maybe you need to repair it");
	warnx("loaded in %u seconds", duration(&now));
	if ((new = calloc(1, sizeof(*new))) == NULL)
		err(1, "calloc");
	new->nseq = 0;
	new->ndict = 0;
	read_seq_names();
	dump_b4na(stdout);
	warnx("writed in %u seconds", duration(&now));
	for (int i = 0; i < new->nseq; ++i)
		free(seq[i]);
	if (seq != NULL)
		free(seq);
	free(new);
	if (munmap(old, size))
		err(1, "munmap");
	if (close(fd))
		err(1, "close");
	return 0;
}

static void
read_seq_names(void)
{
	char		*line = NULL;
	size_t		 size = 0;
	errno = 0;
	while (getline(&line, &size, stdin) != -1) {
		size_t		 i, len = strlen(line);
		int32_t		 index;
		struct b4na_seq	*ps_new;
		const struct b4na_seq *ps_old;

		if (len < 1 || line[len - 1] != '\n')
			errx(1, "unexpected end of file");
		line[len - 1] = 0;
		if (line[0] < '0' || line[0] > '9')
			errx(1, "no index found");
		index = line[0] - '0';
		for (i = 1; line[i] >= '0' && line[i] <= '9'; ++i) {
			long long t = 10LL * index + (line[i] - '0');
			if (t >= old->nseq)
				errx(1, "index too big");
			index = (int32_t) t;
		}
		if (line[i] != ' ' && line[i] != '\t')
			errx(1, "bad separator");
		++i;
		seq = reallocarray(seq, ++new->nseq, sizeof(*seq));
		if (seq == NULL || (ps_new = (struct b4na_seq *)
		    calloc(1, sizeof(*ps_new) + len - i)) == NULL)
			err(1, "memory allocation");
		seq[new->nseq - 1] = ps_new;
		ps_old = b4na_get_seq(old, index);
		ps_new->first_index = (uint32_t) index;  // dirty
		ps_new->last_index =
		    ps_old->last_index - ps_old->first_index;
		if (new->nseq > 1) {
			long long t = seq[new->nseq - 2]->last_index +
			    1LL + ps_new->last_index;
			if ((uint32_t) t != t)
				errx(1, "too long");
			ps_new->last_index = (uint32_t) t;
		}
		memcpy(ps_new->description, line + i, len - i);
		for (int32_t id = 0; id < old->ndict; ++id) {
			uint32_t	 i1 = old->dict[id].index, i2;
			uint32_t	 value = old->dict[id].value;
			i2 = value < 15 ? i1 : value - 15 + i1;
			if (i1 < ps_old->first_index)
				i1 = ps_old->first_index;
			if (i2 > ps_old->last_index)
				i2 = ps_old->last_index;
			if (i2 >= i1)
				append_dict(ps_new->last_index -
				    (ps_old->last_index - i1),
				    value < 15 ? value : i2 - i1 + 15);
		}
	}
	if (errno != 0)
		err(1, "getline");
	if (line != NULL)
		free(line);
}

static void
append_dict(uint32_t index, uint32_t value)
{
	struct b4na_dict	*pd;
	if (value >= 15 && new->ndict > 0 &&
	    (pd = &new->dict[new->ndict - 1])->value >= 15 &&
	    pd->index + pd->value - 14 == index) {
		uint64_t new_value = value;
		new_value += pd->value - 14;
		if ((uint32_t) new_value != new_value)
			errx(1, "too many Ns");
		pd->value = (uint32_t) new_value;
	} else {
		if ((new = realloc(new, (char *)
		    &new->dict[++new->ndict] - (char *) new)) == NULL)
			err(1, "realloc");
		pd = &new->dict[new->ndict - 1];
		pd->index = index;
		pd->value = value;
	}
}

static void
dump_b4na(FILE *f)
{
	if (new->nseq < 1)
		errx(1, "no sequence found");
	memcpy(new->magic, old->magic, sizeof(new->magic));
	new->left_mask = 0;
	new->index_count = 0;
	new->max_ig_length = 0;
	new->last_na_index = seq[new->nseq - 1]->last_index;
	size_t		 max_namelen = 0;
	for (int32_t i = 0; i < new->nseq; ++i) {
		size_t namelen = strlen(seq[i]->description);
		if (max_namelen < namelen)
			max_namelen = namelen;
	}
	uint8_t		 ss = 2;
	size_t		 size = sizeof(struct b4na_seq) + max_namelen;
	while ((size >> ss) != 0)
		++ss;
	new->_shift = ss;
	if (fwrite(new, (char *) &new->dict[new->ndict] - (char *) new,
	    1, f) != 1)
		err(1, "fwrite");
	for (int32_t i = 0; i < new->nseq; ++i) {
		struct b4na_seq	*ps = seq[i];
		int32_t		 old_i = (int32_t) ps->first_index;
		ps->first_index = i > 0 ? seq[i - 1]->last_index + 1 : 0;
		size = strchr(ps->description, 0) - (char *) ps;
		if ((size >> ss) != 0)
			errx(1, "dump_b4na");
		if (fwrite(ps, size, 1, f) != 1)
			err(1, "fwrite");
		while ((size >> ss) == 0) {
			if (putc(0, f) == EOF)
				err(1, "putc");
			++size;
		}
		ps->first_index = (uint32_t) old_i;
	}
	int		 last_byte = 1;
	for (int32_t i = 0; i < new->nseq; ++i) {
		int32_t		 old_i = (int32_t) seq[i]->first_index;
		const struct b4na_seq *ps = b4na_get_seq(old, old_i);
		uint32_t	 old_index = ps->first_index;
		do {
			uint8_t		 value;
			switch (b4na_get_na(old, old_index)) {
			case 1: value = 0; break;
			case 2: value = 1; break;
			case 4: value = 2; break;
			case 8: value = 3; break;
			default: value = 0; break;
			}
			last_byte = (last_byte << 2) | value;
			if (last_byte > 0xff) {
				if (putc(last_byte & 0xff, f) == EOF)
					err(1, "putc");
				last_byte = 1;
			}
		} while (old_index++ != ps->last_index);
	}
	if (last_byte > 1) {
		while (last_byte <= 0xff)
			last_byte <<= 2;
		if (putc(last_byte & 0xff, f) == EOF)
			err(1, "putc");
	}
	warnx("total length = %lld", (long long) new->last_na_index + 1);
}

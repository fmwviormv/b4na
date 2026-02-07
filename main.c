#include <err.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "b4na_internal.h"


const struct {
	char	 name[8];
	int	(*main)(const char *, int, const char *const []);
} command[] = {
	{ "create", b4na_create },
	{ "verify", b4na_verify },
	{ "info", b4na_info },
	{ "edit", b4na_edit },
	{ "fasta", b4na_fasta },
	{ "index", b4na_index },
	{ "uniq", b4na_uniq },
	{ "repair", b4na_repair }
};

enum {
	COMMANDS = sizeof(command) / sizeof(*command)
};

int
main(int argc, const char *const argv[])
{
	const char	*prog = argv[0];
	argc -= 1;
	argv += 1;
	if (argc < 1)
		return b4na_usage(prog);
	for (int i = 0; i < COMMANDS; ++i)
		if (strcmp(argv[0], command[i].name) == 0)
			return command[i].main(prog, argc, argv);
	if (strcmp(argv[0], "help") == 0) {
		if (pledge("stdio", NULL))
			err(1, "pledge");
		if (argc == 1) {
			b4na_usage(prog);
			return 0;
		}
		for (int i = 0; i < COMMANDS; ++i)
			if (strcmp(argv[1], command[i].name) == 0) {
				command[i].main(prog, 0, argv + 1);
				return 0;
			}
	}
	return b4na_usage(prog);
}

int
b4na_usage(const char *prog)
{
	fprintf(stderr, "usage:  %s [help", prog);
	for (int i = 0; i < COMMANDS; ++i)
		fprintf(stderr, "|%s", command[i].name);
	fprintf(stderr, "] ...\n");
	return 1;
}

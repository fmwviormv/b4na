#include <stdio.h>
#include <time.h>

#include "b4na_internal.h"

enum {
	COUNT = 31,
	KMERS = 100 * 1000 * 1000,
	MARGIN = 63,
};

uint8_t		 buf[(KMERS + 2 * MARGIN) / 4 + 1];
uint64_t	 kmers[KMERS];
const uint32_t	 masks[] = {
	0xffff, 0x55555555, 0xe1e1e1e1, 0x49249249
};

int
main(void)
{
	static const unsigned masks[] = {
		0xffff, 0x55555555
	};
	struct timespec	 now = { 0, 0 };
	for (unsigned imask = 0; imask < sizeof(masks) / sizeof(*masks); ++imask) {
		const unsigned mask = masks[imask];
		printf("mask = %x\n", mask);
		for (unsigned count = 0; count < 1048576; ++count)
		for (unsigned i = 0; i < 1024; ++i)
			b4na_get_kmer_nocheck(buf, 64 + i, mask);
		printf("nocheck in %u seconds\n", duration(&now));
		for (unsigned count = 0; count < 1048576; ++count)
		for (unsigned i = 0; i < 1024; ++i)
			b4na_get_kmer_slow(buf, 64 + i, mask);
		printf("slow in %u seconds\n", duration(&now));
	}
	return 0;
}

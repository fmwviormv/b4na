#include <sys/resource.h>

#include <err.h>
#include <time.h>

#include "b4na.h"

int	 b4na_usage(const char *);
int	 b4na_create(const char *, int, const char *const []);
int	 b4na_verify(const char *, int, const char *const []);
int	 b4na_info(const char *, int, const char *const []);
int	 b4na_edit(const char *, int, const char *const []);
int	 b4na_fasta(const char *, int, const char *const []);
int	 b4na_index(const char *, int, const char *const []);
int	 b4na_uniq(const char *, int, const char *const []);
int	 b4na_repair(const char *, int, const char *const []);

struct b4na	*b4na_load_and_repair(int, size_t *, bool);
uint64_t	 b4na_get_kmer_slow(const uint8_t *, uint32_t, uint32_t);

static inline unsigned
duration(struct timespec *now)
{
	struct timespec	 start = *now;
	if (clock_gettime(CLOCK_PROCESS_CPUTIME_ID, now))
		err(1, "clock_gettime");
	time_t seconds = now->tv_sec - start.tv_sec;
	if (now->tv_nsec >= start.tv_nsec)
		++seconds;
	if ((unsigned) seconds != seconds)
		errx(1, "time overflow");
	return (unsigned) seconds;
}

#ifndef __OpenBSD__
static inline int
pledge(const char *promises, const char *execpromises)
{
	struct rlimit	 rlp = { 0, 0 };
	(void) promises;
	(void) execpromises;
	if (setrlimit(RLIMIT_NOFILE, &rlp))
		errx("setrlimit");
	return 0;
}
#endif

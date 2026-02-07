CFLAGS += -std=c17 -Wall -Wextra -Werror
SRCS = main.c b4na.c b4na_create.c b4na_verify.c b4na_info.c \
	b4na_edit.c b4na_fasta.c b4na_index.c b4na_uniq.c \
	b4na_repair.c
OBJS = $(SRCS:.c=.o)
BENCHMARK_OBJS = benchmark.o b4na.o b4na_repair.o

build: b4na

clean:
	rm -f b4na benchmark $(OBJS)

test: benchmark
	./benchmark

b4na: $(OBJS)
	$(CC) $(CFLAGS) $(LDFLAGS) -o b4na $(OBJS)

benchmark: $(BENCHMARK_OBJS)
	$(CC) $(CFLAGS) $(LDFLAGS) -o benchmark $(BENCHMARK_OBJS)

$(OBJS) benchmark.o: b4na.h b4na_internal.h

.PHONY: build clean test

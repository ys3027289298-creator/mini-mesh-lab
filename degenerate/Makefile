CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: degenerate

degenerate: src/degenerate.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: degenerate
	./degenerate

clean:
	rm -f degenerate

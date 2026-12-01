CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: uv

uv: src/uv.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: uv
	./uv

clean:
	rm -f uv

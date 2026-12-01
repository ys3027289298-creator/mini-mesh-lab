CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: winding

winding: src/winding.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: winding
	./winding

clean:
	rm -f winding

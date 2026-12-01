CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: distance

distance: src/distance.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: distance
	./distance

clean:
	rm -f distance

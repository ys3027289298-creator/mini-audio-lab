CC ?= gcc
CFLAGS ?= -O2 -std=c11 -Wall -Wextra

all: occlusion

occlusion: src/occlusion.c
	$(CC) $(CFLAGS) $< -o $@ -lm

test: occlusion
	./occlusion

clean:
	rm -f occlusion

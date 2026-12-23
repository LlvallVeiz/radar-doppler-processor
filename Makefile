CC      ?= cc
CFLAGS  ?= -O2 -std=c11 -Wall -Wextra -Wpedantic
CPPFLAGS += -Iinclude -D_POSIX_C_SOURCE=200809L
LDLIBS  += -lm

LIB_SRC := src/rng.c src/fft.c src/scene.c src/processor.c src/cfar.c src/io.c
LIB_OBJ := $(LIB_SRC:.c=.o)

all: radar-doppler

radar-doppler: src/main.o $(LIB_OBJ)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

tests/test_radar: tests/test_radar.o $(LIB_OBJ)
	$(CC) $(CFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -c -o $@ $<

test: tests/test_radar
	./tests/test_radar

demo: radar-doppler
	./radar-doppler demo

validate: radar-doppler
	./radar-doppler validate

preview: demo
	python3 tools/make_preview.py

clean:
	rm -f radar-doppler tests/test_radar src/*.o tests/*.o

.PHONY: all test demo validate preview clean

# Convenience Makefile for POSIX systems (Linux, macOS, MSYS2).
# The authoritative build used by the test suite is CMake + CTest.
#
#   make            release build
#   make debug      AddressSanitizer/UBSan build
#   make tsan       ThreadSanitizer build
#   make clean

CC      ?= cc
CFLAGS  ?= -O3 -std=c11 -Wall -Wextra -Wpedantic -Wshadow \
           -D_POSIX_C_SOURCE=200809L
LDFLAGS ?=
LDLIBS  ?= -pthread -lm

SRC := $(wildcard src/*.c)
OBJ := $(SRC:.c=.o)
DEP := $(OBJ:.o=.d)
BIN := minicalo

.PHONY: all debug tsan clean

all: $(BIN)

$(BIN): $(OBJ)
	$(CC) $(LDFLAGS) -o $@ $(OBJ) $(LDLIBS)

debug: CFLAGS := -O1 -g -std=c11 -Wall -Wextra -Wpedantic -Wshadow \
                 -D_POSIX_C_SOURCE=200809L \
                 -fsanitize=address,undefined -fno-omit-frame-pointer
debug: LDFLAGS := -fsanitize=address,undefined
debug: clean $(BIN)

tsan: CFLAGS := -O1 -g -std=c11 -Wall -Wextra -Wpedantic -Wshadow \
                -D_POSIX_C_SOURCE=200809L \
                -fsanitize=thread -fno-omit-frame-pointer
tsan: LDFLAGS := -fsanitize=thread
tsan: clean $(BIN)

%.o: %.c
	$(CC) $(CFLAGS) -MMD -MP -Iinclude -c $< -o $@

clean:
	$(RM) $(BIN) $(OBJ) $(DEP)

-include $(DEP)

CC       = gcc
CFLAGS   = -std=c89 -Wall -Wextra -pedantic-errors -g -O2 -I. -MMD -MP
LDLIBS   = -lm

BUILD = build

LIB_SRCS = $(wildcard src/*.c)
LIB_OBJS = $(LIB_SRCS:src/%.c=$(BUILD)/%.o)

A1_SRCS = $(wildcard assignment1/problem*.c)
A1_OBJS = $(A1_SRCS:%.c=$(BUILD)/%.o)
A1_BINS = $(A1_OBJS:.o=)

A3_SRCS = $(wildcard assignment3/problem*.c)
A3_OBJS = $(A3_SRCS:%.c=$(BUILD)/%.o)
A3_BINS = $(A3_OBJS:.o=)

#MAIN_SRC = main.c
#MAIN_OBJS = $(MAIN_SRCS:src/%.c=$(BUILD)/%.o)

.PHONY: all assignment1 assignment3 run clean

all: assignment1 assignment3

assignment1: $(A1_BINS)

assignment3: $(A3_BINS)

$(A1_BINS) $(A3_BINS): %: %.o $(LIB_OBJS)
	$(CC) -o $@ $^ $(LDLIBS)

$(A1_OBJS): $(BUILD)/%.o: %.c | $(BUILD)/assignment1
	$(CC) $(CFLAGS) -c -o $@ $<

$(A3_OBJS): $(BUILD)/%.o: %.c | $(BUILD)/assignment3
	$(CC) $(CFLAGS) -c -o $@ $<

$(BUILD)/%.o: src/%.c | $(BUILD)
	$(CC) $(CFLAGS) -c -o $@ $<

$(BUILD) $(BUILD)/assignment1 $(BUILD)/assignment3:
	mkdir -p $@

run-%: $(BUILD)/assignment1/%
	./$<

run: assignment1
	for p in $(A1_BINS); do echo "== $$p"; ./$$p || exit 1; done



clean:
	rm -rf $(BUILD)

-include $(LIB_OBJS:.o=.d) $(A1_OBJS:.o=.d) $(A3_OBJS:.o=.d)

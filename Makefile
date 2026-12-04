CC     = gcc
CFLAGS = -std=c89 -Wall -Wextra -pedantic-errors -g -O2 -I. -MMD -MP
LDLIBS = -lm

BUILD    = build
LIB_OBJS = $(patsubst src/%.c,$(BUILD)/%.o,$(wildcard src/*.c))
BINS     = $(BUILD)/buchberger_test $(BUILD)/f4_gb_test

.PHONY: all clean

all: $(BINS)

$(BINS): $(BUILD)/%: $(BUILD)/%.o $(LIB_OBJS)
	$(CC) -o $@ $^ $(LDLIBS)

$(BUILD)/%.o: src/%.c | $(BUILD)
	$(CC) $(CFLAGS) -c -o $@ $<

$(BUILD)/%.o: tests/%.c | $(BUILD)
	$(CC) $(CFLAGS) -c -o $@ $<

$(BUILD):
	mkdir -p $@

clean:
	rm -rf $(BUILD)

-include $(LIB_OBJS:.o=.d) $(BINS:=.d)

# mini-align Makefile（骨架已给，可按需增强）
CC     ?= gcc
CFLAGS ?= -Wall -Wextra -O2 -MMD -MP
TARGET ?= mini-align
BUILD  ?= build

SRCS := $(wildcard src/*.c)
OBJS := $(SRCS:src/%.c=$(BUILD)/%.o)
DEPS := $(OBJS:.o=.d)

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(CFLAGS) -o $@ $^

$(BUILD)/%.o: src/%.c | $(BUILD)
	$(CC) $(CFLAGS) -Iinclude -c $< -o $@

$(BUILD):
	mkdir -p $(BUILD)

# F6: make test —— 数据生成 + 运行比对 + 准确率核对
test: $(TARGET)
	bash tests/test.sh

clean:
	rm -rf $(BUILD) $(TARGET)

-include $(DEPS)
.PHONY: all test clean

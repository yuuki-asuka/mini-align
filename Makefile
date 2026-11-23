# mini-align Makefile（骨架已给，按需增强：加 -pthread 与线程数跑分目标）
CC     ?= gcc
# -pthread：pthread 多线程比对（加分项）；编译与链接都需要
CFLAGS ?= -Wall -Wextra -O2 -MMD -MP -pthread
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

# F6: make test —— 数据生成 + 运行比对 + 准确率核对 + SAM 规范检查
test: $(TARGET)
	bash tests/test.sh

# 加分项：单线程 vs 多线程耗时对比（生成 1000 条 read 压测）
bench: $(TARGET)
	@bash scripts/bench.sh

clean:
	rm -rf $(BUILD) $(TARGET) $(TARGET).exe

-include $(DEPS)
.PHONY: all test clean bench

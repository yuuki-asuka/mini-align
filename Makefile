# mini-align Makefile（骨架已给，按需增强：pthread、bench、可控的编译器选择）
#
# 关于 CC：make 自带一个内置变量 CC=cc，所以写 `CC ?= gcc` 是**没用的**——
# ?= 只在变量未定义时才赋值，而内置的 CC 已经算"已定义"。
# 结果就是裸 `make` 会用 cc，而不是 gcc。开发机上 cc 恰好存在看不出问题，
# 但精简镜像（如 ubuntu:24.04 只装 gcc/make）里可能没有 /usr/bin/cc，
# 构建会直接失败，而验收脚本和 Dockerfile 用的都是裸 `make`。
# 下面这段只在内置默认值时改成 gcc；命令行的 `make CC=clang` 和
# 环境变量 CC 仍然优先，不剥夺使用者的选择权。
ifeq ($(origin CC),default)
CC := gcc
endif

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

# 加分项：单线程 vs 多线程耗时对比
bench: $(TARGET)
	@bash scripts/bench.sh

# 看一眼当前选用的编译器（排查环境问题用）
info:
	@echo "CC      = $(CC)   (来源: $(origin CC))"
	@echo "CFLAGS  = $(CFLAGS)"
	@echo "TARGET  = $(TARGET)"
	@$(CC) --version | head -1

clean:
	rm -rf $(BUILD) $(TARGET) $(TARGET).exe

-include $(DEPS)
.PHONY: all test clean bench info

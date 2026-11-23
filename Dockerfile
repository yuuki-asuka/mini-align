# mini-align 环境镜像（F6）—— 构建与测试一键复现
# 用法：docker build -t mini-align . && docker run --rm mini-align
FROM ubuntu:24.04

# awk 是 gen_data.sh / check_accuracy.awk / stats.sh 的依赖，必须显式装
# （ubuntu 基础镜像不保证带 awk，缺了会让 make test 在容器里莫名其妙失败）
RUN apt-get update \
 && apt-get install -y --no-install-recommends gcc make awk bash coreutils \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /app

# 只拷构建与测试需要的东西；.dockerignore 已排除 data/、build/、.git
COPY Makefile .gitattributes README.md ./
COPY include src scripts tests /app/

# 构建期先编译一遍：镜像构建失败就能立刻发现问题
RUN make

# 容器启动即跑完整测试：生成数据 -> 比对 -> SAM 规范 -> 准确率
CMD ["make", "test"]

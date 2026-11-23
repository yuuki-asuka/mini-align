# mini-align 环境镜像（F6）—— 构建与测试一键复现
FROM ubuntu:24.04
RUN apt-get update \
 && apt-get install -y --no-install-recommends gcc make \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY Makefile include src scripts tests /app/
RUN make
CMD ["make", "test"]

FROM debian:bookworm-slim

LABEL name="interpro/phobius"
LABEL tag="1.01-1"

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        bash \
        perl \
        procps \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /work

RUN groupadd -g 1000 ips && \
    useradd -u 1000 -g ips -M -s /usr/sbin/nologin ips
USER ips

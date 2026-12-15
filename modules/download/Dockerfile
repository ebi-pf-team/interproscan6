FROM alpine:3

LABEL name="interpro/download"
LABEL tag="1.0-1"

RUN apk update && \
    apk add --no-cache bash curl procps-ng

RUN addgroup -S -g 1000 ips && \
    adduser -S -D -H -u 1000 -G ips ips
USER ips

FROM interpro/hmmer:3.3-1

LABEL name="interpro/smart"
LABEL tag="1.0-1"

USER root

ENV PATH="/opt/hmmer2/bin:${PATH}"

RUN apt-get update && \
    apt-get install -y --no-install-recommends zip unzip && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /opt/hmmer2
RUN curl -L -O http://eddylab.org/software/hmmer/2.3.2/hmmer-2.3.2.tar.gz && \
    tar -xzf hmmer-2.3.2.tar.gz && \
    rm hmmer-2.3.2.tar.gz && \
    cd hmmer-2.3.2 && \
    ./configure --enable-threads --prefix /opt/hmmer2 && \
    make && \
    make install && \
    cd /opt/hmmer2 && \
    rm -rf hmmer-2.3.2 hmmer2/man man  && \
    find bin -type f ! -name 'hmmpfam' -delete

USER ips

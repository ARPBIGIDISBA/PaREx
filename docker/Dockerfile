# PaREx en contenedor. Uso normal: docker compose (ver docker/docker-compose.yml).
# Build manual desde la raíz del repo (contexto = repo):
#   docker build -f docker/Dockerfile -t parex:24.04 .
#   docker build -f docker/Dockerfile --build-arg UBUNTU_VERSION=26.04 -t parex:26.04 .
ARG UBUNTU_VERSION=24.04
FROM ubuntu:${UBUNTU_VERSION}

ENV DEBIAN_FRONTEND=noninteractive \
    LANG=C.UTF-8 \
    PROGRAMS=/opt/programs

RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates wget unzip git build-essential \
        python3 python3-venv python3-dev \
        default-jre-headless \
        zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev \
        ncbi-blast+ bioperl libmoo-perl libjson-perl liblist-moreutils-perl samtools \
    && rm -rf /var/lib/apt/lists/*

WORKDIR ${PROGRAMS}

# Versiones/commits = los de ../Programs en local (2026-11-30), salvo snippy:
# local es 5.0.0-dev y no tiene bwa; aquí se fija la estable v4.6.0 (trae binarios).
RUN wget -q http://www.usadellab.org/cms/uploads/supplementary/Trimmomatic/Trimmomatic-0.39.zip \
    && unzip -q Trimmomatic-0.39.zip && rm Trimmomatic-0.39.zip

RUN wget -q https://github.com/ablab/spades/releases/download/v3.15.5/SPAdes-3.15.5-Linux.tar.gz \
    && tar -xzf SPAdes-3.15.5-Linux.tar.gz && rm SPAdes-3.15.5-Linux.tar.gz \
    && mv SPAdes-3.15.5-Linux SPAdes-3.15.5

RUN git clone https://bitbucket.org/genomicepidemiology/resfinder.git resfinder \
    && git -C resfinder checkout -q ee7be41 \
    && git clone https://bitbucket.org/genomicepidemiology/kma.git resfinder/kma \
    && git -C resfinder/kma checkout -q 1.6.10 && make -C resfinder/kma \
    && git clone https://bitbucket.org/genomicepidemiology/resfinder_db.git resfinder/db_resfinder \
    && git -C resfinder/db_resfinder checkout -q c0cab25 \
    && git clone https://bitbucket.org/genomicepidemiology/pointfinder_db.git resfinder/db_pointfinder \
    && git -C resfinder/db_pointfinder checkout -q 44ce624

# El samtools que trae snippy no arranca en Ubuntu moderno: se usa el de apt.
RUN git clone https://github.com/tseemann/snippy.git && git -C snippy checkout -q v4.6.0 \
    && ln -sf /usr/bin/samtools snippy/binaries/linux/samtools \
    && git clone https://github.com/tseemann/mlst.git && git -C mlst checkout -q 016df65 \
    && git clone https://github.com/tseemann/any2fasta.git && git -C any2fasta checkout -q df3e553

ENV PATH=/opt/venv/bin:${PROGRAMS}/resfinder/kma:${PROGRAMS}/snippy/bin:${PROGRAMS}/mlst/bin:${PROGRAMS}/any2fasta:${PROGRAMS}/SPAdes-3.15.5/bin:${PATH} \
    CGE_BLASTN=blastn \
    CGE_KMA=kma \
    CGE_RESFINDER_RESGENE_DB=${PROGRAMS}/resfinder/db_resfinder \
    CGE_RESFINDER_RESPOINT_DB=${PROGRAMS}/resfinder/db_pointfinder

# Python en venv (PEP 668). Fijadas a las versiones locales salvo pandas/numpy,
# cuyas versiones locales (2.0.3/1.24.4) no tienen wheels para Python 3.12.
COPY requirements.txt /tmp/requirements.txt
RUN python3 -m venv /opt/venv \
    && pip install --no-cache-dir -r /tmp/requirements.txt \
        "pandas>=2.2,<2.3" resfinder==4.5.0 \
        tabulate==0.9.0 biopython==1.83 cgecore==1.5.6 gitpython==3.1.45 python-dateutil==2.9.0.post0 \
        setuptools  # SPAdes 3.15.5 importa distutils (eliminado en Python 3.12)

# Falla el build si alguna herramienta no arranca.
RUN snippy --check && mlst --check && spades.py --version \
    && for t in bwa bcftools freebayes vt seqtk; do \
         ${PROGRAMS}/snippy/binaries/linux/$t --version >/dev/null 2>&1 \
         || ${PROGRAMS}/snippy/binaries/linux/$t 2>&1 | head -1 | grep -qv "error while loading" \
         || { echo "snippy/$t no arranca"; exit 1; }; done \
    && java -jar ${PROGRAMS}/Trimmomatic-0.39/trimmomatic-0.39.jar -version \
    && kma -v && blastn -version

WORKDIR /opt/parex
COPY . .
RUN python3 docker/make_configs.py \
    && if [ -f requirements-dev.txt ]; then pip install --no-cache-dir -r requirements-dev.txt; fi

# Tests: python3 -m pytest
#   regresión con datos reales: PAREX_TEST_PROJECT=/data/Projects/<P> python3 -m pytest -m local

# Consola interactiva en /opt/parex: python3 parex.py PROYECTO resistome
CMD ["bash"]

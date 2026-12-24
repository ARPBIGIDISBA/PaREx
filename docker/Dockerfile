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
        ca-certificates wget unzip git build-essential cmake \
        python3 python3-venv python3-dev \
        default-jre-headless \
        zlib1g-dev libbz2-dev liblzma-dev libcurl4-openssl-dev \
        ncbi-blast+ bioperl libmoo-perl libjson-perl liblist-moreutils-perl samtools \
    && rm -rf /var/lib/apt/lists/*

WORKDIR ${PROGRAMS}

# --- Versiones fijadas: ÚNICO sitio donde se cambian. Ver docs/UPDATING.md y docker/update.sh ---
# Base 2026-11-30 = ../Programs local, salvo snippy (local 5.0.0-dev sin binarios; aquí v4.6.0 estable).
ARG TRIMMOMATIC_VERSION=0.39
ARG SPADES_VERSION=3.15.5
ARG RESFINDER_REF=ee7be41
ARG KMA_REF=1.6.10
ARG RESFINDER_DB_REF=c0cab25
ARG POINTFINDER_DB_REF=44ce624
ARG SNIPPY_REF=v4.6.0
ARG MLST_REF=016df65
ARG ANY2FASTA_REF=df3e553
ARG MICROMAMBA_VERSION=2.10.0
ARG ARIBA_VERSION=2.14.6
ARG CARD_VERSION=4.0.2

# Rutas sin versión (Trimmomatic/, SPAdes/) para que make_configs.py y PATH no dependan de ella.
RUN wget -q http://www.usadellab.org/cms/uploads/supplementary/Trimmomatic/Trimmomatic-${TRIMMOMATIC_VERSION}.zip \
    && unzip -q Trimmomatic-${TRIMMOMATIC_VERSION}.zip && rm Trimmomatic-${TRIMMOMATIC_VERSION}.zip \
    && mv Trimmomatic-${TRIMMOMATIC_VERSION} Trimmomatic \
    && mv Trimmomatic/trimmomatic-${TRIMMOMATIC_VERSION}.jar Trimmomatic/trimmomatic.jar

# SPAdes compilado desde fuente: el binario precompilado 3.15.5 (glibc antigua) da segfault en spades-hammer
# sobre Ubuntu 24.04 (glibc 2.39). -include cstdint: GCC 13 ya no lo incluye de forma transitiva.
RUN wget -q https://github.com/ablab/spades/releases/download/v${SPADES_VERSION}/SPAdes-${SPADES_VERSION}.tar.gz \
    && tar -xzf SPAdes-${SPADES_VERSION}.tar.gz && rm SPAdes-${SPADES_VERSION}.tar.gz \
    && cd SPAdes-${SPADES_VERSION} \
    && CXXFLAGS="-include cstdint" PREFIX=${PROGRAMS}/SPAdes ./spades_compile.sh -j $(nproc) > /tmp/spades_build.log 2>&1 \
       || { tail -50 /tmp/spades_build.log; exit 1; } \
    && cd .. && rm -rf SPAdes-${SPADES_VERSION} /tmp/spades_build.log

RUN git clone https://bitbucket.org/genomicepidemiology/resfinder.git resfinder \
    && git -C resfinder checkout -q ${RESFINDER_REF} \
    && git clone https://bitbucket.org/genomicepidemiology/kma.git resfinder/kma \
    && git -C resfinder/kma checkout -q ${KMA_REF} && make -C resfinder/kma \
    && git clone https://bitbucket.org/genomicepidemiology/resfinder_db.git resfinder/db_resfinder \
    && git -C resfinder/db_resfinder checkout -q ${RESFINDER_DB_REF} \
    && git clone https://bitbucket.org/genomicepidemiology/pointfinder_db.git resfinder/db_pointfinder \
    && git -C resfinder/db_pointfinder checkout -q ${POINTFINDER_DB_REF}

# El samtools 1.10 que trae snippy 4.6.0 necesita libncursesw.so.5 (no existe en Ubuntu 24.04): se usa el de apt.
RUN git clone https://github.com/tseemann/snippy.git && git -C snippy checkout -q ${SNIPPY_REF} \
    && ln -sf /usr/bin/samtools snippy/binaries/linux/samtools \
    && git clone https://github.com/tseemann/mlst.git && git -C mlst checkout -q ${MLST_REF} \
    && git clone https://github.com/tseemann/any2fasta.git && git -C any2fasta checkout -q ${ANY2FASTA_REF}

# ARIBA en un entorno propio (bioconda): --no-rc --override-channels para no tocar los canales de Anaconda.
# No se pone su bin/ en el PATH global (trae python 3.9, spades 4.0.0 y samtools 1.18, que taparían los de la
# imagen): el envoltorio /usr/local/bin/ariba lo antepone solo para ARIBA, así "ARIBA_CMD": ["ariba"] funciona.
RUN mkdir -p micromamba \
    && wget -qO- https://micro.mamba.pm/api/micromamba/linux-64/${MICROMAMBA_VERSION} | tar -xj -C micromamba bin/micromamba \
    && MAMBA_ROOT_PREFIX=${PROGRAMS}/micromamba/root micromamba/bin/micromamba create -y -q --no-rc --override-channels \
        -p ${PROGRAMS}/ariba -c conda-forge -c bioconda ariba=${ARIBA_VERSION} \
    && MAMBA_ROOT_PREFIX=${PROGRAMS}/micromamba/root micromamba/bin/micromamba clean -a -y -q \
    && rm -rf micromamba ${PROGRAMS}/ariba/man ${PROGRAMS}/ariba/include ${PROGRAMS}/ariba/share/doc \
    && find ${PROGRAMS}/ariba -name '*.a' -delete \
    && printf '#!/bin/sh\nPATH=%s/ariba/bin:$PATH exec %s/ariba/bin/ariba "$@"\n' ${PROGRAMS} ${PROGRAMS} > /usr/local/bin/ariba \
    && chmod +x /usr/local/bin/ariba \
    && (cd /tmp && ariba version 2>&1 | grep -q "Everything looks OK: True")

# ResFinder lee con git la versión de sus BD; el contenedor corre como el usuario del host (no root) y git
# rechaza repos de otro dueño ("dubious ownership") -> BrokenPipeError intermitente con -j > 1.
RUN git config --system --add safe.directory '*'

# Manifiesto de versiones dentro de la imagen (lo lee update.sh y queda en los logs de validación).
RUN { echo "UBUNTU=$(. /etc/os-release && echo $VERSION_ID)"; \
      echo "TRIMMOMATIC=${TRIMMOMATIC_VERSION}"; echo "SPADES=${SPADES_VERSION}"; \
      echo "RESFINDER=${RESFINDER_REF}"; echo "KMA=${KMA_REF}"; \
      echo "RESFINDER_DB=${RESFINDER_DB_REF}"; echo "POINTFINDER_DB=${POINTFINDER_DB_REF}"; \
      echo "SNIPPY=${SNIPPY_REF}"; echo "MLST=${MLST_REF}"; echo "ANY2FASTA=${ANY2FASTA_REF}"; \
      echo "ARIBA=${ARIBA_VERSION}"; echo "CARD=${CARD_VERSION}"; \
    } > ${PROGRAMS}/VERSIONS

ENV PATH=/opt/venv/bin:${PROGRAMS}/resfinder/kma:${PROGRAMS}/snippy/bin:${PROGRAMS}/mlst/bin:${PROGRAMS}/any2fasta:${PROGRAMS}/SPAdes/bin:${PATH} \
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
        setuptools  # SPAdes 3.x importa distutils (eliminado en Python 3.12)

# Falla el build si alguna herramienta no arranca.
RUN snippy --check && mlst --check && spades.py --version \
    && for t in bwa bcftools freebayes vt seqtk; do \
         ${PROGRAMS}/snippy/binaries/linux/$t --version >/dev/null 2>&1 \
         || ${PROGRAMS}/snippy/binaries/linux/$t 2>&1 | head -1 | grep -qv "error while loading" \
         || { echo "snippy/$t no arranca"; exit 1; }; done \
    && java -jar ${PROGRAMS}/Trimmomatic/trimmomatic.jar -version \
    && kma -v && blastn -version \
    && pip freeze > ${PROGRAMS}/VERSIONS.pip && blastn -version | head -1 >> ${PROGRAMS}/VERSIONS \
    && samtools --version | head -1 >> ${PROGRAMS}/VERSIONS

# Bases de ARIBA construidas en la imagen (resfinder desde db_resfinder de arriba, CARD fijada por CARD_VERSION):
# PaREX-databases se monta en solo lectura y así el contenedor no necesita escribir ni bajar nada al ejecutar.
# Solo se copian los dos ficheros que hacen falta, para no reconstruirlas con cada cambio del código.
COPY programs_scripts/ariba_prepare_db.py /tmp/ariba_prep/
COPY programs_scripts/modules/general_functions.py /tmp/ariba_prep/modules/
RUN cd /tmp/ariba_prep \
    && python3 ariba_prepare_db.py resfinder ${PROGRAMS}/resfinder/db_resfinder ${PROGRAMS}/ariba_databases/resfinder \
    && python3 ariba_prepare_db.py card https://card.mcmaster.ca/download/0/broadstreet-v${CARD_VERSION}.tar.bz2 \
        ${PROGRAMS}/ariba_databases/card \
    && rm -rf /tmp/ariba_prep ${PROGRAMS}/ariba_databases/card/source

WORKDIR /opt/parex
COPY . .
RUN python3 docker/make_configs.py \
    && if [ -f requirements-dev.txt ]; then pip install --no-cache-dir -r requirements-dev.txt; fi

# Tests: python3 -m pytest
#   regresión con datos reales: PAREX_TEST_PROJECT=/data/Projects/<P> python3 -m pytest -m local

# Consola interactiva en /opt/parex: python3 parex.py PROYECTO resistome
CMD ["bash"]

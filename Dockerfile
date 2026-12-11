# Use a minimal Ubuntu base image
# rocker/rstudio:4.4.1 linux/amd64 as built on 2024-06-14, the base of v1.2.0
FROM rocker/rstudio:4.4.1@sha256:853bc686c132b6f07ec024142612d7d01ea4d2a0716fe269d36adf4d4487c19c

# No prompts
ENV DEBIAN_FRONTEND=noninteractive

# Install wget, curl, ca-certificates, and build essentials
# everything before vim was recommended for singularity
# use the Ubuntu archive as it was when v1.2.0 was built
RUN sed -i -E 's#http://(archive|security)\.ubuntu\.com/ubuntu/?#https://snapshot.ubuntu.com/ubuntu/20240721T015000Z/#' /etc/apt/sources.list && \
    apt-get update && apt-get install -y --no-install-recommends \
    vim \
    wget \
    git \
    curl \
    unzip \
    locales \
    openssh-client \
    ca-certificates \
    build-essential \
    libffi-dev \
    libssl-dev \
    zlib1g-dev && \
    apt-get clean && \
    apt-get autoremove --yes && \
    rm -rf /var/lib/apt/lists/* /var/cache/apt/*

# Install micromamba
# this could be simplified by using their install script
# yes "" | "${SHELL}" <(curl -L micro.mamba.pm/install.sh)
RUN curl -sL https://micro.mamba.pm/api/micromamba/linux-64/1.5.8 | tar -xj && \
    echo "b32122ae721024883e97d8ec03f1b6e64bc8fd0e3d5008e1f13dd1e7989497f9  /bin/micromamba" | sha256sum -c - && \
    chmod +x /bin/micromamba && \
    /bin/micromamba shell init -s bash -p /opt/conda && \
    touch /root/.bashrc && \
    mkdir -p /opt/conda && \
    grep -v '[ -z "$PS1" ] && return' /root/.bashrc > /opt/conda/bashrc

# Copy the lock file into the container
# docker.lock lists the exact packages from v1.2.0, without pytools and platformdirs
COPY env/docker.lock .

# Create micromamba environment with docker.lock
# this works better when creating a new environment as opposed to updating base
SHELL ["/bin/bash", "-l" ,"-c"]

RUN source /opt/conda/bashrc && \
    micromamba create -n find-pauses -f docker.lock && \
    micromamba clean --all --yes

# Set environment variables
ENV PATH="/opt/conda/envs/find-pauses/bin:$PATH"
ENV MAMBA_ROOT_PREFIX="/opt/conda"

# Set up locale
RUN locale-gen en_US.UTF-8
ENV LANG=en_US.UTF-8
ENV LC_ALL=en_US.UTF-8

# Install R packages
COPY renv.lock .

ENV R_LIBS_USER="/opt/conda/envs/find-pauses/lib/R/library"

RUN source /opt/conda/bashrc && \
    micromamba activate find-pauses && \
    Rscript -e "install.packages('https://cran.r-project.org/src/contrib/Archive/renv/renv_0.16.0.tar.gz', repos = NULL, type = 'source')" && \
    MAKEFLAGS=-j8 Rscript -e "renv::restore(lockfile = 'renv.lock')"

# Create environment for building gene lists
COPY env/gene-lists.lock .

RUN source /opt/conda/bashrc && \
    micromamba create -n gene-lists -f gene-lists.lock && \
    micromamba clean --all --yes

ENV PATH="$PATH:/opt/conda/envs/gene-lists/bin"

RUN /opt/conda/envs/find-pauses/bin/python3 -m pip install \
    --no-cache-dir \
    --no-deps \
    gtfparse==1.2.1

# Activate the environment
ENTRYPOINT ["/bin/bash", "-c", "source /opt/conda/bashrc && micromamba activate find-pauses && exec bash"]



# Use the official Ubuntu base image
FROM ubuntu:24.04

# Set non-interactive mode for apt-get
ENV DEBIAN_FRONTEND=noninteractive

# Arguments
# Set the default Python version to 3.12
ARG PYTHON_VERSION=3.12
# ARG INT_SIZE=int32

# Install system dependencies, opencascade and remove cache files after
# installing packages
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
    gfortran \
    libopenmpi-dev \
    libhdf5-openmpi-dev \
    libocct-foundation-dev \
    libocct-modeling-algorithms-dev \
    libocct-data-exchange-dev \
    libocct-modeling-data-dev \
    libocct-draw-dev \
    libglu1-mesa-dev \
    mesa-common-dev \
    libosmesa6-dev \
    xorg-dev \
    tk-dev \
    libncurses-dev \
    libreadline-dev \
    liblzma-dev \
    time \
    curl \
    libssl-dev \
    zlib1g-dev \
    libbz2-dev \
    libsqlite3-dev \
    llvm \
    xz-utils \
    libffi-dev \
    libyaml-dev \
    libgdbm-dev \
    libdb-dev \
    libpcap-dev \
    libmysqlclient-dev \
    && rm -rf /var/lib/apt/lists/*

# Set environment variables for compatibility with amd64 and arm64 architectures
ARG TARGETARCH
ENV MPI_HOME=/usr/lib/${TARGETARCH}-linux-gnu/openmpi
ENV CPATH=${MPI_HOME}/include
ENV LIBRARY_PATH=${MPI_HOME}/lib

# Install uv
COPY --from=ghcr.io/astral-sh/uv:0.14.0 /uv /uvx /usr/local/bin/
RUN uv --version

# Install latest Python PYTHON_VERSION distribution through uv
RUN uv python upgrade --reinstall ${PYTHON_VERSION} \
    && uv python list --only-installed

# Create a uv virtual environment
ENV VIRTUAL_ENV=/root/.virtualenvs/cassiopee
ENV PATH="${VIRTUAL_ENV}/bin:${PATH}"
RUN uv venv --seed --python ${PYTHON_VERSION} ${VIRTUAL_ENV} \
    && uv pip install --no-cache \
        "setuptools>=61" \
        "scons>=4.4.0" \
        "numpy>=2.0" \
        "mpi4py>=3.1.3" \
        "matplotlib>=3.5.3"

ENV PIP_ROOT_USER_ACTION=ignore

# Configure Tcl/Tk for uv-managed Python
RUN python - <<'PY'
import sys
from pathlib import Path

root = Path(sys.base_prefix)
tcl = next(root.rglob("init.tcl"), None)
tk = next(root.rglob("tk.tcl"), None)
if tcl is None or tk is None:
    raise RuntimeError("Tcl/Tk support files not found in uv Python")
Path("/opt/tcl-library").symlink_to(tcl.parent)
Path("/opt/tk-library").symlink_to(tk.parent)
PY

ENV TCL_LIBRARY=/opt/tcl-library
ENV TK_LIBRARY=/opt/tk-library
    
# Set environment variables for Cassiopee
ENV CASSIOPEE=/Cassiopee
ENV CASSIOPEE_INSTALL_PREFIX="$VIRTUAL_ENV"
RUN case "${TARGETARCH}" in \
        amd64) echo "MACHINE=ubuntu" ;; \
        arm64) echo "MACHINE=ubuntu_arm64" ;; \
        *) echo "Unsupported architecture: ${TARGETARCH}" && exit 1 ;; \
    esac > /etc/cassiopee-machine.env

# Do not prevent mpirun to run as root
ENV OMPI_ALLOW_RUN_AS_ROOT=1
ENV OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

# Set the working directory in the container
WORKDIR $CASSIOPEE

# Copy the current directory contents into the container
COPY . $CASSIOPEE

# Change the default shell to be the bash shell
SHELL ["/bin/bash", "-c"]

# Source environment and run install script
RUN . /etc/cassiopee-machine.env && echo "Using MACHINE=${MACHINE}" \
    && . $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8 \
    && export PRODMODE=3 \
    && export OMP_NUM_THREADS=2 \
    && cd $CASSIOPEE \
    && ./install

# Default command to run the application: start an interactive shell session
ENTRYPOINT ["/bin/bash", "-i", "-c", "source $VIRTUAL_ENV/bin/activate && exec /bin/bash -i"]

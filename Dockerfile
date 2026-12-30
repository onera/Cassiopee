# Use the official Ubuntu base image
FROM ubuntu:24.04 AS builder

# Arguments
ARG PYTHON_VERSION=3.12
ARG INT_SIZE=int32
ARG INCLUDE_TESTS=1

# Set non-interactive mode for apt-get
ARG DEBIAN_FRONTEND=noninteractive

# Install build dependencies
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
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# Set environment variables for compatibility with amd64 and arm64 architectures
ARG TARGETARCH
ENV MPI_HOME=/usr/lib/${TARGETARCH}-linux-gnu/openmpi
ENV CPATH=${MPI_HOME}/include
ENV LIBRARY_PATH=${MPI_HOME}/lib

# Install uv
COPY --from=ghcr.io/astral-sh/uv:0.14.0 /uv /uvx /usr/local/bin/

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
    
# Set environment variables for Cassiopee
ENV CASSIOPEE=/Cassiopee
ENV CASSIOPEE_INSTALL_PREFIX="$VIRTUAL_ENV"
RUN case "${TARGETARCH}" in \
        amd64) MACHINE=ubuntu ;; \
        arm64) MACHINE=ubuntu_arm64 ;; \
        *) echo "Unsupported architecture: ${TARGETARCH}" && exit 1 ;; \
    esac \
    && case "${INT_SIZE}" in \
        int32) ;; \
        int64) MACHINE="${MACHINE}_i8" ;; \
        *) echo "Unsupported integer size: ${INT_SIZE}" && exit 1 ;; \
    esac \
    && echo "MACHINE=${MACHINE}" > /etc/cassiopee-machine.env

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
    && ./install \
    && ./clean

# Copy all tests and data in a temporary folder
RUN mkdir -p /tmp/cassiopee-tests/Cassiopee; \
    if [ "$INCLUDE_TESTS" = "1" ]; then \
        cd "$CASSIOPEE"; \
        find Cassiopee -type f -path '*/test/*.py' \
            -exec cp --parents -t /tmp/cassiopee-tests {} +; \
        cp --parents \
            Cassiopee/Connector/test/naca1DNS.cgns \
            Cassiopee/Post/test/stress_419.cgns \
            Cassiopee/Apps/test/naca1DRANS.cgns \
            Cassiopee/Apps/test/premirabelle.cgns \
            Cassiopee/OCC/test/cube.cgns \
            /tmp/cassiopee-tests; \
        find Cassiopee/Converter/test -maxdepth 1 -type f \
            -name 'tec?*-*.*' \
            -exec cp --parents -t /tmp/cassiopee-tests {} +; \
        find Cassiopee/Intersector/test -maxdepth 1 -type f \
            -name 'boolNG_M?.tp' \
            -exec cp --parents -t /tmp/cassiopee-tests {} +; \
        find Cassiopee/OCC/test -maxdepth 1 -type f \
            \( -name '*.step' -o -name '*.iges' \) \
            -exec cp --parents -t /tmp/cassiopee-tests {} +; \
    elif [ "$INCLUDE_TESTS" != "0" ]; then \
        echo "Unsupported INCLUDE_TESTS value: $INCLUDE_TESTS" >&2; \
        exit 1; \
    fi


# Use the official Ubuntu base image
FROM ubuntu:24.04 AS runtime

# Arguments
ARG PYTHON_VERSION=3.12
ARG INT_SIZE=int32

# Allow container inspection
LABEL org.onera.cassiopee.integer-size="${INT_SIZE}" \
      org.onera.cassiopee.python-series="${PYTHON_VERSION}"

# Set non-interactive mode for apt-get
ARG DEBIAN_FRONTEND=noninteractive

# Python environment
ENV VIRTUAL_ENV=/root/.virtualenvs/cassiopee
ENV PATH="${VIRTUAL_ENV}/bin:${PATH}"

# Cassiopee environment
ENV CASSIOPEE=/Cassiopee

# Do not prevent mpirun to run as root
ENV OMPI_ALLOW_RUN_AS_ROOT=1
ENV OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1

# Install runtime dependencies
RUN apt-get update && apt-get install -y --no-install-recommends \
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
    libgfortran5 \
    libgomp1 \
    libx11-6 \
    libxmu6 \
    libxext6 \
    libxi6 \
    libxrender1 \
    libxft2 \
    libxss1 \
    libfontconfig1 \
    && rm -rf /var/lib/apt/lists/*

# Copy uv-managed Python distribution
COPY --from=builder /root/.local/share/uv/python /root/.local/share/uv/python

# Copy Cassiopee virtual environment
COPY --from=builder /root/.virtualenvs/cassiopee /root/.virtualenvs/cassiopee

# Copy Cassiopee tests
COPY --from=builder /tmp/cassiopee-tests/Cassiopee/ $CASSIOPEE/Cassiopee/

# Set the working directory in the container
WORKDIR $CASSIOPEE/Cassiopee/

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

# Default command to run the application: start an interactive shell session
ENTRYPOINT ["/bin/bash", "-i", "-c", "source $VIRTUAL_ENV/bin/activate && exec /bin/bash -i"]

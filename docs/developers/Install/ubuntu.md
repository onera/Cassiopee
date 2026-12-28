# Installation on linux (ubuntu)

Tested on ubuntu 24.04.

## Contents

- [Installation dependencies](#installation-dependencies)

- [Installation from source](#installation-from-source)
  - [System-installation from source](#system-installation-from-source)
  - [Installation from source using `venv`](#installation-from-source-using-venv)
  - [Installation from source using `pyenv`](#installation-from-source-using-pyenv)
  - [Installation from source using `uv`](#installation-from-source-using-uv)
  - [Installation from source using Conda](#installation-from-source-using-conda)
  - [Installation from source using Mamba](#installation-from-source-using-mamba)

- [Installation from binaries](#installation-from-binaries)
  - [System-installation from binaries](#system-installation-from-binaries)
  - [Installation from binaries using `venv`](#installation-from-binaries-using-venv)
  - [Installation from binaries using `pyenv`](#installation-from-binaries-using-pyenv)
  - [Installation from binaries using `uv`](#installation-from-binaries-using-uv)
  - [Installation from binaries using Conda](#installation-from-binaries-using-conda)
  - [Installation from binaries using Mamba](#installation-from-binaries-using-mamba)

<br>

## Installation dependencies

### Native dependencies

```sh
sudo apt update
sudo apt install -y \
  build-essential \
  gfortran \
  libopenmpi-dev \
  libhdf5-openmpi-dev \
  libocct-foundation-dev \
  libocct-modeling-algorithms-dev \
  libocct-modeling-data-dev \
  libocct-data-exchange-dev \
  libocct-draw-dev
```

### Graphics and visualization dependencies

```sh
sudo apt install -y \
  libglu1-mesa-dev \
  mesa-common-dev \
  libosmesa6-dev \
  xorg-dev
```

### Need more apt-get commands?

Find a package from a keyword:
```sh
apt-cache search <keyword>
```

Install a package:
```sh
sudo apt-get install <package>
```

Remove a package:
```sh
sudo apt-get remove <package>
```

<br>

## Installation from source

### System-installation from source

First review the [installation dependencies](#installation-dependencies) and clone the [Cassiopee GitHub repository](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Git/cloningCassiopee.md).

Then install the required packages and build Cassiopee:

```sh
sudo apt-get install -y \
  pip \
  scons \
  python3-dev \
  python3-distutils-extra \
  python3-numpy \
  python3-mpi4py \
  python3-tk

export CASSIOPEE=<path to git repo>
export MACHINE=ubuntu  # int32, set to ubuntu_i8 for int64
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
```

To configure your shell to use the system installation of Cassiopee:
```sh
export CASSIOPEE=<path to git repo>
export MACHINE=ubuntu  # int32, set to ubuntu_i8 for int64
source $CASSIOPEE/Dist/sh_Cassiopee_r8
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-system.yml)

<br>

### Installation from source using `venv`

First review the [installation dependencies](#installation-dependencies) and clone the [Cassiopee GitHub repository](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Git/cloningCassiopee.md).

Then create a Python virtual environment and build Cassiopee:

```sh
mkdir -p $HOME/.virtualenvs
python3 -m venv $HOME/.virtualenvs/cassiopee
source $HOME/.virtualenvs/cassiopee/bin/activate
pip install \
  "setuptools>=61" \
  "scons>=4.4.0" \
  "numpy>=2.0" \
  "mpi4py>=3.1.3" \
  "matplotlib>=3.5.3"

export CASSIOPEE=<path to git repo>
export MACHINE=ubuntu  # int32, set to ubuntu_i8 for int64
export CASSIOPEE_INSTALL_PREFIX="$VIRTUAL_ENV"
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
deactivate
```

To activate the Cassiopee `venv` environment for subsequent use:
```sh
source $HOME/.virtualenvs/cassiopee/bin/activate
kpython script.py  # run user script
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-venv.yml)

<br>

### Installation from source using `pyenv`

First review the [installation dependencies](#installation-dependencies) and clone the [Cassiopee GitHub repository](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Git/cloningCassiopee.md).

Then install the required packages, create a virtual environment to install a Python version with `pyenv`, and build Cassiopee:

```sh
sudo apt update
sudo apt install -y \
  tk-dev \
  libncurses-dev \
  libreadline-dev \
  libsqlite3-dev \
  liblzma-dev
sudo apt install pyenv  # Ubuntu 26.04
curl -fsSL https://pyenv.run | bash # Ubuntu 24.04

export PYENV_ROOT="$HOME/.pyenv"
[[ -d $PYENV_ROOT/bin ]] && export PATH="$PYENV_ROOT/bin:$PATH"
eval "$(pyenv init - bash)"

pyenv install 3.12.16
pyenv virtualenv 3.12.16 cassiopee-3.12.16
pyenv activate cassiopee-3.12.16
python -m pip install \
  "setuptools>=61" \
  "scons>=4.4.0" \
  "numpy>=2.0" \
  "mpi4py>=3.1.3" \
  "matplotlib>=3.5.3"

export CASSIOPEE=<path to git repo>
export MACHINE=ubuntu  # int32, set to ubuntu_i8 for int64
export CASSIOPEE_INSTALL_PREFIX="$(pyenv prefix)"
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
pyenv deactivate
```

To activate the Cassiopee `pyenv` environment for subsequent use:
```sh
export PYENV_ROOT="$HOME/.pyenv"
[[ -d $PYENV_ROOT/bin ]] && export PATH="$PYENV_ROOT/bin:$PATH"
eval "$(pyenv init - bash)"
pyenv activate cassiopee-3.12.16
kpython script.py  # run user script
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-pyenv.yml)

<br>

### Installation from source using `uv`

First review the [installation dependencies](#installation-dependencies) and clone the [Cassiopee GitHub repository](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Git/cloningCassiopee.md).

Then install `uv`:
```sh
curl -LsSf https://astral.sh/uv/install.sh | sh
source $HOME/.bashrc  # Reload your shell
```

Create a `uv` virtual environment and build Cassiopee:

```sh
# Install Python through uv
uv python install 3.12
# Create a virtual environment named cassiopee
uv venv --seed --python 3.12 $HOME/.virtualenvs/cassiopee
source $HOME/.virtualenvs/cassiopee/bin/activate
uv pip install \
  "setuptools>=61" \
  "scons>=4.4.0" \
  "numpy>=2.0" \
  "mpi4py>=3.1.3" \
  "matplotlib>=3.5.3"

export CASSIOPEE=<path to git repo>
export MACHINE=ubuntu  # int32, set to ubuntu_i8 for int64
export CASSIOPEE_INSTALL_PREFIX="$VIRTUAL_ENV"
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
deactivate
```

To activate the Cassiopee `uv` environment for subsequent use:
```sh
source $HOME/.virtualenvs/cassiopee/bin/activate
kpython script.py  # run user script
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-uv.yml)

<br>

### Installation from source using Conda

First review the [installation dependencies](#installation-dependencies) and clone the [Cassiopee GitHub repository](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Git/cloningCassiopee.md).

To create a Conda environment and build Cassiopee:

```sh
eval "$(conda shell.bash hook)"
conda create -y -n cassiopee -c conda-forge --strict-channel-priority \
  python=3.12 \
  "setuptools>=61" \
  "scons>=4.4.0" \
  "numpy>=2.0" \
  "matplotlib>=3.5.3" \
  "openmpi>=4,<5" \
  "mpi4py>=3.1.3" \
  "hdf5=*=mpi_openmpi_*" \
  "occt>=7.6.1,<=7.8"

conda activate cassiopee
export CASSIOPEE=<path to git repo>
export MACHINE=ubuntu_conda  # int32, set to ubuntu_conda_i8 for int64
export CASSIOPEE_INSTALL_PREFIX="$CONDA_PREFIX"
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
conda deactivate
```

To activate the Cassiopee Conda environment for subsequent use:
```sh
eval "$(conda shell.bash hook)"
conda activate cassiopee
kpython script.py  # run user script
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-conda.yml)

<br>

### Installation from source using Mamba

First review the [installation dependencies](#installation-dependencies) and clone the [Cassiopee GitHub repository](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Git/cloningCassiopee.md).

To create a Mamba environment and build Cassiopee:

```sh
eval "$(mamba shell hook --shell bash)"
mamba create -y -n cassiopee -c conda-forge --strict-channel-priority \
  python=3.12 \
  "setuptools>=61" \
  "scons>=4.4.0" \
  "numpy>=2.0" \
  "matplotlib>=3.5.3" \
  "openmpi>=4,<5" \
  "mpi4py>=3.1.3" \
  "hdf5=*=mpi_openmpi_*" \
  "occt>=7.6.1,<=7.8"

mamba activate cassiopee
export CASSIOPEE=<path to git repo>
export MACHINE=ubuntu_conda  # int32, set to ubuntu_conda_i8 for int64
export CASSIOPEE_INSTALL_PREFIX="$CONDA_PREFIX"
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
mamba deactivate
```

To activate the Cassiopee Mamba environment for subsequent use:
```sh
eval "$(mamba shell hook --shell bash)"
mamba activate cassiopee
kpython script.py  # run user script
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-mamba.yml)


<br>

---

<br>

## Installation from binaries

### System-installation from binaries

First review the [installation dependencies](#installation-dependencies).

Then install the required system packages and Cassiopee:

```sh
sudo apt-get install -y \
  scons \
  python3-pip \
  python3-dev \
  python3-distutils-extra \
  python3-numpy \
  python3-mpi4py \
  python3-tk

python3 -m pip install cassiopee  # int32, append -i8 for int64
```

<br>

### Installation from binaries using `venv`

First review the [installation dependencies](#installation-dependencies).

To create a Python virtual environment and install Cassiopee:

```sh
mkdir -p $HOME/.virtualenvs
python3 -m venv $HOME/.virtualenvs/cassiopee
source $HOME/.virtualenvs/cassiopee/bin/activate
python3 -m pip install cassiopee  # int32, append -i8 for int64
deactivate
```

To activate the Cassiopee `venv` environment for subsequent use:
```sh
source $HOME/.virtualenvs/cassiopee/bin/activate
kpython script.py  # run user script
```

<br>

### Installation from binaries using `pyenv`

First review the [installation dependencies](#installation-dependencies).

Then create a virtual environment to install a Python version with `pyenv`, and install Cassiopee:

```sh
sudo apt update
sudo apt install -y \
  tk-dev \
  libncurses-dev \
  libreadline-dev \
  libsqlite3-dev \
  liblzma-dev
sudo apt install pyenv  # Ubuntu 26.04
curl -fsSL https://pyenv.run | bash # Ubuntu 24.04

export PYENV_ROOT="$HOME/.pyenv"
[[ -d $PYENV_ROOT/bin ]] && export PATH="$PYENV_ROOT/bin:$PATH"
eval "$(pyenv init - bash)"

pyenv install 3.12.16
pyenv virtualenv 3.12.16 cassiopee-3.12.16
pyenv activate cassiopee-3.12.16
python3 -m pip install cassiopee  # int32, append -i8 for int64
pyenv deactivate
```

To activate the Cassiopee `pyenv` environment for subsequent use:
```sh
export PYENV_ROOT="$HOME/.pyenv"
[[ -d $PYENV_ROOT/bin ]] && export PATH="$PYENV_ROOT/bin:$PATH"
eval "$(pyenv init - bash)"
pyenv activate cassiopee-3.12.16
kpython script.py  # run user script
```

<br>

### Installation from binaries using `uv`

First review the [installation dependencies](#installation-dependencies).

Then install `uv`:
```sh
curl -LsSf https://astral.sh/uv/install.sh | sh
source $HOME/.bashrc  # Reload your shell
uv self update  # Update uv
```

To create a `uv` virtual environment and install Cassiopee:

```sh
# Install Python through uv
uv python install 3.12
# Create a virtual environment named cassiopee
uv venv --python 3.12 $HOME/.virtualenvs/cassiopee
source $HOME/.virtualenvs/cassiopee/bin/activate
uv pip install cassiopee  # int32, append -i8 for int64
deactivate
```

To activate the Cassiopee `uv` environment for subsequent use:
```sh
source $HOME/.virtualenvs/cassiopee/bin/activate
kpython script.py  # run user script
```

<br>

### Installation from binaries using Conda

Note: Cassiopee is not yet available on conda-forge. Prebuilt binaries are installed from PyPI using pip.

First review the [installation dependencies](#installation-dependencies).

To create a Conda environment and install Cassiopee:

```sh
eval "$(conda shell.bash hook)"
conda create -y -n cassiopee -c conda-forge --strict-channel-priority \
  python=3.12 \
  "setuptools>=61" \
  "scons>=4.4.0" \
  "numpy>=2.0" \
  "matplotlib>=3.5.3" \
  "openmpi>=4,<5" \
  "mpi4py>=3.1.3" \
  "hdf5=*=mpi_openmpi_*" \
  "occt>=7.6.1,<=7.8"

conda activate cassiopee
python3 -m pip install cassiopee  # int32, append -i8 for int64
conda deactivate
```

To activate the Cassiopee Conda environment for subsequent use:
```sh
eval "$(conda shell.bash hook)"
conda activate cassiopee
kpython script.py  # run user script
```

<br>

### Installation from binaries using Mamba

Note: Cassiopee is not yet available on conda-forge. Prebuilt binaries are installed from PyPI using pip.

First review the [installation dependencies](#installation-dependencies).

To create a Mamba environment and install Cassiopee:

```sh
eval "$(mamba shell hook --shell bash)"
mamba create -y -n cassiopee -c conda-forge --strict-channel-priority \
  python=3.12 \
  "setuptools>=61" \
  "scons>=4.4.0" \
  "numpy>=2.0" \
  "matplotlib>=3.5.3" \
  "openmpi>=4,<5" \
  "mpi4py>=3.1.3" \
  "hdf5=*=mpi_openmpi_*" \
  "occt>=7.6.1,<=7.8"

mamba activate cassiopee
python3 -m pip install cassiopee  # int32, append -i8 for int64
mamba deactivate
```

To activate the Cassiopee Mamba environment for subsequent use:
```sh
eval "$(mamba shell hook --shell bash)"
mamba activate cassiopee
kpython script.py  # run user script
```

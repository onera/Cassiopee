# Installation on linux (ubuntu)

Tested on ubuntu 24.04.

## Contents

- [Installation dependencies](#installation-dependencies)

- [Installation from source](#installation-from-source)
  - [System-installation from source](#system-installation-from-source)
  - [Installation from source using `venv`](#installation-from-source-using-venv)
  - [Installation from source using `pyenv`](#installation-from-source-using-pyenv)
  - [Installation from source using `conda`](#installation-from-source-using-conda)
  - [Installation from source using `mamba`](#installation-from-source-using-mamba)

- [Installation from binaries](#installation-from-binaries)
  - [System-installation from binaries](#system-installation-from-binaries)
  - [Installation from binaries using `venv`](#installation-from-binaries-using-venv)
  - [Installation from binaries using `pyenv`](#installation-from-binaries-using-pyenv)
  - [Installation from binaries using `conda`](#installation-from-binaries-using-conda)
  - [Installation from binaries using `mamba`](#installation-from-binaries-using-mamba)

<br>

## Install dependencies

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

Find package from keyword:
```sh
apt-cache search <keyword>
```

Install package:
```sh
sudo apt-get install <package>
```

Remove package:
```sh
sudo apt-get remove <package>
```

<br>

## Installation from source

### System-installation from source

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
export MACHINE=ubuntu
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
```

Using Cassiopee
```sh
export CASSIOPEE=<path to git repo>
export MACHINE=ubuntu
source $CASSIOPEE/Dist/sh_Cassiopee_r8
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-system.yml)

<br>

### Installation from source using `venv`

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
export MACHINE=ubuntu
export CASSIOPEE_INSTALL_PREFIX=$VIRTUAL_ENV
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
deactivate
```

Using the Cassiopee `venv` environment
```sh
source $HOME/.virtualenvs/cassiopee/bin/activate
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-venv.yml)

<br>

### Installation from source using `pyenv`

```sh
sudo apt update
sudo apt install -y \
  tk-dev \
  libncursesw5-dev \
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
export MACHINE=ubuntu
export CASSIOPEE_INSTALL_PREFIX="$(pyenv prefix)"
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
pyenv deactivate
```

Using the Cassiopee `pyenv` environment
```sh
export PYENV_ROOT="$HOME/.pyenv"
[[ -d $PYENV_ROOT/bin ]] && export PATH="$PYENV_ROOT/bin:$PATH"
eval "$(pyenv init - bash)"
pyenv activate cassiopee-3.12.16
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-pyenv.yml)

<br>

### Installation from source using `conda`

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
export MACHINE=ubuntu_conda
export CASSIOPEE_INSTALL_PREFIX=$CONDA_PREFIX
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
conda deactivate
```

Using the Cassiopee `conda` environment
```sh
eval "$(conda shell.bash hook)"
conda activate cassiopee
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-conda.yml)

<br>

### Installation from source using `mamba`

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
export MACHINE=ubuntu_conda
export CASSIOPEE_INSTALL_PREFIX=$CONDA_PREFIX
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
mamba deactivate
```

Using the Cassiopee `mamba` environment
```sh
eval "$(mamba shell hook --shell bash)"
mamba activate cassiopee
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-ubuntu-mamba.yml)


<br>

---

<br>

## Installation from binaries

### System-installation from binaries

```sh
sudo apt-get install -y \
  pip \
  scons \
  python3-dev \
  python3-distutils-extra \
  python3-numpy \
  python3-mpi4py \
  python3-tk

python3 -m pip install cassiopee  # int32, append -i8 for int64
```

<br>

### Installation from binaries using `venv`

```sh
mkdir -p $HOME/.virtualenvs
python3 -m venv $HOME/.virtualenvs/cassiopee
source $HOME/.virtualenvs/cassiopee/bin/activate
python3 -m pip install cassiopee  # int32, append -i8 for int64
deactivate
```

Using the Cassiopee `venv` environment
```sh
source $HOME/.virtualenvs/cassiopee/bin/activate
```

<br>

### Installation from binaries using `pyenv`

```sh
sudo apt update
sudo apt install -y \
  tk-dev \
  libncursesw5-dev \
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

Using the Cassiopee `pyenv` environment
```sh
export PYENV_ROOT="$HOME/.pyenv"
[[ -d $PYENV_ROOT/bin ]] && export PATH="$PYENV_ROOT/bin:$PATH"
eval "$(pyenv init - bash)"
pyenv activate cassiopee-3.12.16
```

<br>

### Installation from binaries using `conda`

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

Using the Cassiopee `conda` environment
```sh
eval "$(conda shell.bash hook)"
conda activate cassiopee
```

<br>

### Installation from binaries using `mamba`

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

Using the Cassiopee `mamba` environment
```sh
eval "$(mamba shell hook --shell bash)"
mamba activate cassiopee
```

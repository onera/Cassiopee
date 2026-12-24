# Installation on Windows using MSYS2

## Install MSYS2
Download and install [MSYS2](https://www.msys2.org).

## Install dependencies
In an MSYS2 UCRT64 terminal, first install the required build dependencies and Git
```sh
pacman -S --noconfirm --needed \
  ucrt64/mingw-w64-ucrt-x86_64-gcc \
  ucrt64/mingw-w64-ucrt-x86_64-gcc-fortran \
  ucrt64/mingw-w64-ucrt-x86_64-scons \
  ucrt64/mingw-w64-ucrt-x86_64-python \
  ucrt64/mingw-w64-ucrt-x86_64-python-pip \
  ucrt64/mingw-w64-ucrt-x86_64-python-pip-tools \
  ucrt64/mingw-w64-ucrt-x86_64-python-numpy \
  ucrt64/mingw-w64-ucrt-x86_64-python-matplotlib \
  ucrt64/mingw-w64-ucrt-x86_64-hdf5 \
  ucrt64/mingw-w64-ucrt-x86_64-opencascade \
  msys/git
```

and clone the [Cassiopee GitHub repository](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Git/cloningCassiopee.md).

Then, install the Microsoft MPI redistributable
```sh
cd Cassiopee
script=$(cygpath -aw tools/setup-msmpi.ps1)
powershell.exe -NoProfile -ExecutionPolicy Bypass -File "$script"
```

and the corresponding MPI packages for MSYS2:
```sh
pacman -S --noconfirm --needed \
  ucrt64/mingw-w64-ucrt-x86_64-msmpi \
  ucrt64/mingw-w64-ucrt-x86_64-python-mpi4py
```

## Install Cassiopee
```sh
export CASSIOPEE="$(cygpath -u "$PWD")"
export MACHINE=msys2  # int32, set to msys2_i8 for int64
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-msys2.yml)

<br>

## Need more pacman commands?

Update system:
```sh
pacman -Syu
```

Find a package matching a keyword:
```sh
pacman -Ss <keyword>
```

Install a package:
```sh
pacman -S <package>
```

List installed packages:
```sh
pacman -Q
```

Remove a package:
```sh
pacman -Rs <package>
```

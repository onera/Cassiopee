# Installation on Windows (using msys2)

## Install msys2
Download and install msys2 (https://www.msys2.org).

## Install dependencies
In an msys2 mingw64 terminal:
```sh
pacman -S --noconfirm --needed \
  ucrt64/mingw-w64-ucrt-x86_64-gcc \
  ucrt64/mingw-w64-ucrt-x86_64-gcc-fortran \
  ucrt64/mingw-w64-ucrt-x86_64-python \
  ucrt64/mingw-w64-ucrt-x86_64-python-numpy \
  ucrt64/mingw-w64-ucrt-x86_64-scons \
  ucrt64/mingw-w64-ucrt-x86_64-python-pip \
  ucrt64/mingw-w64-ucrt-x86_64-python-pip-tools \
  ucrt64/mingw-w64-ucrt-x86_64-hdf5 \
  ucrt64/mingw-w64-ucrt-x86_64-opencascade
```

For parallel:
First install Microsoft mpi redistribution. Then:
```sh
pacman -S --noconfirm --needed \
  ucrt64/mingw-w64-ucrt-x86_64-msmpi \
  ucrt64/mingw-w64-ucrt-x86_64-python-mpi4py
```

<!-- For optional tigl:
```sh
pacman -S mingw64/mingw-w64-x86_64-libxml2
pacman -S mingw-w64-x86_64-python-libxstl
pacman -S mingw64/mingw-w64-x86_64-boost
pacman -S mingw64/mingw-w64-x86_64-sympy
``` -->

and export system paths (if not already done):
```sh
export PATH=/mingw64/bin:$PATH
export LD_LIBRARY_PATH=/mingw64/lib:$LD_LIBRARY_PATH
```

## Install Cassiopee
```sh
export CASSIOPEE=<path to git repo>
export MACHINE=msys2
source $CASSIOPEE/Cassiopee/Envs/sh_Cassiopee_r8
cd $CASSIOPEE && ./install
```

See also: [GitHub Actions workflow that tests this install](/.github/workflows/test-install-msys2.yml)

## Need more pacman commands?

Update system:
```sh
pacman -Syu
```

Find package matching keyword:
```sh
pacman -Ss <keyword>
```

Install package:
```sh
pacman -S <package>
```

List installed packages:
```sh
pacman -Q
```

Remove package:
```sh
pacman -Rs <package>
```

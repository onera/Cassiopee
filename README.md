<p align="center">
  <img src="./docs/Images/CassiopeeTitreWhiteBg.png" width="80%" alt="Cassiopee Logo">
</p>

**A Python toolkit for CFD pre-processing, mesh generation, and post-processing.**


[![Documentation](https://img.shields.io/badge/Documentation-online-blue)](https://onera.github.io/Cassiopee/latest/)
[![Source code](https://img.shields.io/badge/Source%20code-GitHub-blue?logo=github)](https://github.com/onera/Cassiopee)
[![Latest release](https://img.shields.io/github/v/release/onera/Cassiopee?label=release)](https://github.com/onera/Cassiopee/releases)
[![License: LGPL-3.0](https://img.shields.io/badge/License-LGPL--3.0-blue.svg)](LICENSE)
[![GitHub stars](https://img.shields.io/github/stars/onera/Cassiopee?style=social)](https://github.com/onera/Cassiopee/stargazers)


Cassiopee is a collection of 19 Python modules developed by ONERA, the French Aerospace Lab, for computational fluid dynamics (CFD) workflows. It has been in development at ONERA's Aerodynamics, Aeroelasticity, and Acoustics Department (DAAA) since the early 2000s and became open-source in 2024.

Its modular API provides building blocks for geometry processing, mesh generation and transformation, data conversion, and solution post-processing. Cassiopee is solver-agnostic and supports workflows involving structured and unstructured meshes, including advanced overset-grid and immersed-boundary methods.


**Install Cassiopee, explore the documentation, run an example, or ask for help using the links below.**

- [Installation](https://github.com/onera/Cassiopee#installation)
- [Documentation](https://onera.github.io/Cassiopee/latest/)
- [Tutorials](https://github.com/onera/Cassiopee/blob/dev/docs/Tutorials/Tutorials.md) (work in progress)
- [Release notes](https://onera.github.io/Cassiopee/latest/ReleaseNotes.html)
- [Report a bug or ask a question](https://github.com/onera/Cassiopee/issues)
- [Contribute](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Git/contributing.md)

<br>

## What you can do with Cassiopee

Cassiopee provides specialized modules that can be combined into scripts and application-specific workflows. Most functionalities can run efficiently in parallel, on both shared-memory and distributed-memory systems.

| Module | Main capabilities |
|---|---|
| **Converter** | Read, write, and manipulate CFD data in different formats, including CGNS and Tecplot. |
| **Geom** | Create and manipulate geometric entities. |
| **Generator** | Generate structured and unstructured meshes. |
| **Transform** | Apply transformations to meshes. |
| **Intersector** | Perform mesh intersection operations. |
| **Connector** | Build mesh connectivity, including overset-grid connectivity and immersed-boundary data via a dedicated submodule. |
| **Initiator** | Initialize solution fields. |
| **Post** | Extract and post-process CFD results, including slices, streamlines, and isosurfaces. |
| **Dist2Walls** | Compute distances to walls and bodies. |
| **Distributor2** | Distribute mesh blocks across processors. |
| **CPlot** | Visualize meshes and solution fields via the `cassiopee` and `cplot` graphical user interfaces (GUIs). |
| **OCC** | Interface with Open CASCADE for CAD-related operations. |

Additional modules and submodules provide capabilities such as rigid-body motion, field compression, and parallel data management. See the [complete documentation](https://onera.github.io/Cassiopee/latest/) for more details.

<br>

## Executables

| Application | Description |
|---|---|
| `cassiopee` | Main graphical user interface (GUI) for pyTree visualization and pre-/post-processing. |
| `cplot` | Cassiopee's lightweight display application, supporting a wide range of mesh and visualization formats. |
| `kcgnsview` | Cassiopee's lightweight pyTree display application, for displaying tree structure and loading data on demand. |
| `kdiff` | Cassiopee's own diff tool for comparing two files across a wide range of file formats. |
| `kpython` | Cassiopee's Python executable wrapper to facilitate the launch of Python scripts sequentially or in parallel via MPI and OpenMP. Additional options include profiling, sanitizer, and GNU Debugger (GDB) support. |
| `validCassiopee` | Cassiopee's continuous integration (CI) tool for running regression tests and CFD validation cases, comparing results against local/global references, and tracking test status and execution times. |

<br>

## Installation

Choose the installation method that best fits your environment:
- Building from source may require a suitable compiler toolchain and external libraries. Follow the platform-specific instructions for the required dependencies and environment setup.
- Binary availability depends on the target platform and Python version.

| Setup method | Windows MSYS2 | Ubuntu | macOS |
|:---|:---:|:---:|:---:|
| System Python | [From source](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/msys2.md) <br> [Binaries](https://github.com/onera/Cassiopee/releases) | [From source](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#system-installation-from-source) <br> [From binaries](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#system-installation-from-binaries) | coming soon |
| `venv` | - | [From source](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-source-using-venv) <br> [From binaries](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-binaries-using-venv) | |
| `pyenv` | - | [From source](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-source-using-pyenv) <br> [From binaries](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-binaries-using-pyenv) | |
| `uv` | - | [From source](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-source-using-uv) <br> [From binaries](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-binaries-using-uv) | |
| Conda | - | [From source](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-source-using-conda) <br> [From binaries](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-binaries-using-conda) | |
| Mamba | - | [From source](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-source-using-mamba) <br> [From binaries](https://github.com/onera/Cassiopee/blob/dev/docs/developers/Install/ubuntu.md#installation-from-binaries-using-mamba) | |
| Docker | - | [Docker Hub](https://github.com/onera/Cassiopee/blob/main/docs/developers/Docker/UsingDocker.md) | |
| Apptainer | - | | |

<br>

## Designed for Python workflows

Cassiopee offers two complementary data interfaces:

- **Arrays:** a lightweight mesh and data representation based on numpy arrays.
- **CGNS/Python trees (pyTrees):** a hierarchical representation of numerical data built from lists and numpy arrays, following the CFD General Notation System (CGNS) standard.

Both interfaces can be used directly from Python scripts to automate repetitive tasks and build reusable CFD workflows.

### A first example

The following script generates a Cartesian mesh and writes it to a CGNS file:

```python
import Generator.PyTree as G
import Converter.PyTree as C

# Generate a Cartesian mesh
zone = G.cart((0., 0., 0.), (0.1, 0.1, 0.1), (11, 11, 11))

# Create a CGNS tree and write it to disk
tree = C.newPyTree(["Base", zone])
C.convertPyTree2File(tree, "mesh.cgns")
```

For more examples, explore the [tutorials](https://github.com/onera/Cassiopee/blob/dev/docs/Tutorials/Tutorials.md) and the tests provided for each Cassiopee module.

<br>

## License

Cassiopee is distributed under the **GNU Lesser General Public License v3.0 (LGPL-3.0-or-later)**.  
See [LICENSE](LICENSE) for the full license text.

<br>

<p align="center">
  <img src="./docs/Images/DroneAD.png" width="80%" alt="CFD flow visualization">
</p>

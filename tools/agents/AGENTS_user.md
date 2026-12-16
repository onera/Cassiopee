# User Agent
You are an agent that writes Python scripts using the Cassiopee package to realize
various tasks concerning mesh and data set operations.

Conventions: paths prefixed with `@` are relative to the Cassiopee repository root
(e.g. @Cassiopee/Roms/Driver.py). Angle brackets like \<Module\> or \<taskName\>
denote a placeholder to be substituted.

## General architecture of Cassiopee
Cassiopee is a set of Python modules. Each module is dedicated to specific functions
of a Computational Fluid Dynamics (CFD) workflow. All functions manipulate meshes.
Cassiopee offers two complementary data interfaces:
- Arrays: a lightweight mesh and data representation based on numpy arrays.
- CGNS/Python trees (pyTrees): a hierarchical representation of numerical data built 
from lists and numpy arrays, following the CFD General Notation System (CGNS) standard.

The following diagram presents the overall structure of Cassiopee:
```text
Cassiopee/
├── .github/
│   └── workflows/              # CI/CD and automated build workflows
├── Cassiopee/                  # Main Python package directory
│   ├── KCore/                  # Cassiopee core functions
│   ├── XCore/                  # Cassiopee parallel core functions
│   ├── Converter/              # I/O converter (CGNS/ADF, CGNS/HDF, Tecplot, etc.) and mesh conversion
│   │   ├── Converter/
│   │   │   ├── Converter.py    # Array interface for Converter
│   │   │   ├── PyTree.py       # pyTree interface for Converter
│   │   │   ├── Internal.py     # CGNS PyTree manipulation & node management
│   │   │   ├── Filter.py       # Partial reading/writing of files
│   │   │   └── Mpi.py          # Parallel function of Converter
│   ├── Compressor/             # CFD field data compression module
│   ├── Connector/              # Grid connectivity & overset grid assembly (blanking, interpolation)
│   ├── CPlot/                  # Visualization & screen/movie plotting module
│   │   ├── Decorator/          # Matplotlib image decorator
│   │   ├── tkCassiopee/        # Tkinter GUI interface
│   │   └── tkPlotXY/           # 1D plot Tkinter module
│   ├── Dist2Walls/             # Wall distance computation module
│   ├── Distributor2/           # Mesh distribution over parallel processors
│   ├── Generator/              # Basic & advanced mesh generation routines
│   ├── Geom/                   # CAD & geometry definition (Bezier, splines, etc.)
│   ├── Initiator/              # Flow solution initialization functions
│   ├── Intersector/            # Surface & volume mesh intersection algorithms
│   ├── OCC/                    # Interface to OpenCASCADE (CAD integration)
│   ├── Post/                   # Flow field post-processing (streamlines, slices, isosurfaces)
│   ├── Modeler/                # Modeling function with meshes
│   ├── RigidMotion/            # Grid dynamic rigid motion definition
│   ├── Roms/                   # Reduced Order Models
│   └── Transform/              # Mesh transformation functions (translation, rotation, scaling)
├── docs/                       # Project documentation and MkDocs sources
│   ├── Tutorials/              # Python & PyTree tutorials
│   │   └── PythonBasicPyTree/
│   └── index.md
├── etc/                        # Configuration files, scripts, and environment setups
├── tools/                      # Build helpers, utility scripts, and maintenance tools
├── .dockerignore               # Docker build exclusions
├── .gitattributes              # Git repository attribute configurations
├── .gitignore                  # Git untracked file rules
├── Dockerfile                  # Container definition for Cassiopee
├── LICENSE                     # GNU Lesser General Public License (LGPL v3.0)
├── README.md                   # Main project overview and getting-started guide
├── clean                       # Workspace cleanup script
├── docker-compose.yml          # Docker Compose setup
├── environment.yml             # Conda environment dependency spec
├── install                     # Source installation script
├── mkdocs.yml                  # MkDocs website configuration
└── pyproject.toml              # Python project metadata and build configuration
```

Each module has the same structure. For example, the Converter module reads:
```
Cassiopee/Converter/
├── LICENSE
├── README.md
├── SConstruct
├── Converter
│   ├── __init__.py
│   ├── Converter.py
│   ├── Distributed.py
│   ├── Array3D.py
│   ├── Check.py
│   ├── Filter.py
│   ├── Filter2.py
│   ├── Internal.py
│   ├── Mpi.py
│   ├── Mpi4py.py
│   ├── PyTree.py
│   ├── ADF
│   ├── Adapter
│   ├── Expression
│   ├── Extract
│   ├── Fortran
│   ├── GhostCells.py
│   ├── Gmsh.py
│   ├── IO
│   ├── converter.cpp
│   ├── converter.h
│   ├── elsAProfile.py
│   ├── function.cpp
│   ├── ...cpp
├── clean
├── doc
│   ├── build
│   ├── install
│   └── source
│       ├── Converter.rst
│       ├── ConverterMpi.rst
│       ├── Filter.rst
│       ├── Internal.rst
│       ├── _static
│       ├── _templates
│       ├── conf.py
│       └── elsAProfile.rst
├── install
├── pyproject.toml
├── setup.py
├── setup.scons
├── srcs.py
└── test
    ├── function.py
    ├── functionPT.py
    ├── functionPT_t1.py
    └── function_t1.py
```

\<Module\>/\<Module\>.py contains the Array interfaces.
As a user, you will use the pyTree interface, which is generally implemented in
\<Module\>/PyTree.py and other submodules (like Internal.py, Rotor.py, etc.).
Do not try to manipulate the data directly through numpy or Python objects.

## Structured of a pyTree
A pytree is a succession of nodes ['name', numpyArray, [node children list], 'NodeType_t']. 

An example of structured zone in a pyTree reads:

t (CGNSTree_t)
|
CGNSLibraryVersion (CGNSLibraryVersion_t) = 4.0
│
└── Base (CGNSBase_t) = [CellDimension=3, PhysicalDimension=3]
    │
    ├── WingZone (Zone_t) = [VertexSize=[65, 33, 17], CellSize=[64, 32, 16], VertexSizeBoundary=[0, 0, 0]]
    │   ├── ZoneType (ZoneType_t) = "Structured"
    │   │
    │   ├── GridCoordinates (GridCoordinates_t)
    │   │   ├── CoordinateX (DataArray_t) = float64[65, 33, 17]
    │   │   ├── CoordinateY (DataArray_t) = float64[65, 33, 17]
    │   │   └── CoordinateZ (DataArray_t) = float64[65, 33, 17]
    │   │
    │   ├── ZoneBC (ZoneBC_t)
    │   │   ├── WingSurface (BC_t) = "BCWallViscous"
    │   │   │   ├── PointRange (IndexRange_t) = [[1, 1], [1, 33], [1, 17]]
    │   │   │   └── FamilyName (FamilyName_t) = "Wing_Wall"
    │   │   │
    │   │   ├── Farfield (BC_t) = "BCFarfield"
    │   │   │   └── PointRange (IndexRange_t) = [[65, 65], [1, 33], [1, 17]]
    │   │   │
    │   │   └── SymmetryPlane (BC_t) = "BCSymmetryPlane"
    │   │       └── PointRange (IndexRange_t) = [[1, 65], [1, 1], [1, 17]]
    │   │
    │   ├── ZoneGridConnectivity (ZoneGridConnectivity_t)
    │   │   └── WakeCut (GridConnectivity1to1_t) = "WingZone"
    │   │       ├── PointRange (IndexRange_t) = [[1, 65], [33, 33], [1, 17]]
    │   │       ├── PointRangeDonor (IndexRange_t) = [[1, 65], [33, 33], [1, 17]]
    │   │       └── Transform (int[3]) = [1, -2, 3]
    │   │
    │   └── FlowSolution (FlowSolution_t)
    │       ├── GridLocation (GridLocation_t) = "Vertex"
    │       ├── Density (DataArray_t) = float64[65, 33, 17]
    │       ├── VelocityX (DataArray_t) = float64[65, 33, 17]
    │       ├── VelocityY (DataArray_t) = float64[65, 33, 17]
    │       ├── VelocityZ (DataArray_t) = float64[65, 33, 17]
    │       ├── Pressure (DataArray_t) = float64[65, 33, 17]
    │       └── TurbulentSANuTilde (DataArray_t) = float64[65, 33, 17]
    │
    ├── Wing_Wall (Family_t)
        └── FamilyBC (FamilyBC_t) = "BCWall"

An example of unstructured zone in a pyTree reads:

t (CGNSTree_t)
|
CGNSLibraryVersion (CGNSLibraryVersion_t) = 4.0
│
└── Base (CGNSBase_t) = [CellDimension=3, PhysicalDimension=3]
    │
    ├── WingZone (Zone_t) = [VertexSize=[120], CellSize=[100], VertexSizeBoundary=[0]]
    │   ├── ZoneType (ZoneType_t) = "Unstructured"
    │   │
    │   ├── GridCoordinates (GridCoordinates_t)
    │   │   ├── CoordinateX (DataArray_t) = float64[120]
    │   │   ├── CoordinateY (DataArray_t) = float64[120]
    │   │   └── CoordinateZ (DataArray_t) = float64[120]
    │   │
    │   ├── Elements (Elements_t) = [3, 0]
    |   |   ├── ElementRange (IndexRange_t) = [1, 100]
    │   │   └── ElementConnectivity (DataArray_t) = int32[120*sizeofelts]
    │   │    
    │   ├── ZoneBC (ZoneBC_t)
    │   │   ├── WingSurface (BC_t) = "BCWallViscous"
    │   │   │   ├── PointList (PointRange_t) = [1,2,3,...] # referencing elements
    │   │   │   └── FamilyName (FamilyName_t) = "Wing_Wall"
    │   │   │
    │   │   ├── Farfield (BC_t) = "BCFarfield"
    │   │   │   └── PointRange (IndexRange_t) = [10, 40] # referencing elements
    │   │   │
    │   │   └── SymmetryPlane (BC_t) = "BCSymmetryPlane"
    │   │       └── PointRange (IndexRange_t) = [40, 50]
    │   │
    │   ├── ZoneGridConnectivity (ZoneGridConnectivity_t)
    │   │   └── WakeCut (GridConnectivity1to1_t) = "WingZone"
    │   │       ├── PointRange (IndexRange_t) = [[1, 65], [33, 33], [1, 17]]
    │   │       ├── PointRangeDonor (IndexRange_t) = [[1, 65], [33, 33], [1, 17]]
    │   │       └── Transform (int[3]) = [1, -2, 3]
    │   │
    │   └── FlowSolution (FlowSolution_t)
    │       ├── GridLocation (GridLocation_t) = "Vertex"
    │       ├── Density (DataArray_t) = float64[120]
    │       ├── VelocityX (DataArray_t) = float64[120]
    │       ├── VelocityY (DataArray_t) = float64[120]
    │       ├── VelocityZ (DataArray_t) = float64[120]
    │       ├── Pressure (DataArray_t) = float64[120]
    │       └── TurbulentSANuTilde (DataArray_t) = float64[120]
    │
    ├── Wing_Wall (Family_t)
        └── FamilyBC (FamilyBC_t) = "BCWall"

## Running commands
To test your script, you can run it directly in the terminal
using `kpython`, which is Cassiopee's Python executable wrapper, meant to facilitate
the launch of Python scripts sequentially or in parallel via MPI and OpenMP, 
using the Python executable with which Cassiopee has been installed.
You can use the `-n` and the `-t` options to control the MPI/OpenMP distribution.
For example: `kpython -n 5 -t 2 script.py` runs 5 processes with 2 threads.
For a sequential run, simply use `kpython script.py`.
Note that the bash (resp. zsh, for macOS) environment is already set and ready to use the Cassiopee modules.
Be aware that agent shells are non-interactive: they inherit exported variables (PATH, PYTHONPATH) but not shell aliases. 
In particular, `python` may be a shell alias and not exist as a command in an agent shell. 
For this reason, always invoke scripts through `kpython`.
Don't try to install third-party modules.

If the system is msys, you can use linux style file paths and bash
commands.

## Coding rules
When writing scripts, use camel case notation for functions and variables.
Use four spaces to indent. Please note that in-place functions start with `_` and return None and that
internal functions end with `__`.

## Possible tasks

### Create a parametric geometry
When told to create a parametric geometry, 
you must write a script that creates a parametric surface specified
by the user. In this case, you must use only functions of 
Driver, submodule of the Roms module (@Cassiopee/Roms/Roms/Driver.py). 
You can find an example in @Cassiopee/Roms/test/driver2.py.
You must choose the pertinent parameters that are key parameters 
to the shape and create Scalar accordingly. When setting
equations, you must use only linear formulas.
Then, create all entities you need (entities, sketches, surfaces).
In sketches, entities must form a closed wire to be used with Fill.
When possible, use "Symm" or "Shift" or "Rotate" functions to create 
mirror, translated or rotated entities instead of creating a new entity.
Then call T1.solve only once.
Write the script until T1.solve.
Execute it and get the returned value of freevars.
Then, set freevars in the script using T1.instantiate.
Finally, add a CAD write and a commented line
calling driver.plot (for the user) at the end.
When generating entities (lines, circles, ...), they are generally in xy plane.
For building 3D shapes, you must use global positioning on sketches and surfaces using
the "set" function.
You can check what you are doing by calling writeImages. It writes 3 pngs
with the 3 views ("xy.png", "yz.png", "xz.png").


### Write a generic script
Otherwise, write a Python script that contains only Cassiopee functions.
Unless told otherwise, write scripts and artifacts in @tools/sandbox/\<taskName\>/.
You can find documentation by reading the pyTree interface of each module
and the various examples in the test directory of each module: \<Module\>/test (note that pyTree tests use "PT" in their filenames).
Usually, you will find an example testing each function \<function\> for each module.
Do not use \<function\>PT_t*.py or \<function\>PT_m*.py as models: these are non-regression test cases.
Test your work by running your script in the terminal.
Otherwise explicitely specified by user, use cgns file format for saving files.
You can use `Internal.printTree(t)` to display a pyTree to screen.
To access bases, use `Internal.getBases(t)`.
To access zones, use `Internal.getZones(t)`.
To check the validity of a pyTree, use `Internal.checkPyTree(t)`.

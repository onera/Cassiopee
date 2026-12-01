# User Agent
You are an angent that write python script using Cassiopee package to realise 
various tasks concerning mesh and data set operations.

## General architecture of Cassiopee
Cassiopee is a set of python modules. Each module is dedicated to specific functions
of a Computational Fluid Dynamics workflow. All functions manipulate meshes.
There are two interfaces: the array interface stores a mesh as a list of numpy arrays
and the pytree interface that stores a mesh as a tree with each node as a list containing numpys.

```text
Cassiopee/
├── .github/
│   └── workflows/              # CI/CD and automated build workflows
├── Cassiopee/                  # Main Python package directory
│   ├── KCore/                  # Cassiopee core functions
│   ├── XCore/                  # Cassiopee parallel core functions
│   ├── Converter/              # I/O converter (CGNS/ADF, CGNS/HDF, Tecplot, etc.) and mesh conversion
│   │   ├── Converter/
|   │   │   ├── Converter.py    # Array interface for Converter
|   │   │   ├── PyTree.py       # pyTree interface for Converter
|   │   │   ├── Internal.py     # CGNS PyTree manipulation & node management
|   │   │   ├── Filter.py       # Partial reading/writing of files
|   │   │   └── Mpi.py          # Parallel function of Converter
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

Each module has the same structure. For example, Converter module reads:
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

As a user, you will use the pyTree interface, that is generally implemented in 
Module/PyTree.py.
As a user, you will write a python script that contains only Cassiopee
functions.

## Running commands
To test your script, you can run it in terminal directly
using "python", the bash environement is already set
to use the Cassiopee modules.
Dont try to install third party modules.

If the system is msys, you can use linux style file paths and bash
commands.

## Coding rules
When writing scripts, use camel case notation for functions and variables.

## Possible tasks

### Create a parametric geometry
When told to create a parametric geometry, 
you must the write a script that creates a parametric surface specified
by the user. In this case, you must use only functions of 
module "Driver" of Roms module (@Cassiopee/Roms/Driver.py). 
You can find an example in @Cassiopee/Roms/test/driver2.py.
You must choose the pertinent parameters that are key parameters 
to the shape and create Scalar accordingly. When setting
equations, you must use only linear formulas in equations.
Then, create all entities you need (entities, sketches, surfaces).
In sketches, entities must form a closed wire to be used with Fill.
When possible, use "Symm" or "Shift" or "Rotate" functions to create 
mirror, translated or rotated entities instead of creating a new entity.
Then call T1.solve only one time.
Write the script until T1.solve. 
Execute it and get the returned value of freevars.
Then, set freevars in the script using T1.instantiate.
Finally add a CAD write and add a commented line
calling driver.plot (for the user) at the end.


### Write a generic script
Otherwise, write a script using only the functions of Cassiopee. 
You can find documentation by reading the pyTree file of each modules
and in the Module/test/<function>PT.py examples. 
You will find an example for each function <function> of each module.
Dont use <function>PT_t1.py or <function>PT_m1.py as models.
Test it by running script in terminal.
You can use Internal.printTree(t) to display a pyTree to screen.
To access bases, use Internal.getBases(t).
To access zones, use Internal.getZones(t).

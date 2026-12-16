# - writePyTreeFromFilter (pyTree) -
import Generator.PyTree as G
import Converter.PyTree as C
import Converter.Filter as Filter
import Converter.Internal as Internal

# Test case
a = G.cart((0,0,0),(1,1,1),(10,10,10))
t = C.newPyTree(['Base', a])

# Filter
DataSpaceMMRY = [[0,0,0], [1,1,1], [10,10,10], [1,1,1]]
DataSpaceFILE = [[0,0,0], [1,1,1], [10,10,10], [1,1,1]]
DataSpaceGLOB = [[10,10,10]]
fr = {}
fr['/Base/cart/GridCoordinates/CoordinateX'] = DataSpaceMMRY+DataSpaceFILE+DataSpaceGLOB

# Skeleton formation for the filter
ts = Internal.copyRef(t)
for path in fr:
    node = Internal.getNodeFromPath(ts, path)
    node[1] = None

# Skeleton writing on proc 0
C.convertPyTree2File(ts, 'out.hdf')

# Sizing of filter arrays on proc 0 (skelData=None)
Filter.writePyTreeFromFilter(t, 'out.hdf', fr, skelData=None)

# Writing of the effective partial data (skelData=[])
Filter.writePyTreeFromFilter(t, 'out.hdf', fr, skelData=[])

# If parallel HDF, we are not required to dimension the arrays.

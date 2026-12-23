# - getGridSkewnessMap (pyTree) -
import Converter.Internal as Internal
import Generator.PyTree as G
import Converter.Internal as Internal
import Converter.PyTree as C
import Geom.PyTree as D
import KCore.test as test

import numpy

# check 90-degree skew grids

# 1D unstructured bar
a = D.line((0,0,0), (1,0,0), 3)
a = C.convertArray2Tetra(a)
x = numpy.array([0,0,1], dtype=numpy.float64)
y = numpy.array([1,0,0], dtype=numpy.float64)
Internal.getNodeFromName2(a, 'CoordinateX')[1] = x
Internal.getNodeFromName2(a, 'CoordinateY')[1] = y
t = G.getGridSkewnessMap(a)
Internal._renameNode(t, 'gridSkewness', 'regularityAngle') # backward compatibility with test case references
test.testT(t, 1)

# 2D unstructured tri
a = G.cartTetra((0.,0.,0.), (0.1,0.1,1), (2,2,1))
x = numpy.array([0,1,-1,0], dtype=numpy.float64)
y = numpy.array([0,-0.5,-0.5,1], dtype=numpy.float64)
Internal.getNodeFromName2(a, 'CoordinateX')[1] = x
Internal.getNodeFromName2(a, 'CoordinateY')[1] = y
t = G.getGridSkewnessMap(a)
Internal._renameNode(t, 'gridSkewness', 'regularityAngle') # backward compatibility with test case references
test.testT(t, 2)

# 2D unstructured quad
a = G.cartHexa((0.,0.,0.), (0.1,0.1,1), (3,2,1))
x = numpy.array([0,1,2,0,1,2], dtype=numpy.float64)
y = numpy.array([-1,0,-1,0,1,0], dtype=numpy.float64)
Internal.getNodeFromName2(a, 'CoordinateX')[1] = x
Internal.getNodeFromName2(a, 'CoordinateY')[1] = y
a = C.initVars(a,'Density',1.); a = C.initVars(a,'centers:cellN',1.)
t = G.getGridSkewnessMap(a)
Internal._renameNode(t, 'gridSkewness', 'regularityAngle') # backward compatibility with test case references
test.testT(t, 3)

# 3D unstructured hexa
a = G.cartHexa((0.,0.,0.), (0.1,0.1,0.1), (3,2,2))
x = numpy.array([0,1,2,0,1,2,0,1,2,0,1,2], dtype=numpy.float64)
y = numpy.array([0-1,0,0-1,1-1,1,1-1,0-1,0,0-1,1-1,1,1-1], dtype=numpy.float64)
z = numpy.array([0,0,0,0,0,0,1,1,1,1,1,1], dtype=numpy.float64)
Internal.getNodeFromName2(a, 'CoordinateX')[1] = x
Internal.getNodeFromName2(a, 'CoordinateY')[1] = y
Internal.getNodeFromName2(a, 'CoordinateZ')[1] = z
t = G.getGridSkewnessMap(a)
Internal._renameNode(t, 'gridSkewness', 'regularityAngle') # backward compatibility with test case references
test.testT(t, 4)

# 3D unstructured penta
a = G.cartPenta((0.,0.,0.), (0.1,0.1,0.1), (2,2,2))
x = numpy.array([0,1,-1,0,0,1,-1,0], dtype=numpy.float64)
y = numpy.array([0,-0.5,-0.5,1,0,-0.5,-0.5,1], dtype=numpy.float64)
z = numpy.array([0,0,0,0,1,1,1,1], dtype=numpy.float64)
Internal.getNodeFromName2(a, 'CoordinateX')[1] = x
Internal.getNodeFromName2(a, 'CoordinateY')[1] = y
Internal.getNodeFromName2(a, 'CoordinateZ')[1] = z
t = G.getGridSkewnessMap(a)
Internal._renameNode(t, 'gridSkewness', 'regularityAngle') # backward compatibility with test case references
test.testT(t, 5)

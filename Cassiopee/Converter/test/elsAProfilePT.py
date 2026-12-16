# - elsAProfile (pyTree) -
import Converter.PyTree as C
import Converter.Internal as Internal
import Generator.PyTree as G
import Converter.elsAProfile as CE
import Connector.PyTree as X
import Transform.PyTree as T
import numpy

#-----------------------------------------------------------------------------
# PARAMETERS
R0 = 1. # radius of the cylinder
R1 = 3.
ni = 201
DEPTH = 0 # Overlapping grids or not ?
vmin = 11 # minimum number of pts per cartesian grid
dhov = 1.e-1 # cell size near chimera overlaps of body grids
#-----------------------------------------------------------------------------
a = G.cylinder((0,0,0),R0,R1,360,0,1,(ni,10,1)); a[0] = 'cylindre1'
a = C.addBC2Zone(a, 'wall1', 'BCWall', 'jmin')
a = C.addBC2Zone(a, 'ov1', 'BCOverlap', 'jmax')
#
t = C.newPyTree(['Cylindre1',a])
t = X.connectMatch(t,dim=2)

#---------------------------
# Octree mesh generation
#---------------------------
# external boundaries of body grids: reference surfaces for the octree
extFaces = C.extractBCOfType(t,'BCOverlap')
# Octree cell size near the reference surfaces
dho = dhov*(vmin-1)
snears = [dho]*len(extFaces)
# generation of the octree
o = G.octree(extFaces, snears, dfar=10., balancing=1)
o = G.expandLayer(o)
# conversion to cartesian patch grids
if DEPTH == 0: ext = 0
else: ext = DEPTH+1 # if Chimera
res = G.octree2Struct(o, vmin=11, ext=ext, optimized=1, merged=1)
res = C.fillEmptyBCWith(res,'nref','BCFarfield',dim=2)
#
# Add the cartesian base
t = C.addBase2PyTree(t,'CARTESIAN'); t[2][2][2] = res
# add a plane in k
t = T.addkplane(t)
#
#---------------------------
# Chimera assembly
#---------------------------
DEPTH = 2
# bodies description
bodies = []
bases = Internal.getBases(t)
for b in bases:
    walls = C.extractBCOfType(b, 'BCWall')
    if walls != []: bodies.append(walls)

# blanking
BM = numpy.array([[0],[1]])
t = X.blankCells(t, bodies, BM,depth=DEPTH, dim=2)
t = X.setHoleInterpolatedPoints(t, depth=DEPTH)
t = X.applyBCOverlaps(t, depth=DEPTH)
t = X.optimizeOverlap(t, priorities=['Cylindre1',0,'CARTESIAN',1])
t = X.maximizeBlankedCells(t, depth=DEPTH)
t = X.setInterpolations(t, loc='cell')

# Cassiopee-style tree
C.convertPyTree2File(t, 'out_cassiopee.cgns')

# elsA-style tree
t = CE.convert2elsAxdt(t)
C.convertPyTree2File(t, 'out_elsa.cgns')
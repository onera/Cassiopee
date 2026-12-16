# - extractMesh with meshes :
#  tetra extraction and structured interpolation -
import Converter as C
import Post as P
import Generator as G

# Mesh at nodes
ni = 30; nj = 40
nk = 10
m = G.cart((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))

c = C.array('ro,rou, rov,row,roe,cellN', ni, nj, nk)
c = C.initVars(c, 'ro', 1.)
c = C.initVars(c, 'rou', 1.)
c = C.initVars(c, 'rov', 0.)
c = C.initVars(c, 'row', 0.)
c = C.initVars(c, 'roe', 1.)
c = C.initVars(c, 'cellN', 1)
m = C.addVars([m,c])

# Create an unstructured extraction mesh
a = G.cart( (0.,0.,0.), (1., 0.1, 0.1), (20, 20, 1))
a = C.convertArray2Tetra(a)

# Extracts the solution on the extraction mesh
a2 = P.extractMesh([m], a)
C.convertArrays2File([m,a2], "out.plt", "bin_tp")

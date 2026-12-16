# - computeGrad 3D 2D unstructured -
import Converter as C
import Post as P
import Generator as G
import KCore.test as test


# 3D hexa case
ni = 30; nj = 40; nk = 3
m = G.cartHexa((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m = C.initVars(m, '{ro}=2*{x}+{x}*{y}')
p = P.computeGrad(m, 'ro')
test.testA([p], 1)

# 3D tetra case
ni = 30; nj = 40; nk = 3
m = G.cartTetra((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m = C.initVars(m, '{ro}=2*{x}+{x}*{y}')
p = P.computeGrad(m, 'ro')
test.testA([p], 2)
#
# 3D penta case
ni = 30; nj = 40; nk = 3
m = G.cartPenta((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m = C.initVars(m, '{ro}=2*{x}+{x}*{y}')
p = P.computeGrad(m, 'ro')
test.testA([p], 3)
#
# 2D QUAD case
ni = 30; nj = 40; nk = 1
m = G.cartHexa((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m = C.initVars(m, '{ro}=2*{x}+{x}*{y}')
p = P.computeGrad(m, 'ro')
test.testA([p], 4)

# 2D tri case
ni = 30; nj = 40; nk = 1
m = G.cartTetra((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m = C.initVars(m, '{ro}=2*{x}+{x}*{y}')
p = P.computeGrad(m, 'ro')
test.testA([p], 5)

# 3D NGON case
ni = 30; nj = 40; nk = 3
m = G.cartNGon((0,0,0), (10./(ni-1),10./(nj-1),1), (ni,nj,nk))
m = C.initVars(m, '{ro}=2*{x}+{x}*{y}')
p = P.computeGrad(m, 'ro')
test.testA([p], 6)

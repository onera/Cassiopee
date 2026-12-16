# - nearestElements (pyTree) -
import Converter.PyTree as C
import Generator.PyTree as G
import Transform.PyTree as T
import Post.PyTree as P

a = G.cartNGon((0,0,0), (1,1,1), (10,10,10))
b = T.translate(a,(0.15,0.,0.))
f = P.exteriorElts(b)

# Stores face centers in the hook
hook = C.createHook(a, function='elementCenters')
# Indices of faces of a closest to element centers of f
# and corresponding distance
elts,dist = C.nearestElements(hook, f)
print(elts,dist)

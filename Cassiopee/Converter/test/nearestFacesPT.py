# - nearestFaces (pyTree) -
import Converter.PyTree as C
import Generator.PyTree as G

a = G.cartNGon((0,0,0), (1,1,1), (10,10,10))
b = G.cartNGon((9.1,0,0), (1,1,1), (10,10,10))

# Stores face centers of a in the hook
hook = C.createHook(a, function='faceCenters')
# Indices of faces of a closest to faces of b
# and corresponding distance
faces,dist = C.nearestFaces(hook, b)
print(faces,dist)

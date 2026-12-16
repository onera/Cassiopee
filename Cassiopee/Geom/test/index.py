# - getDistantIndex (array) -
import Geom as D

a = D.naca(12., 5001)
l = D.getLength(a)
print("Total length of the profile = %f."%l)
print("Index of the point distant from the edge by %f = %d."%(l/10., D.getDistantIndex(a, 1, l/10.)))
print("Index of the point distant from the edge by %f = %d."%(-l/10., D.getDistantIndex(a, 4701, -l/10.)))

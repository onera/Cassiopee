# - distribute (array) -
import Generator as G
import Distributor2 as D2
import numpy
from Converter.Internal import E_NpyInt

# Distribution without communication between blocks
N = 11
arrays = []
for i in range(N):
    a = G.cart( (0,0,0), (1,1,1), (10+i, 10, 10) )
    arrays.append(a)
out = D2.distribute(arrays, NProc=5); print(out)

# Distribution with different performances for each proc
out = D2.distribute(arrays, NProc=3, perfo=[(1,0,0), (1.2,0,0), (0.2,0,0)]); print(out)

# Distribution with block 0 forced onto proc 1, block 2 onto proc 3
# -1 means the block is to be balanced
prescribed = [-1 for x in range(N)]
prescribed[0] = 1; prescribed[2] = 3
out = D2.distribute(arrays, NProc=5, prescribed=prescribed); print(out)

# Distribution with communications between blocks, identical performances
# for all procs
volCom = numpy.zeros((N, N), dtype=E_NpyInt)
volCom[0,1] = 100; # Block 0 exchanges 100 points with block 1
out = D2.distribute(arrays, NProc=5, com=volCom, perfo=(1,0.,0.1)); print(out)

# Distribution with different solvers for the blocks (the solver is 2
# times more expensive for blocks 2 and 4)
out = D2.distribute(arrays, weight=[1,2,1,2,1,1,1,1,1,1,1], NProc=3); print(out)

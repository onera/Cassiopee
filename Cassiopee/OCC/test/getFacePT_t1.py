# - getFace (pyTree) -
import Converter.Mpi as Cmpi
import OCC.PyTree as OCC
import KCore.test as test

faceNo = 1
t = Cmpi.convertFile2PyTree("cube.cgns")
pos = OCC.getAllPos(t)

# Returns face faceNo (global CAD number)
face1 = OCC.getFace(t, pos, faceNo)
test.testT(face1,1)

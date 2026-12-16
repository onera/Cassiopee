# - Atomic functions test -
import OCC
import Converter as C
import Generator as G

hook = OCC.readCAD("cube.step", "fmt_step")

out = []
for i in range(6):
    # edges of face i
    edges = OCC.occ.meshEdgesByFace(hook, i+1, 10, -1.)
    # edges in uv space
    edges = OCC.switch2UV(edges)
    # TFI in uv space
    a = G.TFI(edges)
    # evaluation on the CAD
    o = OCC.occ.evalFace(hook, a, i+1)
    out.append(o)

C.convertArrays2File(out, 'mesh.plt')

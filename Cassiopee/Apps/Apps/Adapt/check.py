# CAD/Mesh validity check
import OCC.Check

hook = OCC.readCAD("surface.step")
OCC.Check.checkCAD(hook, byOCAFLabels=True)
OCC.Check.checkMesh(hook, byOCAFLabels=True)

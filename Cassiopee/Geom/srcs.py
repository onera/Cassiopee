#==============================================================================
# Fichiers C++
#==============================================================================
cpp_srcs = ["Geom/naca.cpp",
            "Geom/line.cpp",
            "Geom/circle.cpp",
            "Geom/sphere.cpp",
            "Geom/cone.cpp",
            "Geom/triangle.cpp",
            "Geom/quadrangle.cpp",
            "Geom/lineGenerate.cpp",
            "Geom/lineGenerate2.cpp",
            "Geom/axisym.cpp",
            "Geom/getLength.cpp",
            "Geom/getDistantIndex.cpp",
            "Geom/getCurvatureAngle.cpp",
            "Geom/getCurvatureRadius.cpp",
            "Geom/getCurvatureHeight.cpp",
            "Geom/getCurvatureTri.cpp",
            "Geom/getCurvilinearAbscissa.cpp",
            "Geom/polyline.cpp",
            "Geom/spline.cpp",
            "Geom/nurbs.cpp",
            "Geom/bezier.cpp",
            "Geom/volumeFromCrossSections.cpp",
            "Geom/addSeparationLine.cpp",
            "Geom/torus.cpp",
            "Geom/getSharpestAngleForVertices.cpp",
            "Geom/getNearestPointIndex.cpp",
            "Geom/xatlas/xatlas.cpp",
            "Geom/getUV.cpp"]

#==============================================================================
# Fichiers AD
#==============================================================================
import KCore.Dist as Dist
adolc, adolcIncDir, adolcLibDir, adolcLib = Dist.checkAdolc()
if adolc:
    cpp_srcs += ["Geom/dLength.cpp"]
adolc_srcs = []
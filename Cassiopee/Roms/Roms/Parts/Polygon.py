# parametric 2D polygon
# note that N is NOT parametric

import Roms.Driver as D
import numpy, sympy

def createPart(name, N=4):

    T1 = D.Part(name)

    #==============
    # parameters
    #==============

    # Radius
    R = T1.Scalar('R', 1.)
    R.range = [0.1, 2., 0.1]

    # Angle
    alpha = T1.Scalar('alpha', 45.)
    alpha.range = [0, 90., 1.]

    # create points
    points = []
    for i in range(N):
        angle = i*2.*numpy.pi/N
        P = T1.Point(f"P{i}")
        # putting sympy functions in equation is expansive
        T1.Eq(P.x, R*sympy.cos(angle - alpha*numpy.pi/2.))
        T1.Eq(P.y, R*sympy.sin(angle - alpha*numpy.pi/2.))
        points.append(P)

    # add starting point
    points.append(points[0])

    # Create lines
    lines = []
    for i in range(N):
        line = T1.Line(f"line{i}", points[i], points[i+1])
        lines.append(line)

    # Create sketch
    sketch1 = T1.Sketch('sketch1', lines)

    #=======================
    # solve and instantiate
    #=======================
    T1.solve()

    return T1

if __name__ == "__main__":

    T1 = createPart('polygon', 10)
    # instantiate
    T1.instantiate({'R': 1., 'alpha': 0.})

    D.DRIVER.plot()
    

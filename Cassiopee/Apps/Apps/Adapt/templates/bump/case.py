# 2D bump
import Roms.Driver as D
import numpy

def main():
    # Define geometry
    T1 = D.Part('Case')
    H = T1.Scalar('H')
    H.range = [0.01, 1., 0.01]

    # Body
    x = numpy.arange(0, 1.51, 0.1, dtype=numpy.float64)
    y = 0.05*(numpy.sin(numpy.pi*x/0.9-(numpy.pi/3.)))**4
    y[0:3] = 0.; y[12:] = 0.
    Pts = []
    for i in range(x.size): Pts.append( (x[i], y[i], 0.) )
    bump1 = T1.Spline2('bump1', Pts)

    # Exterior
    dfar = 25
    P1 = T1.Point('P1', (-dfar,0.,0.))
    P2 = T1.Point('P2', (-dfar,5.,0.))
    P3 = T1.Point('P3', (dfar,5.,0.))
    P4 = T1.Point('P4', (dfar,0.,0.))
    P5 = T1.Point('P5', (0,0,0))
    P6 = T1.Point('P6', (1.5,0,0))
    l1 = T1.Line('l1', P1, P5)
    l2 = T1.Line('l2', P2, P1)
    l3 = T1.Line('l3', P3, P2)
    l4 = T1.Line('l4', P4, P3)
    l5 = T1.Line('l5', P6, P4)

    wall1 = T1.Sketch('wall1', [l1, bump1,l5])
    wall1.reverse()

    farfield1 = T1.Sketch('farfield1', [l4,l3,l2])
    farfield1.reverse()

    # Define bcDict
    bcDict = {
        'wall1': 'BCWallViscousAdiabatic',
        'farfield1': 'BCFarfield'
    }

    Mach = T1.Scalar('Mach')
    AoA = T1.Scalar('AoA')
    Reynolds = T1.Scalar('Reynolds')

    T1.solve()

    # Force a given point
    point = {'H': 0.05, 'Mach': 0.2, 'AoA': 0., 'Reynolds': 3.e6}
    T1.instantiate(point)

    # Write CAD
    T1.writeCAD('case.step')

    #D.DRIVER.plot()

    # Write parameters
    print("point =", point, flush=True)
    T1.writePoint(point, bcDict=bcDict)

if __name__ == "__main__":
    main()

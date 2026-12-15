# 3D hemi-spheric cylinder
import Roms.Driver as D
import numpy

val = numpy.sqrt(2.)/2.

def main():
    # Define geometry
    T1 = D.Part('Case')

    R = T1.Scalar('R')
    R.range = [0., 0.02, 0.001]

    L = T1.Scalar('L')
    L.range = [0.1, 0.4, 0.01]

    # Body
    P1 = T1.Point('P1', (0,0,0))
    P2 = T1.Point('P2', (0,0,0))
    T1.Eq(P2.x, R-R*val)
    T1.Eq(P2.y, R*val)
    P3 = T1.Point('P3', (0,0,0))
    T1.Eq(P3.x, R)
    T1.Eq(P3.y, R)
    P4 = T1.Point('P4', (0,0,0))
    T1.Eq(P4.x, L+R)
    T1.Eq(P4.y, R)
    P5 = T1.Point('P5', (0,5.,0))
    T1.Eq(P5.x, L+R)
    P6 = T1.Point('P6', (0.,5.,0))
    P7 = T1.Point('P7', (-5,5,0))
    P8 = T1.Point('P8', (-5,0,0))

    arc1 = T1.Arc('arc1', P1, P2, P3)

    line1 = T1.Line('line1', P3, P4)
    line2 = T1.Line('line2', P4, P5)
    line3 = T1.Line('line3', P5, P7)
    spline1 = T1.Spline1('spline1', [P5, P6, P7, P8])

    sketch1 = T1.Sketch('sketch1', [arc1, line1])
    sketch2 = T1.Sketch('sketch2', [line2, spline1])

    surface1 = T1.Revolve('surface1', sketch1, center=(0,0,0), axis=(1,0,0), angle=360.)
    surface1.reverse()
    surface2 = T1.Revolve('surface2', sketch2, center=(0,0,0), axis=(1,0,0), angle=360.)

    # Define bcDict
    bcDict = {
        'sketch1': 'BCWallViscousAdiabatic',
        'sketch2': 'BCWallViscousAdiabatic', # TODO
        'farfield1': 'BCFarfield'
    }

    Mach = T1.Scalar('Mach')
    AoA = T1.Scalar('AoA')
    Reynolds = T1.Scalar('Reynolds')

    T1.solve()

    # Force a given point
    point = {'R': 0.0127, 'L': 0.254,
             'Mach': 0.6, 'AoA': 0., 'Reynolds': 0.35e6}
    T1.instantiate(point)

    # Write CAD
    T1.writeCAD('case.step')

    #D.DRIVER.plot()

    # Write parameters
    print("point =", point, flush=True)
    T1.writePoint(point, bcDict=bcDict)

if __name__ == "__main__":
    main()

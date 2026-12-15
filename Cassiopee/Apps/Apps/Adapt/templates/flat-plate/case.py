# 2D Flat plate
import Roms.Driver as D

def main():
    # Define geometry
    T1 = D.Part('Case')

    L1 = T1.Scalar('L1')
    L1.range = [-0.5, 0., 0.1]

    L2 = T1.Scalar('L2')
    L2.range = [1., 3., 0.1]

    H = T1.Scalar('H')
    H.range = [1., 2., 0.1]

    # Body
    P1 = T1.Point('P1', (0,0,0))
    P2 = T1.Point('P2', (L1,0,0))
    P3 = T1.Point('P3', (L2,0,0))
    P4 = T1.Point('P4', (L1,H,0))
    P5 = T1.Point('P5', (L2,H,0))

    line1 = T1.Line('line1', P2, P1)
    line2 = T1.Line('line2', P1, P3)
    line3 = T1.Line('line3', P3, P5)
    line4 = T1.Line('line4', P5, P4)
    line5 = T1.Line('line5', P4, P2)
    wall1 = T1.Sketch('wall1', [line2])

    # Exterior and symmetry
    farfield1 = T1.Sketch('farfield1', [line3,line4,line5])
    symm1 = T1.Sketch('symm1', [line1])

    # Define bcDict
    bcDict = {
        'wall1': 'BCWallViscousAdiabatic',
        'farfield1': 'BCFarfield',
        'symm1': 'BCSymmetryPlane'
    }

    Mach = T1.Scalar('Mach')
    AoA = T1.Scalar('AoA')
    Reynolds = T1.Scalar('Reynolds')

    T1.solve()

    # Force a given point
    point = {'L1': -0.3, 'L2': 2., 'H': 1.,
             'Mach': 0.2, 'AoA': 0., 'Reynolds': 5.e6}
    T1.instantiate(point)

    # Write CAD
    T1.writeCAD('case.step')

    #D.DRIVER.plot()

    # Write parameters
    print("point =", point, flush=True)
    T1.writePoint(point, bcDict=bcDict)

if __name__ == "__main__":
    main()

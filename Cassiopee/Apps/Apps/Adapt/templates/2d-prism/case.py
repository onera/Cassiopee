# 2D triangle periodic
import Roms.Driver as D

def main():
    # Define geometry
    T1 = D.Part('Case')

    pos = T1.Scalar('pos')
    pos.range = [0, 10., 0.1]

    H = T1.Scalar('H')
    H.range = [0., 3., 0.1]

    L = T1.Scalar('L')
    L.range = [0.1, 3., 0.1]

    P1 = T1.Point('P1', (0,0,0))
    P2 = T1.Point('P2', (0,0,0))
    T1.Eq(P2.x, pos-L*0.5)
    P3 = T1.Point('P3', (0,0,0))
    T1.Eq(P3.x, pos)
    T1.Eq(P3.y, H)
    P4 = T1.Point('P4', (0,0,0))
    T1.Eq(P4.x, pos+L*0.5)
    P5 = T1.Point('P5', (10,0,0))
    P6 = T1.Point('P6', (10,5,0))
    P7 = T1.Point('P7', (0,5,0))

    line1 = T1.Line('line1', P1, P2)
    line2 = T1.Line('line2', P2, P3)
    line3 = T1.Line('line3', P3, P4)
    line4 = T1.Line('line4', P4, P5)
    line5 = T1.Line('line5', P5, P6)
    line6 = T1.Line('line6', P6, P7)
    line7 = T1.Line('line7', P7, P1)
    wall1 = T1.Sketch('wall1', [line1,line2,line3,line4])

    farfield1 = T1.Sketch('farfield1', [line5,line6,line7])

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
    point = {'pos': 5., 'H': 2., 'L': 2.,
             'Mach': 0.3, 'AoA': 0., 'Reynolds': 5.e6}
    T1.instantiate(point)

    # Write CAD
    T1.writeCAD('case.step')

    #D.DRIVER.plot()

    # Write parameters
    print("point =", point, flush=True)
    T1.writePoint(point, bcDict=bcDict)

if __name__ == "__main__":
    main()

# 2D two circles
import Roms.Driver as D

def main():
    # Define geometry
    T1 = D.Part('Case')
    R = T1.Scalar('R')
    R.range = [0., 10., 0.1]

    # Body
    circle1 = T1.Circle('circle1', (0,0,0), R)
    wall1 = T1.Sketch('wall1', [circle1], bctype='BCWallViscousAdiabatic')

    circle2 = T1.Circle('circle2', (2.5,1.,0), R)
    wall2 = T1.Sketch('wall2', [circle2], bctype='BCWallViscousAdiabatic')

    # Exterior
    dfar = 10
    P1 = T1.Point('P1', (-dfar,-dfar,0))
    P2 = T1.Point('P2', (dfar,-dfar,0))
    P3 = T1.Point('P3', (dfar,dfar,0))
    P4 = T1.Point('P4', (-dfar,dfar,0))
    l1 = T1.Line('l1', P1, P2)
    l2 = T1.Line('l2', P2, P3)
    l3 = T1.Line('l3', P3, P4)
    l4 = T1.Line('l4', P4, P1)
    farfield1 = T1.Sketch('farfield1', [l1,l2,l3,l4], bctype='BCFarfield')
    farfield1.reverse()

    Mach = T1.Scalar('Mach')
    AoA = T1.Scalar('AoA')
    Reynolds = T1.Scalar('Reynolds')

    T1.solve()

    # Force a given point
    point = {'R': 1., 'Mach': 0.4, 'AoA': 0., 'Reynolds': 1.e6}
    T1.instantiate(point)

    # Write CAD
    T1.writeCAD('case.step')

    #D.DRIVER.plot()

    # Write parameters
    print("point =", point, flush=True)
    T1.writePoint(point)

if __name__ == "__main__":
    main()

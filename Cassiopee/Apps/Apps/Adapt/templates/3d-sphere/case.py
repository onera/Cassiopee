# 3D Sphere
import Roms.Driver as D

def main():
    # Define geometry
    T1 = D.Part('Case')
    R = T1.Scalar('R')
    R.range = [0., 10., 0.1]

    # Body
    sphere1 = T1.Sphere('sphere1', (0,0,0), R)
    sphere1.set(bctype='BCWallViscousAdiabatic')
    sphere1.reverse()
    
    # Exterior
    dfar = 10
    P1 = T1.Point('P1', (-dfar,-dfar,-dfar))
    P2 = T1.Point('P2', (dfar,-dfar,-dfar))
    P3 = T1.Point('P3', (dfar,dfar,-dfar))
    P4 = T1.Point('P4', (-dfar,dfar,-dfar))
    P5 = T1.Point('P5', (-dfar,-dfar,dfar))
    P6 = T1.Point('P6', (dfar,-dfar,dfar))
    P7 = T1.Point('P7', (dfar,dfar,dfar))
    P8 = T1.Point('P8', (-dfar,dfar,dfar))

    f1 = T1.FillLinear('f1', [P1,P4,P3,P2])
    f1.set(bctype='BCFarfield')
    f2 = T1.FillLinear('f2', [P5,P6,P7,P8])
    f2.set(bctype='BCFarfield')
    f3 = T1.FillLinear('f3', [P1,P2,P6,P5])
    f3.set(bctype='BCFarfield')
    f4 = T1.FillLinear('f4', [P2,P3,P7,P6])
    f4.set(bctype='BCFarfield')
    f5 = T1.FillLinear('f5', [P3,P4,P8,P7])
    f5.set(bctype='BCFarfield')
    f6 = T1.FillLinear('f6', [P4,P1,P5,P8])
    f6.set(bctype='BCFarfield')
    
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

# 2D Naca profile
import Roms.Driver as D

def main():
    # Define geometry
    T1 = D.Part('Case')
    e = T1.Scalar('e')
    e.range = [10., 14., 0.1]

    # Body
    naca1 = T1.Naca('naca1', e=e)
    wall1 = T1.Sketch('wall1', [naca1])
    wall1.reverse()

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
    farfield1 = T1.Sketch('farfield1', [l1,l2,l3,l4])
    farfield1.reverse()

    # Define bcDict
    bcDict = {
        'wall1': 'BCWallViscousAdiabatic',
        'farfield1': 'BCFarfield',
    }

    Mach = T1.Scalar('Mach')
    AoA = T1.Scalar('AoA')
    Reynolds = T1.Scalar('Reynolds')

    T1.solve()

    # Force a given point
    point = {'e': 12., 'Mach': 0.8, 'AoA': 0., 'Reynolds': 1.e6}
    T1.instantiate(point)

    # Write CAD
    T1.writeCAD('case.step')

    #D.DRIVER.plot()

    # Write parameters
    print("point =", point, flush=True)
    T1.writePoint(point, bcDict=bcDict)

if __name__ == "__main__":
    main()

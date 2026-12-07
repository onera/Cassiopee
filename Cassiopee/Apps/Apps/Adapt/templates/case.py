# Case definition
import json
import Roms.Driver as D

def main():
    # Define geometry
    T1 = D.Part('Case')
    radius = T1.Scalar('radius')
    radius.range = [0.1, 2., 0.1]

    circle1 = T1.Circle('circle1', (0,0,0), radius)
    sketch1 = T1.Sketch('sketch1', [circle1])

    Mach = T1.Scalar('Mach')
    AoA = T1.Scalar('AoA')
    Reynolds = T1.Scalar('Reynolds')

    T1.solve()

    # Force a given point
    point = {'radius': 1., 'Mach': 0.3, 'AoA': 0., 'Reynolds': 1.e6}
    T1.instantiate(point)

    # Write CAD
    sketch1.writeCAD('surface.step')

    #D.DRIVER.plot()

    # Write parameters
    print("point =", point, flush=True)
    data = {"parameters": point}
    with open("runData.json", "w", encoding="utf-8") as f:
        json.dump(data, f, indent=4)


if __name__ == "__main__":
    main()

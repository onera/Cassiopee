import Converter.Internal as Internal
import Converter.PyTree as C
from pytmesh import Mesh2d, BoundaryMesh2d, Mesh3d, BoundaryMesh3d
import numpy

# IN: physDim: dimension of space (3 or 2)
# IN: cellDim: dimension of cells of mesh (2 or 1)
def getEmptyMesh(physDim, cellDim):
    if physDim == 2 and cellDim == 1:
        return BoundaryMesh2d.empty()
    elif physDim == 2 and cellDim == 2:
        return Mesh2d.empty()
    elif physDim == 3 and cellDim == 2:
        return BoundaryMesh3d.empty()
    elif physDim == 3 and cellDim == 3:
        return Mesh3d.empty()
    else:
        raise NotImplementedError(f"Unknown dimensions {physDim} / {cellDim}.")
    return None

# Load a cgns file to a tucanos mesh
def loadCGNS(fname, cls=None, xy=True, cellDim=2, physDim=3):
    """
    Load a tmesh mesh from a .cgns file
    Bases/zones are merged together, with a single element tag
    """
    tree = C.convertFile2PyTree(fname)
    
    res = None
    names = {}
    nextTag = 1
    tags2BeRemoved = []

    for base in Internal.getBases(tree):
        #cellDim, physDim = Internal.getValue(base)
        for zone in Internal.getZones(base):
            print(f"Reading {base[0]}/{zone[0]}")
            cg = Internal.getNodeFromName1(zone, "GridCoordinates")
            x = Internal.getNodeFromName1(cg, "CoordinateX")[1]
            y = Internal.getNodeFromName1(cg, "CoordinateY")[1]
            n = Internal.getNodeFromName1(cg, "CoordinateZ")
            if physDim == 3:
                z = n[1]
                coords = numpy.stack([x, y, z], axis=-1) #, dtype=numpy.float64)
            else:
                if xy:
                    coords = numpy.stack([x, y], axis=-1) #, dtype=numpy.float64)
                else:
                    z = n[1]
                    coords = numpy.stack([x, z], axis=-1) #, dtype=numpy.float64)

            if cls is None:
                msh = getEmptyMesh(physDim, cellDim)
            else:
                msh = cls.empty()

            print(f"Set {coords.shape[0]} vertices.")
            msh.add_verts(coords)

            # Read zone bc
            zbc = Internal.getNodeFromName1(zone, "ZoneBC")
            bcs = []
            for bc in Internal.getNodesFromType1(zbc, "BC_t"):
                
                if Internal.getNodeFromName1(bc, "PointList") is not None:
                    ids = (
                        Internal.getNodeFromName1(bc, "PointList")[1].squeeze() - 1
                    )
                elif Internal.getNodeFromName1(bc, "ElementRange") is not None:
                    range = Internal.getNodeFromName1(bc, "ElementRange")[1].squeeze()
                    ids = numpy.arange(range[0] - 1, range[1])
                else:
                    range = Internal.getNodeFromName1(bc, "PointRange")[1].squeeze()
                    ids = numpy.arange(range[0] - 1, range[1])
                if bc[0] in names:
                    tag = names[bc[0]]
                else:
                    tag = nextTag
                    nextTag += 1
                    names[bc[0]] = tag

                bcs.append((bc[0], tag, ids))

                print(f"Set BC {bc[0]}: {ids.size} faces, tag = {tag}")

            # Read connectivities
            for els in Internal.getNodesFromType1(zone, "Elements_t"):
                etype, _ = Internal.getValue(els)
                erange = Internal.getNodeFromName1(els, "ElementRange")[1]
                ids = numpy.arange(erange[0] - 1, erange[1], dtype=numpy.uint32)
                econn = Internal.getNodeFromName1(els, "ElementConnectivity")[1]
                print(f"Read {ids.size} {Internal.eltNo2EltName(etype)[0]}")
                econn = econn.astype(numpy.uint64).reshape((ids.size, -1)) - 1
                tags = numpy.zeros(ids.size, dtype=numpy.int16)
                for name, tag, bdy_ids in bcs:
                    tmp = numpy.searchsorted(bdy_ids, ids)
                    tmp = numpy.minimum(tmp, bdy_ids.size - 1)
                    tags[ids == bdy_ids[tmp]] = tag
                if (tags == 0).all():
                    tags[:] = 1
                else:
                    assert tags.min() > 0
                #print(f"tags = {numpy.unique(tags)}")
                #print(f"cell dim = {cellDim}")
                if cellDim == 3:
                    if etype == 5:
                        msh.add_faces(econn, tags)
                    elif etype == 7:
                        msh.add_quadrangles(econn, tags)
                    elif etype == 10:
                        msh.add_elems(econn, tags)
                    elif etype == 12:
                        msh.add_pyramids(econn, tags)
                    elif etype == 14:
                        msh.add_prisms(econn, tags)
                    elif etype == 17:
                        msh.add_hexahedra(econn, tags)
                    else:
                        raise NotImplementedError(
                            f"Unknown element type {Internal.eltNo2EltName(etype)[0]} / {etype}."
                        )
                elif cellDim == 2:
                    #print(f"etype = {etype}")
                    if etype == 3:
                        msh.add_faces(econn, tags)
                    elif etype == 5:
                        msh.add_elems(econn, tags)
                    elif etype == 7:
                        msh.add_quadrangles(econn, tags)
                elif cellDim == 1:
                    if etype == 3:
                        msh.add_elems(econn, tags)
                else:
                    raise NotImplementedError()

            # is msh ok?
            bdy, ifc = msh.fix()
            if cellDim == 3:
                assert len(ifc) == 0

            # check if untagged faces
            for _, i in bdy.items():
                #print(f"Tagging untagged faces with {i}")
                tags2BeRemoved.append(i)

            # check for internal faces and orientation
            #for (t0, t1), i in ifc.items():
            #    print(f"Tagging faces between {t0} and {t1} with {i}")
            #    tags2BeRemoved.append(i)

            if res is None:
                res = msh
            else:
                n = res.n_verts() + msh.n_verts()
                res.add(msh, tol=1e-6)
                #print(f"Merge zone: {n - res.n_verts()} vertices merged.")

    # Remove internal faces
    faces = res.get_faces()
    ftags = res.get_ftags()
    flg = numpy.ones(ftags.size, dtype=bool)
    for t in tags2BeRemoved:
        flg[ftags == t] = False
    faces = numpy.ascontiguousarray(faces[flg, :])
    ftags = numpy.ascontiguousarray(ftags[flg])
    res.clear_faces()
    res.add_faces(faces, numpy.abs(ftags))

    bdy, ifc = res.fix()
    assert len(bdy) == 0
    assert len(ifc) == 0

    return res, names

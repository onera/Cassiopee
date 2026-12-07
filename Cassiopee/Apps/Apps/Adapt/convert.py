# convert FS/Tucanos mesh
import numpy
from typing import Union
from FSDataManager import (
    FSMesh,
    FSUnstructSurfaceCellTypes,
    FSUnstructVolumeCellTypes,
    FSMeshEnums,
    FSStringArray,
    FSDataSpecArray,
    FSDataName,
    FSDatasetInfo,
    FSIntArray,
    FS_AT_CADGroupID,
    FSLog,
)

from pytucanos.mesh import Mesh22, Mesh33
from pytmesh import Mesh2d, DualMesh2d, Mesh3d, DualMesh3d, ExtrudedMesh2d


def TryExtrudedMesh2d(fsmesh, coords, filter):
    clac = fsmesh.GetClac()
    etypes = [c for c in FSUnstructVolumeCellTypes if fsmesh.HasCellType(c)]
    if len(etypes) != 1 or etypes[0] != FSMeshEnums.CT_Prism6:
        return None

    flg = filter(coords)
    (idx,) = numpy.nonzero(flg)
    n = coords.shape[0] // 2
    if coords.shape[0] % 2 != 0 or idx.size != n:
        return None
    (jdx,) = numpy.nonzero(~flg)
    new_idx = numpy.zeros(2 * n, dtype=numpy.int64)
    new_idx[idx] = numpy.arange(n)
    new_idx[jdx] = numpy.arange(n) + n
    coords = numpy.vstack([coords[idx, :], coords[jdx, :]])
    flg = filter(coords)

    # prisms
    elems = numpy.array(
        fsmesh.GetCell2Node(FSMeshEnums.CT_Prism6).Buffer(), copy=True
    ).reshape((-1, 6))
    elems = new_idx[elems]
    etags = numpy.ones(elems.shape[0], dtype=numpy.int16)
    tmp = flg[elems]
    if not tmp[:, :3].all():
        return None

    # quads
    quads = numpy.array(
        fsmesh.GetCell2Node(FSMeshEnums.CT_Quad4).Buffer(), copy=True
    ).reshape((-1, 4))
    quads = new_idx[quads]
    quad_tags = numpy.array(
        fsmesh.GetCellAttribute(FS_AT_CADGroupID, FSMeshEnums.CT_Quad4).Buffer(),
        copy=True,
    ).astype(numpy.int16)
    tmp = flg[quads]
    ok = tmp[:, :2].all()
    if not ok:
        for _ in range(3):
            quads = numpy.roll(quads, 1, axis=1)
            tmp = flg[quads]
            ok = tmp[:, :2].all()
            if ok:
                break
    if not ok:
        return None

    tris = numpy.array(
        fsmesh.GetCell2Node(FSMeshEnums.CT_Tri3).Buffer(), copy=True
    ).reshape((-1, 3))
    tris = new_idx[tris]
    tri_tags = numpy.array(
        fsmesh.GetCellAttribute(FS_AT_CADGroupID, FSMeshEnums.CT_Tri3).Buffer(),
        copy=True,
    ).astype(numpy.int16)

    # extruded mesh
    FSLog(clac, 0, "Extruded mesh")
    FSLog(clac, 0, f"{etags.size} prism cells")
    FSLog(clac, 0, f"{quad_tags.size} quadrangle faces")
    FSLog(clac, 0, f"{tri_tags.size} triangle faces")

    return coords, elems, etags, (tris, quads), (tri_tags, quad_tags)


def FSMeshToTucanosMesh(fsmesh: FSMesh, dataset=None) -> Union[Mesh33, Mesh22]:
    (
        (coords, elems, etags, faces, ftags),
        state_names,
        state,
        tag_names,
        additional_data,
    ) = FSMeshToNumpyArrays(fsmesh, dataset=dataset)

    if elems.shape[1] == 6:
        msh = ExtrudedMesh2d(
            coords,
            elems.astype(numpy.uint64),
            etags.astype(numpy.int16),
            faces[0].astype(numpy.uint64),
            ftags[0].astype(numpy.int16),
            faces[1].astype(numpy.uint64),
            ftags[1].astype(numpy.int16),
        )
        msh = msh.to_mesh2d()
        return (
            Mesh22(
                msh.get_verts(),
                msh.get_elems(),
                msh.get_etags(),
                msh.get_faces(),
                msh.get_ftags(),
            ),
            state_names,
            state,
            tag_names,
            additional_data,
        )
    elif elems.shape[1] == 4:
        return (
            Mesh33(
                coords, elems.astype(numpy.uint64), etags, faces.astype(numpy.uint64), ftags
            ),
            state_names,
            state,
            tag_names,
            additional_data,
        )
    else:
        raise NotImplementedError()


def TucanosMeshToFSMesh(
    msh: Union[Mesh33, Mesh22],
    state_names: list[str],
    state: numpy.ndarray,
    tag_names: dict[str, int],
    fsmesh: FSMesh = None,
) -> FSMesh:
    if isinstance(msh, Mesh22):
        # Create an extruded mesh2d from pytmesh.
        msh_extruded2d = Mesh2d(
            msh.get_verts(),
            msh.get_elems(),
            msh.get_etags(),
            msh.get_faces(),
            msh.get_ftags(),
        ).extrude(-1.0)

        coords = msh_extruded2d.get_verts()
        tri_tags = msh_extruded2d.get_tri_tags()
        quad_tags = msh_extruded2d.get_quad_tags()

        if msh_extruded2d.n_verts() > 0:
            # The extrusion is in z axis but we want it in y axis.
            # Rotation around the x axis of 90°.
            coords = (
                coords
                @ numpy.array(
                    [[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]]
                ).transpose()
            )

            # Reuse the old triangle tags if available
            tmp = numpy.unique(quad_tags)
            tags = [x for _, x in tag_names.items() if x not in tmp]
            print(f"len(tags) = {len(tags)}")
            print(f"tags = {tags}")
            assert len(tags) == 2 or len(tags) == 0
            if len(tags) == 2:
                tmp = numpy.unique(tri_tags)
                assert len(tmp) == 2

                for old, new in zip(tmp, tags):
                    (idx,) = numpy.nonzero(tri_tags == old)
                    tri_tags[idx] = new
            else:
                max_quad_tags = numpy.abs(quad_tags).max()
                min_tri_tags = tri_tags.min()
                tri_tags += max_quad_tags + 1 - min_tri_tags

                # Add triangle tag names
                tag_names["Inboard"] = str(tri_tags.min())
                tag_names["Outboard"] = str(tri_tags.max())
        return NumpyArraysToFSMesh(
            coords,
            msh_extruded2d.get_prisms(),
            [msh_extruded2d.get_tris(), msh_extruded2d.get_quads()],
            [tri_tags, quad_tags],
            state_names,
            state,
            tag_names,
            fsmesh,
        )
    else:
        return NumpyArraysToFSMesh(
            msh.get_verts(),
            msh.get_elems(),
            msh.get_faces(),
            msh.get_ftags(),
            state_names,
            state,
            tag_names,
            fsmesh,
        )


def FSMeshToTMesh(fsmesh: FSMesh) -> Union[Mesh3d, Mesh2d]:
    (
        (coords, elems, etags, faces, ftags),
        state_names,
        state,
        tag_names,
        additional_data,
    ) = FSMeshToNumpyArrays(fsmesh)

    if elems.shape[1] == 3:
        return (
            Mesh2d(
                coords[:, :2].copy(),
                elems.astype(numpy.uint64),
                etags.astype(numpy.int16),
                faces.astype(numpy.uint64),
                ftags.astype(numpy.int16),
            ),
            state_names,
            state,
            tag_names,
            additional_data,
        )
    elif elems.shape[1] == 4:
        return (
            Mesh3d(
                coords,
                elems.astype(numpy.uint64),
                etags.astype(numpy.int16),
                faces.astype(numpy.uint64),
                ftags.astype(numpy.int16),
            ),
            state_names,
            state,
            tag_names,
            additional_data,
        )
    elif elems.shape[1] == 6:
        return (
            ExtrudedMesh2d(
                coords,
                elems.astype(numpy.uint64),
                etags.astype(numpy.int16),
                faces[0].astype(numpy.uint64),
                ftags[0].astype(numpy.int16),
                faces[1].astype(numpy.uint64),
                ftags[1].astype(numpy.int16),
            ),
            state_names,
            state,
            tag_names,
            additional_data,
        )
    else:
        raise NotImplementedError()


def TMeshToFSMesh(
    msh: Union[Mesh2d, DualMesh2d, Mesh3d, DualMesh3d, ExtrudedMesh2d],
    state_names: list[str],
    state: numpy.ndarray,
    tag_names: dict[str, int],
    fsmesh: FSMesh = None,
) -> FSMesh:
    if isinstance(msh, ExtrudedMesh2d):
        return NumpyArraysToFSMesh(
            msh.get_verts(),
            msh.get_prisms(),
            [msh.get_tris(), msh.get_quads()],
            [msh.get_tri_tags(), msh.get_quad_tags()],
            state_names,
            state,
            tag_names,
            fsmesh,
        )
    else:
        return NumpyArraysToFSMesh(
            msh.get_verts(),
            msh.get_elems(),
            msh.get_faces(),
            msh.get_ftags(),
            state_names,
            state,
            tag_names,
            fsmesh,
        )


def FSMeshToNumpyArrays(fsmesh: FSMesh, dataset=None):
    clac = fsmesh.GetClac()

    FSLog(clac, 0, "Parsing the FSMesh")

    # Vertices
    if fsmesh.HasUnstructDataset("Coordinates"):
        coords = numpy.array(
            fsmesh.GetUnstructDataset("Coordinates").GetValues().Buffer(), copy=True
        )
        coords = coords.reshape((-1, 3))
    elif fsmesh.HasUnstructDataset("CoordinateX"):
        coordsX = numpy.array(
            fsmesh.GetUnstructDataset("CoordinateX").GetValues().Buffer(), copy=True
        )
        coordsY = numpy.array(
            fsmesh.GetUnstructDataset("CoordinateY").GetValues().Buffer(), copy=True
        )
        coordsZ = numpy.array(
            fsmesh.GetUnstructDataset("CoordinateZ").GetValues().Buffer(), copy=True
        )
        coords = numpy.stack([coordsX, coordsY, coordsZ], axis=-1)
    else:
        raise NotImplementedError()
    FSLog(clac, 0, f"{coords.shape[0]} vertices")

    # Elements
    etypes = [c for c in FSUnstructVolumeCellTypes if fsmesh.HasCellType(c)]
    ftypes = [c for c in FSUnstructSurfaceCellTypes if fsmesh.HasCellType(c)]
    cell_ids = None

    res = TryExtrudedMesh2d(fsmesh, coords, lambda x: numpy.abs(x[:, 1]) < 1e-10)
    if res is not None:
        rotate = True
    else:
        rotate = False
        res = TryExtrudedMesh2d(fsmesh, coords, lambda x: numpy.abs(x[:, 2]) < 1e-10)

    if res is not None:
        coords, elems, etags, faces, ftags = res
        if rotate:
            # Rotation around the x axis of -90°.
            coords = (
                coords
                @ numpy.array(
                    [[1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, -1.0, 0.0]]
                ).transpose()
            )
    else:
        if len(etypes) == 1 and etypes[0] == FSMeshEnums.CT_Tetra4:
            # tetra mesh
            FSLog(clac, 0, "Tetrahedron mesh")
            elems = numpy.array(
                fsmesh.GetCell2Node(FSMeshEnums.CT_Tetra4).Buffer(), copy=True
            ).reshape((-1, 4))
            etags = numpy.ones(elems.shape[0], dtype=numpy.int16)
            FSLog(clac, 0, f"{etags.size} tetra cells")
            faces = numpy.array(
                fsmesh.GetCell2Node(FSMeshEnums.CT_Tri3).Buffer(), copy=True
            ).astype(numpy.uint32)
            ftags = numpy.array(
                fsmesh.GetCellAttribute(FS_AT_CADGroupID, FSMeshEnums.CT_Tri3).Buffer(),
                copy=True,
            ).astype(numpy.int16)
            FSLog(clac, 0, f"{ftags.size} triangle cells")
        else:
            # multielement mesh
            FSLog(clac, 0, "Multielement mesh")
            msh = Mesh3d.empty()
            cell_ids = []
            first_cell_offset = min((fsmesh.GetCellOffset(etype) for etype in etypes))
            for etype in etypes:
                offset = fsmesh.GetCellOffset(etype) - first_cell_offset
                elems = numpy.array(fsmesh.GetCell2Node(etype).Buffer(), copy=True).astype(
                    numpy.uint64
                )
                if etype == FSMeshEnums.CT_Tetra4:
                    elems = elems.reshape(-1, 4)
                    tags = numpy.ones(elems.shape[0], dtype=numpy.int16)
                    FSLog(clac, 0, f"add {tags.size} tetra cells")
                    msh.add_elems(elems, tags)
                    ids = numpy.arange(tags.size)
                elif etype == FSMeshEnums.CT_Pyra5:
                    elems = elems.reshape(-1, 5)
                    tags = numpy.ones(elems.shape[0], dtype=numpy.int16)
                    FSLog(clac, 0, f"add {tags.size} pyra cells")
                    msh.add_pyramids(elems, tags)
                    ids = numpy.repeat(numpy.arange(tags.size), 2)
                elif etype == FSMeshEnums.CT_Prism6:
                    elems = elems.reshape(-1, 6)
                    tags = numpy.ones(elems.shape[0], dtype=numpy.int16)
                    FSLog(clac, 0, f"add {tags.size} prism cells")
                    msh.add_prisms(elems, tags)
                    ids = numpy.repeat(numpy.arange(tags.size), 3)
                elif etype == FSMeshEnums.CT_Hexa8:
                    elems = elems.reshape(-1, 8)
                    tags = numpy.ones(elems.shape[0], dtype=numpy.int16)
                    FSLog(clac, 0, f"add {tags.size} hexa cells")
                    ids = msh.add_hexahedra(elems, tags)
                else:
                    raise NotImplementedError(
                        f"Cell type {FSMeshEnums.CellTypeToString(etype)} not implemented"
                    )
                cell_ids.append(ids + offset)
            cell_ids = numpy.concatenate(cell_ids)
            for ftype in ftypes:
                tags = numpy.array(
                    fsmesh.GetCellAttribute(FS_AT_CADGroupID, ftype).Buffer(),
                    copy=True,
                ).astype(numpy.int16)
                faces = numpy.array(fsmesh.GetCell2Node(ftype).Buffer(), copy=True).astype(
                    numpy.uint64
                )
                if ftype == FSMeshEnums.CT_Tri3:
                    faces = faces.reshape((-1, 3))
                    FSLog(clac, 0, f"add {tags.size} triangle faces")
                    msh.add_faces(faces, tags)
                elif ftype == FSMeshEnums.CT_Quad4:
                    faces = faces.reshape((-1, 4))
                    FSLog(clac, 0, f"add {tags.size} quad faces")
                    msh.add_quadrangles(faces, tags)
                else:
                    raise NotImplementedError(
                        f"Cell type {FSMeshEnums.CellTypeToString(etype)} not implemented"
                    )
            elems = msh.get_elems()
            etags = msh.get_etags()
            faces = msh.get_faces()
            ftags = msh.get_ftags()

    if isinstance(ftags, numpy.ndarray):
        tags = numpy.unique(ftags)
    else:
        tags = numpy.unique(numpy.concatenate(ftags))
    tag_names = {
        str(fsmesh.GetCellAttributeValueName(FS_AT_CADGroupID, int(tag))): tag
        for tag in tags
    }

    if fsmesh.HasUnstructDataset("State"):
        FSLog(clac, 0, "Get dataset State")
        specs = fsmesh.GetUnstructDataset("State")
        state_names = [str(name) for name in specs.GetNames()]
        state = numpy.array(
            fsmesh.GetUnstructDataset("State").GetValues().Buffer(), copy=True
        )
        if cell_ids is not None:
            state = state[cell_ids, :]
    else:
        FSLog(clac, 0, "dataset State is not available")
        state_names = None
        state = None

    additional_data = {}
    # dataset_names_to_get = [x for x in fsmesh.GetUnstructDatasetNames(etypes[0]) if x != "State"]
    dataset_names_to_get = (
        ["FlisElementWallDistance", "AugState", "Residuals", "ADGDiscOrder", "SSED", "PP", dataset]
        if dataset is not None
        else ["FlisElementWallDistance", "AugState", "ADGDiscOrder", "SSED", "PP", "Residuals"]
    )
    for dset_name in dataset_names_to_get:
        if fsmesh.HasUnstructDataset(dset_name):
            FSLog(clac, 0, f"Get dataset {dset_name}")
            specs = fsmesh.GetUnstructDataset(dset_name)
            if dset_name == "Residuals":
                prefix = "Residual"
                names = [prefix + str(name) for name in specs.GetNames()]
            elif dset_name == dataset:
                # for access purpose we only store the components i.e. "XX" etc...
                names = [str(name)[-2:] for name in specs.GetNames()]
            else:
                prefix = ""
                names = [prefix + str(name) for name in specs.GetNames()]
            data = numpy.array(
                fsmesh.GetUnstructDataset(dset_name).GetValues().Buffer(), copy=True
            )
            if len(data.shape) == 1:
                data = numpy.array([data])
            else:
                data = data.T
            #data = data.reshape((elems.shape[0], -1))
            for name, arr in zip(names, data):
                if cell_ids is not None:
                    additional_data[name] = arr[cell_ids]
                else:
                    additional_data[name] = arr

    return (
        (coords, elems, etags, faces, ftags),
        state_names,
        state,
        tag_names,
        additional_data,
    )


def NumpyArraysToFSMesh(
    coords: numpy.ndarray,
    elems: Union[numpy.ndarray, tuple[numpy.ndarray, numpy.ndarray, numpy.ndarray]],
    faces: Union[numpy.ndarray, list[numpy.ndarray]],
    ftags: Union[numpy.ndarray, tuple[numpy.ndarray, numpy.ndarray], list[numpy.ndarray]],
    state_names: list[str],
    state: numpy.ndarray,
    tag_names: dict[str, int],
    fsmesh: FSMesh,
):
    if fsmesh is None:
        fsmesh = FSMesh()
    else:
        fsmesh.Reset()

    clac = fsmesh.GetClac()

    assert coords.shape[1] == 3

    fsmesh.BeginInitialization()

    # Vertices
    n_nodes = coords.shape[0]
    FSLog(clac, 0, f"{n_nodes} vertices")
    fsmesh.InitUnstructNodes(n_nodes)
    names = FSStringArray(3)
    names[0] = FSDataName.Coordinate().X()
    names[1] = FSDataName.Coordinate().Y()
    names[2] = FSDataName.Coordinate().Z()
    specs = FSDataSpecArray(3)

    fsmesh.InitUnstructDataset(
        FSDataName.Coordinates(), FSDatasetInfo(names, specs, FSMeshEnums.CT_Node)
    )
    coordinates = fsmesh.GetUnstructDataset(FSDataName.Coordinates()).GetValues()
    numpy.copyto(numpy.array(coordinates.Buffer(), copy=False), coords, casting="no")

    def toFSIntArray(x):
        arr = FSIntArray(*x.shape)
        numpy.copyto(numpy.array(arr.Buffer(), copy=False), x, casting="same_kind")
        return arr

    # Elements
    if isinstance(elems, tuple):
        e2f_ptr, e2f, e2f_sgn = elems
        FSLog(clac, 0, f"{e2f_ptr.size - 1} polyhedral cells")

        unique, counts = numpy.unique(e2f, return_counts=True)
        assert unique.size == ftags.size
        assert numpy.array_equal(numpy.unique(counts), [1, 2])
        tmp = unique[counts == 1]
        assert numpy.all(ftags[tmp] > 0)
        tmp = unique[counts == 2]
        assert numpy.all(ftags[tmp] == 0)

        assert e2f_ptr.min() == 0
        assert e2f_ptr.max() == e2f.size
        assert e2f.min() == 0
        assert e2f.max() == ftags.size - 1

        e2f = e2f.astype(numpy.int64) + 1
        e2f[~e2f_sgn] *= -1

        if isinstance(faces, numpy.ndarray):
            n_faces, m = faces.shape
            f2n_ptr = m * numpy.arange(n_faces + 1)
            f2n = faces.ravel()
        else:
            f2n_ptr, f2n = faces
        FSLog(clac, 0, f"{f2n_ptr.size - 1} polygonal faces")
        (bdy_faces,) = numpy.nonzero(ftags != 0)
        FSLog(clac, 0, f"{bdy_faces.size} boundary faces")
        assert f2n_ptr.min() == 0
        assert f2n_ptr.max() == f2n.size
        assert f2n.min() == 0
        assert f2n.max() == coords.shape[0] - 1

        tmp = numpy.unique(numpy.abs(e2f))
        assert tmp.size == f2n_ptr.size - 1

        fsmesh.InitUnstructPoly3DAnd2DCellsFromFaces(
            toFSIntArray(f2n_ptr),
            toFSIntArray(f2n),
            toFSIntArray(e2f_ptr),
            toFSIntArray(e2f),
            toFSIntArray(bdy_faces),
            True,
        )
        fsmesh.EndInitialization()

        fsmesh.InitCellAttribute(
            FS_AT_CADGroupID, FSMeshEnums.CT_Poly2D, toFSIntArray(ftags[bdy_faces])
        )

    else:
        if elems.shape[1] == 3:
            FSLog(clac, 0, f"{elems.shape[0]} triangle cells")
            etype = FSMeshEnums.CT_Tri3
        elif elems.shape[1] == 4:
            FSLog(clac, 0, f"{elems.shape[0]} tetrahedron cells")
            etype = FSMeshEnums.CT_Tetra4
        elif elems.shape[1] == 6:
            FSLog(clac, 0, f"{elems.shape[0]} prism cells")
            etype = FSMeshEnums.CT_Prism6
        else:
            raise NotImplementedError()

        fsmesh.InitUnstructCells(etype, toFSIntArray(elems))

        # Faces
        if isinstance(faces, numpy.ndarray):
            assert isinstance(ftags, numpy.ndarray)
            faces = [faces]
            ftags = [ftags]
        for faces, ftags in zip(faces, ftags):
            if faces.shape[1] == 2:
                FSLog(clac, 0, f"{faces.shape[0]} edge faces")
                ftype = FSMeshEnums.CT_Edge2
            elif faces.shape[1] == 3:
                FSLog(clac, 0, f"{faces.shape[0]} triangle faces")
                ftype = FSMeshEnums.CT_Tri3
            elif faces.shape[1] == 4:
                FSLog(clac, 0, f"{faces.shape[0]} quad faces")
                ftype = FSMeshEnums.CT_Quad4
            else:
                raise NotImplementedError()
            fsmesh.InitUnstructCells(ftype, toFSIntArray(faces))

            fsmesh.EndInitialization()

            fsmesh.InitCellAttribute(FS_AT_CADGroupID, ftype, toFSIntArray(ftags))

    for name, tag in tag_names.items():
        fsmesh.SetCellAttributeValueName(FS_AT_CADGroupID, int(tag), name)

    if state is not None:
        FSLog(clac, 0, "Create the state")

        names = FSStringArray(len(state_names))
        for i, name in enumerate(state_names):
            names[i] = name
        specs = FSDataSpecArray(len(state_names))
        for i in range(len(state_names)):
            specs[i].Nondimensional()

        fsmesh.InitUnstructDataset("State", FSDatasetInfo(names, specs, etype))
        dset = fsmesh.GetUnstructDataset("State").GetValues()
        numpy.copyto(numpy.array(dset.Buffer(), copy=False), state, casting="no")

    FSLog(clac, 0, "FSMesh created")

    return fsmesh
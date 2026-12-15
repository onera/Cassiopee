# Remesh
import os
import numpy
from FSDataManager import (
    FSMesh,
    FSClac,
    FSError,
)
#from pytucanos import HAVE_METIS, HAVE_SCOTCH
HAVE_METIS=False; HAVE_SCOTCH=False
from pytucanos.mesh import Mesh33, Mesh32, Mesh21
from pytucanos.geometry import LinearGeometry3d, LinearGeometry2d
from pytucanos.remesh import (
    Remesher3dAniso,
    Remesher2dAniso,
    ParallelRemesher3dAniso,
    ParallelRemesher2dAniso,
    update_params,
    PyRemesherParams,
    PyRemeshingStep,
)
from pytucanos.metric import metric2sizes, sym2mat

from .convert import FSMeshToTucanosMesh, TucanosMeshToFSMesh
from .cgnsIO import loadCGNS
from . import utils


def parseArgs():
    """Parse command-line arguments"""
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--input_file",
        "-i",
        metavar="FILE",
        help="the input .h5 file",
        required=True,
    )
    parser.add_argument(
        "--output_file",
        "-o",
        metavar="FILE",
        help="the output .h5 file",
        required=True,
    )
    parser.add_argument(
        "--n_elems",
        "-n",
        metavar="N",
        type=int,
        help="the target number of elements",
        required=True,
    )
    parser.add_argument(
        "--step",
        metavar="VAL",
        type=float,
        help="the size step from the current mesh to the adapted mesh ",
    )
    parser.add_argument(
        "--n_threads",
        default=1,
        type=int,
        help="Number of threads to use for remeshing",
    )
    parser.add_argument(
        "--complexity-index",
        type=int,
        help="Complexity index",
    )
    parser.add_argument(
        "--subcycle-index",
        type=int,
        help="Subcycle index",
    )

    parser.add_argument(
        "--l2proj",
        help=("use L2 projection to compute the Hessian (otherwise a LS "
              "with the 2nd order neighbors is used)"),
        action="store_true",
    )
    parser.add_argument(
        "--debug",
        action="store_true",
    )
    return parser.parse_args()


if __name__ == "__main__":
    configDict = utils.loadConfig()
    runData = utils.readConfigDict(".runData.json")
    meshingParams = configDict["remeshingParameters"]
    args = parseArgs()

    ic = args.complexity_index
    jsc = args.subcycle_index
    wd = utils.getWorkingDir()
    outputFolder = os.path.join(wd, configDict["files"]["outputFolder"])

    clac = FSClac()
    fsmesh = FSMesh(clac)
    print(f"Reading {args.input_file}.")
    fsmesh.ImportMeshHDF5(MeshFilename=args.input_file) or FSError.PrintAndExit()

    msh, state_names, state, names, additional_data = FSMeshToTucanosMesh(
        fsmesh,
        dataset="CODAHessian"
    )

    msh.add_boundary_faces()
    #msh.compute_face_to_elems()
    #print(msh.check())
    del fsmesh

    if isinstance(msh, Mesh33):
        Remesher = Remesher3dAniso
        ParallelRemesher = ParallelRemesher3dAniso
        LinearGeometry = LinearGeometry3d
    else:
        Remesher = Remesher2dAniso
        ParallelRemesher = ParallelRemesher2dAniso
        LinearGeometry = LinearGeometry2d

    # Compute Mach number
    rho, rhou, rhov, rhow, rhoE = state[:,:5].T

    u2 = (rhou**2 + rhov**2 + rhow**2) / rho**2
    p = (configDict["gas"]["gamma"] - 1) * (rhoE - 0.5 * rho * u2)
    Ma = (u2 / (configDict["gas"]["gamma"] * p / rho)) ** 0.5

    #Ma=(rhou**2 + rhov**2 + rhow**2) ** 0.5
    #assert rho.min() > 1e-12
    #assert p.min() > 1e-12

    # Convert it from element to vertex data
    msh.compute_vertex_to_elems()
    msh.compute_volumes()
    Ma = msh.elem_data_to_vertex_data(Ma.reshape((-1, 1)))

    # Smooth the Ma
    msh.compute_vertex_to_vertices()
    for _ in range(2):
        Ma = msh.smooth(Ma, 0)

    data = {}
    if args.debug:
        data["Ma"] = Ma

    # Compute the hessian
    if args.l2proj:
        hessian = msh.compute_hessian_l2proj(Ma)
    else:
        hessian = msh.compute_hessian(Ma, None, True)
    assert numpy.isfinite(hessian).all()

    if runData["dim"] == 3: # 3D
        hxx = additional_data["XX"]
        hyy = additional_data["YY"]
        hzz = additional_data["ZZ"]
        hxy = additional_data["XY"]
        hyz = additional_data["YZ"]
        hxz = additional_data["XZ"]
        H = numpy.array([hxx, hyy, hzz, hxy, hyz, hxz])
        r_H = H.T.copy()

    else: # 2D
        hxx = additional_data["XX"]
        hzz = additional_data["ZZ"]
        hxz = additional_data["XZ"]
        H = numpy.array([hxx, hzz, hxz])
        #r_H = numpy.zeros((H.shape[1], H.shape[0]))
        #print("rh shape=", r_H.shape, r_H.flags, r_H.dtype)
        #for i in range(H.shape[0]):
        #    for j in range(H.shape[1]):
        #        r_H[j][i] = H[i][j]
        r_H = H.T.copy()

    newm_v = Remesher.elem_data_to_vertex_data_metric(msh, r_H)

    p = 4
    m = Remesher.hessian_to_metric(msh, newm_v, p=p)
    #p = 2; k = 1
    #m = Remesher.indicator_to_metric(msh, newm_v, p=p, k=k)
    #m = Remesher.indicator_to_metric(msh, hessian, p=p, k=k)
    #m = newm_v

    assert numpy.isfinite(m).all()
    for _ in range(2):
        m = Remesher.smooth_metric(msh, m)
    assert numpy.isfinite(m).all()

    if args.debug:
        data["m_opt"] = metric2sizes(m)

    # load the geometric back mesh
    if configDict["files"]["geom"]:
        fname_geom = os.path.join(wd, configDict["files"]["geom"])
        if runData["dim"] == 3:
            bdy = loadCGNS(fname_geom, Mesh32, xy=False, cellDim=2, physDim=3)[0]
        else:
            bdy = loadCGNS(fname_geom, Mesh21, xy=False, cellDim=1, physDim=2)[0]
    else:
        bdy = msh.boundary()[0]

    msh.compute_topology()
    geom = LinearGeometry(msh, bdy)

    if meshingParams["rh"] is not None:
        # Compute the curvature
        geom.compute_curvature()

        # Compute the size in the wall normal direction
        walls = None
        h_n = None

        # Compute the curvature metric
        m_curv = msh.curvature_metric(
            geom,
            meshingParams["rh"],
            meshingParams["beta"],
            1.,
            meshingParams["hmin"],
            h_n,
            walls
        )
        for _ in range(2):
            m_curv = Remesher.smooth_metric(msh, m_curv)

        if args.debug:
            data["m_curv"] = metric2sizes(m_curv)

    else:
        m_curv = None

    if args.step is not None:
        m_implied = msh.implied_metric()
        if args.debug:
            data["m_implied"] = metric2sizes(m_implied)
    else:
        m_implied = None

    m = Remesher.scale_metric(
        msh,
        m,
        meshingParams["hmin"],
        meshingParams["hmax"],
        args.n_elems,
        fixed_m=m_curv,
        implied_m=m_implied,
        step=args.step,
        max_iter=10,
    )

    m = Remesher.apply_metric_gradation(msh, m, meshingParams["beta"], 1., n_iter=10)
    assert numpy.isfinite(m).all()

    m = Remesher.scale_metric(
        msh,
        m,
        meshingParams["hmin"],
        meshingParams["hmax"],
        args.n_elems,
        fixed_m=m_curv,
        implied_m=m_implied,
        step=args.step,
        max_iter=10,
    )

    if args.debug:
        data["m"] = metric2sizes(m)
        eigvals, eigvecs = numpy.linalg.eigh(sym2mat(m))
        aniso = numpy.sqrt(eigvals.max(axis=1) / eigvals.min(axis=1))
        data["aniso"] = aniso.reshape((-1, 1))
        msh.write_vtk(os.path.join(outputFolder, "mesh_in.vtu"), data)
        bdy, bdy_ids = msh.boundary()
        bdy_data = {name: arr[bdy_ids, :] for name, arr in data.items()}
        bdy.write_vtk(os.path.join(outputFolder, "bdy_in.vtu"), bdy_data)

    #msh.clear_volumes()
    msh.clear_vertex_to_vertices()
    #msh.clear_vertex_to_elems()

    # Angle
    maxAngle = geom.max_normal_angle(msh)
    print(f"Max angle with the geometry: {maxAngle:.2f}")
    #There is no geom so maxAngle = 0.
    if configDict["files"]["geom"]:
        maxAngle = 0.
    else:
        maxAngle = min(maxAngle, meshingParams["maxAngle"])
    print(f"Using maxAngle={maxAngle:.2f} for remeshing.")

    params = PyRemesherParams.default()
    params = update_params(params, PyRemeshingStep.Collapse, "max_angle", maxAngle)
    params = update_params(params, PyRemeshingStep.Swap, "max_angle", maxAngle)
    params = update_params(params, PyRemeshingStep.Smooth, "max_angle", maxAngle)
    params = update_params(params, PyRemeshingStep.Split, "min_q_rel_bdy", 0.3)
    params = update_params(params, PyRemeshingStep.Split, "min_q_abs", 0.3) # 0.1 en 2D
    params = update_params(params, PyRemeshingStep.Collapse, "min_q_abs", 0.3) # 0.1 en 2D
    #params = update_params(params, PyRemeshingStep.Swap, "max_l_rel", 1.8)
    #params = update_params(params, PyRemeshingStep.Swap, "min_l_rel", 0.6)

    # Remeshing
    if args.n_threads == 1:
        print(f"Remesh (sequential)")
        remesher = Remesher(msh, geom, m)
        remesher.remesh(
            geom,
            #two_steps=True,
            #num_iter=4,
            #smooth_iter=4,
            #smooth_type="laplacian",
            #collapse_min_q_abs=0.3,
            #split_min_q_abs=0.3,
            #max_angle=maxAngle,
            params=params,
        )
        new_msh = remesher.to_mesh()
    else:
        if HAVE_METIS:
            method = "metis_kway"
        elif HAVE_SCOTCH:
            method = "scotch"
        else:
            method = "hilbert"
        print(f"Remesh ({args.n_threads} threads, {method})")
        remesher = ParallelRemesher(msh, method, args.n_threads)
        new_msh, m, _ = remesher.remesh(
            geom,
            m,
            max_angle=maxAngle,
            n_levels=2,
            collapse_min_q_abs=0.3,
            split_min_q_abs=0.3,
        )
    if args.debug:
        new_msh.write_vtk(os.path.join(outputFolder, "mesh_out.vtu"))
        new_msh.boundary()[0].write_vtk(os.path.join(outputFolder, "bdy_out.vtu"))

    new_msh.compute_face_to_elems()
    #new_msh.check()

    # Interpolate
    # coords = msh.get_coords()
    # elems = msh.get_elems()
    # centers = coords[elems, :].mean(axis=1)
    #msh.compute_vertex_to_elems()
    #msh.compute_volumes()
    state = msh.elem_data_to_vertex_data(state)
    #msh.clear_vertex_to_elems()
    #msh.clear_volumes()

    print("Interpolate (nearest vertex).")
    new_state_vert = msh.interpolate(state, new_msh.get_verts(), tol=1.0, nearest=True)
    new_state = new_msh.vertex_data_to_elem_data(new_state_vert)

    # Export the mesh
    new_fsmesh = TucanosMeshToFSMesh(new_msh, state_names, new_state, names)
    new_fsmesh.ExportMeshHDF5(Filename=args.output_file)

    # Qualities
    #if args.n_threads == 1:
    #    q = remesher.qualities()
    #    l = remesher.lengths()
    #else:
    #    new_msh.compute_edges()
    #    q, l = remesher.qualities_and_lengths(new_msh, m)

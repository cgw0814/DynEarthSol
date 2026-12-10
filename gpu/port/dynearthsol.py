"""dynearthsol.cxx: the main loop.

step() is one @qd.kernel that calls the same functions, in the same order, as the C++ main
loop. Each of them is a @qd.func. Quadrants puts their code into the kernel and runs every
outermost loop on the GPU in parallel, one loop after the other.

Each function could be a kernel of its own, but starting a kernel costs about 12 microseconds.
With 18 per step, a small mesh (3,000 triangles) took 0.23 ms per step instead of 0.06 ms.
"""
import numpy as np
import quadrants as qd

from .bc import BC
from .fields import Fields
from .geometry import Geometry
from .matprops import MatProps
from .output import Output
from .phasechanges import PhaseChanges
from .rheology import Rheology
from .state import RESULT
from .variables import Variables

SLOW_UPDATES_INTERVAL = 10          # dynearthsol.cxx: slow_updates_interval
REBASE_INTERVAL = 10000


@qd.data_oriented
class DynEarthSol(Variables, Geometry, MatProps, Fields, BC, Rheology, Output, PhaseChanges):
    DTLOG = REBASE_INTERVAL // SLOW_UPDATES_INTERVAL + 8

    def __init__(self, s, arch="metal", real="f32"):
        qd.init(arch=getattr(qd, arch), default_fp=getattr(qd, real), default_ip=qd.i32,
                fast_math=False, log_level=qd.ERROR)
        self.R, self.npf = getattr(qd, real), np.float32 if real == "f32" else np.float64
        self.tol = 1e-6 if real == "f32" else 1e-12
        self.max_ln = 80.0 if real == "f32" else 700.0
        self.allocate(s)
        self.set_param(s)
        self.basin_block = arch != "cpu"        # the CPU backend has no thread groups: terrigenous_deposition alone
        self.phase = s.get("phase_change_option", 0) != 0                  # phase_changes
        self.phase_hook = None                                              # set by run.py
        self.phase_nodes = self.phase_elems = np.zeros((0, 6), self.npf)   # step_to_phases, sized in run()
        self.load(s)

    def fits(self, s):
        """Is there room for this state, or must the arrays be made again?"""
        return (s["nnode"] <= self.nn_max and s["nelem"] <= self.ne_max and
                max(len(s["facets_z0"]), len(s["facets_z1"]), len(s["top_elems"]), len(s["top_nodes"])) <= self.nb_max
                and (not self.phases_on_gpu or (len(s["marker_mattype"]) <= self.nm_max
                                                and len(s["grid_dominant"]) <= self.ncell_max)))

    def time(self):
        """Model time in seconds, added up in 64-bit on the CPU."""
        dts = self.dtlog.to_numpy()[:len(self.dt_steps)].astype(np.float64)
        return self.time_ref + float(np.dot(dts, self.dt_steps))

    @qd.kernel
    def prepare(self, nn: qd.i32, ne: qd.i32):
        self.compute_volume_only(ne)
        self.compute_mass(nn, ne)

    @qd.func
    def update_mesh(self, nn, ne, ntop, ntn, nz1):                   # dynearthsol.cxx:773
        self.update_coordinate(nn)
        self.surface_processes(ntop, ntn, nz1, True)
        self.compute_volume(ne)
        self.compute_mass(nn, ne)

    @qd.func
    def before_mesh(self, nn, ne, nz0, nz1):
        if qd.static(self.thermal):
            self.update_temperature(nn, ne)
        self.update_strain_rate(ne)
        self.compute_dvoldt(nn, ne)
        self.compute_edvoldt(ne)
        self.update_stress(ne)
        if qd.static(self.mixed):
            self.NMD_stress(nn, ne)
        self.update_force(nn, ne)
        self.apply_stress_bcs(nz0, nz1)
        self.apply_damping(nn)
        self.update_velocity(nn)
        self.apply_vbcs(nn)

    @qd.func
    def after_mesh(self, nn, ne, avg):
        self.rotate_stress(ne)
        if qd.static(self.averaged):
            self.average_fields(nn, ne, avg)

    @qd.kernel
    def step(self, nn: qd.i32, ne: qd.i32, ntop: qd.i32, ntn: qd.i32, nz0: qd.i32, nz1: qd.i32, avg: qd.i32):  # the main loop
        self.before_mesh(nn, ne, nz0, nz1)
        self.update_mesh(nn, ne, ntop, ntn, nz1)
        self.after_mesh(nn, ne, avg)

    @qd.kernel
    def step_phases(self, nn: qd.i32, ne: qd.i32, ntop: qd.i32, ntn: qd.i32, nz0: qd.i32, nz1: qd.i32, avg: qd.i32,
                    nm: qd.i32, ncell: qd.i32):
        """step() at a step with phase changes made on the GPU (port/phasechanges.py)."""
        self.before_mesh(nn, ne, nz0, nz1)
        self.phase_changes(ne, nm, ntn, ncell)
        self.update_mesh(nn, ne, ntop, ntn, nz1)
        self.after_mesh(nn, ne, avg)

    @qd.kernel
    def step_to_phases(self, nn: qd.i32, ne: qd.i32, nz0: qd.i32, nz1: qd.i32,
                       nodes: qd.types.ndarray(ndim=2), elems: qd.types.ndarray(ndim=2)):
        """step() at a step with phase changes, up to them (dynearthsol.cxx:1215): what
        phase_changes() reads goes to nodes (x, z, T) and elems (stress), each as reference and change."""
        self.before_mesh(nn, ne, nz0, nz1)
        for n in range(nn):
            for d in qd.static(range(2)):
                nodes[n, 2 * d], nodes[n, 2 * d + 1] = self.coord_h[n][d], self.coord_l[n][d]
            nodes[n, 4], nodes[n, 5] = self.temperature_h[n], self.temperature_l[n]
        for e in range(ne):
            for c in qd.static(range(3)):
                elems[e, 2 * c], elems[e, 2 * c + 1] = self.stress_h[e][c], self.stress_l[e][c]

    @qd.kernel
    def step_from_phases(self, nn: qd.i32, ne: qd.i32, ntop: qd.i32, ntn: qd.i32, nz1: qd.i32, avg: qd.i32):
        """The rest of that step, with the rocks the phase changes left (set_rocks)."""
        self.update_mesh(nn, ne, ntop, ntn, nz1)
        self.after_mesh(nn, ne, avg)

    @qd.kernel
    def set_rocks_kernel(self, n: qd.i32, idx: qd.types.ndarray(ndim=1), share: qd.types.ndarray(ndim=2),
                         props: qd.types.ndarray(ndim=2)):
        for i in range(n):
            e = idx[i]
            for m in range(self.nmat):
                self.markers[e, m] = share[i, m]
            self.bulkm[e], self.shearm[e], self.phi[e] = props[i, 0], props[i, 1], props[i, 2]
            self.cp[e], self.k[e] = props[i, 3], props[i, 4]

    def phase_changes_through_des(self):
        """phase_changes() of DynEarthSol at this step, through phase_hook (run.py): send the
        coordinates, temperature and stress in 64-bit, and take the marker counts that changed."""
        if self.phase_hook is None:
            raise SystemExit("phase changes need DynEarthSol: run the model with run.py")
        nd, el = self.phase_nodes.astype(np.float64), self.phase_elems.astype(np.float64)
        coord = np.stack([nd[:, 0] + nd[:, 1], nd[:, 2] + nd[:, 3]], axis=1)
        stress = el[:, 0::2] + el[:, 1::2]
        rows = self.phase_hook(self.steps + 1, self.time() + float(self.dt[None]), coord, nd[:, 4] + nd[:, 5], stress)
        if len(rows):
            share, props = self.rock_properties(rows[:, 1:].astype(np.float64))
            self.set_rocks_kernel(len(rows), np.ascontiguousarray(rows[:, 0], np.int32),
                                  np.ascontiguousarray(share, self.npf), np.ascontiguousarray(props, self.npf))

    @qd.kernel
    def isostasy_round(self, nn: qd.i32, ne: qd.i32, ntop: qd.i32, ntn: qd.i32, nz0: qd.i32, nz1: qd.i32):
        """One round of the loop in isostasy_adjustment, dynearthsol.cxx:850."""
        self.update_strain_rate(ne)
        self.compute_dvoldt(nn, ne)
        self.compute_edvoldt(ne)
        self.update_stress(ne)
        self.update_force(nn, ne)
        self.apply_stress_bcs(nz0, nz1)
        self.apply_damping(nn)
        self.update_velocity(nn)
        for n in range(nn):                                     # movement is vertical only
            self.vel[n][0] = 0.0
            if qd.static(not self.p_has_winkler_foundation):
                if self.bcflag[n] & 16:
                    self.vel[n][1] = 0.0
        self.update_coordinate(nn)
        self.surface_processes(ntop, ntn, nz1, False)            # no deposition: steps is 0
        self.surface_plstrain_diffusion(ntop)                   # in every round, because steps is 0
        self.compute_volume(ne)
        self.compute_mass(nn, ne)

    def update_dt(self):
        if len(self.dt_steps) == self.DTLOG:
            self.fold_time()
        self.compute_dt(self.ne, len(self.dt_steps))
        self.dt_steps.append(0)

    def fold_time(self):
        self.time_ref, self.dt_steps = self.time(), [0]
        self.dtlog[0] = self.dt[None]

    def run(self, nsteps, t_stop=np.inf):
        """Up to nsteps steps. Stops a little before the model time t_stop."""
        done = 0
        while done < nsteps:
            n = min(nsteps - done, 500)
            if np.isfinite(t_stop):
                n = min(n, int(0.99 * (t_stop - self.time()) / self.dt[None]))
                if n < 10:
                    break
            for _ in range(n):
                avg = 0                                         # averaged fields: see port/output.py
                if self.averaged:
                    if (self.steps + 1) % self.avg_q == 1:
                        avg, self.avg_on = 1, True
                    elif self.avg_on:
                        avg = 2
                if self.phases_on_gpu and (self.steps + 1) % SLOW_UPDATES_INTERVAL == 0:   # dynearthsol.cxx:1213
                    self.step_phases(self.nn, self.ne, self.ntop, self.ntn, self.nz0, self.nz1, avg, self.nm, self.ncell)
                elif self.phase and (self.steps + 1) % SLOW_UPDATES_INTERVAL == 0:
                    if len(self.phase_nodes) != self.nn or len(self.phase_elems) != self.ne:   # copied whole each time
                        self.phase_nodes = np.zeros((self.nn, 6), self.npf)
                        self.phase_elems = np.zeros((self.ne, 6), self.npf)
                    self.step_to_phases(self.nn, self.ne, self.nz0, self.nz1, self.phase_nodes, self.phase_elems)
                    self.phase_changes_through_des()
                    self.step_from_phases(self.nn, self.ne, self.ntop, self.ntn, self.nz1, avg)
                else:
                    self.step(self.nn, self.ne, self.ntop, self.ntn, self.nz0, self.nz1, avg)
                done += 1
                self.steps += 1
                self.dt_steps[-1] += 1                          # time += dt
                if avg == 1:
                    self.avg_time0 = self.time()                # the time after the window's first step
                if self.steps % SLOW_UPDATES_INTERVAL == 0:
                    self.update_dt()
                if done % REBASE_INTERVAL == 0:
                    self.rebase()
        qd.sync()
        return done

    def isostasy_adjustment(self, rounds):
        for i in range(rounds):
            self.isostasy_round(self.nn, self.ne, self.ntop, self.ntn, self.nz0, self.nz1)
            if (i + 1) % REBASE_INTERVAL == 0:
                self.rebase()
        qd.sync()

    def result(self):
        r = {k: self.get(k) for k in RESULT}
        if self.averaged:
            r.update(self.averages())
        if self.phases_on_gpu:                                          # gpu_bridge.hpp receive_phases
            r["phases"] = (self.m_mt.to_numpy()[:self.nm], self.counts.to_numpy()[:self.ne],
                           self.dominant.to_numpy()[:self.ncell])
        return r

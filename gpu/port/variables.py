"""All arrays on the GPU (struct Variables in parameters.hpp) and the numbers of the model.

Apple GPUs have no 64-bit numbers. A 32-bit number has about 7 digits, and one step moves a
node by millimetres, which is lost when added to a coordinate of 400 km. So coordinates,
temperature, stress, strain, plastic strain and erosion are stored as two arrays:

    name_h   a fixed reference
    name_l   the change since then, which is small and so keeps its digits

Kernels add only to name_l. rebase() moves the changes into the reference on the CPU, in
64-bit, now and then.
"""
import numpy as np
import quadrants as qd

# name: (numbers per entry, one entry per "n"ode, "e"lement or "s"urface facet)
SPLIT = {"coord": (2, "n"), "temperature": (1, "n"), "stress": (3, "e"), "strain": (3, "e"), "plstrain": (1, "e"),
         "dhacc": (1, "n"), "edvacc_surf": (1, "s")}
WHERE = {"vel": "n", "dvol": "e"} | {k: v[1] for k, v in SPLIT.items()}
MAXWELL, EP, EVP = 3, 5, 7          # matprops.hpp: rh_maxwell, rh_ep, rh_evp (rh_elastic is 1)


class Variables:
    def allocate(self, s):
        """Make the arrays, with room for a mesh 25% larger, so that most remeshes fit."""
        R, I = self.R, qd.i32
        n = self.nn_max = int(s["nnode"] * 1.25) + 16
        e = self.ne_max = int(s["nelem"] * 1.25) + 16
        nmat = self.nmat = s["rho0"].size
        b = self.nb_max = int(max(len(s[k]) for k in ("facets_z0", "facets_z1", "top_elems", "top_nodes")) * 1.5) + 64

        def field(shape, k=1, dtype=R):
            return qd.field(dtype, shape) if k == 1 else qd.Vector.field(k, dtype, shape)

        for name, (k, where) in SPLIT.items():
            size = {"n": n, "e": e, "s": b}[where]
            setattr(self, name + "_h", field(size, k))
            setattr(self, name + "_l", field(size, k))
        # nodes
        self.vel, self.force = field(n, 2), field(n, 2)
        self.bcflag = field(n, dtype=I)
        self.volume_n, self.mass, self.tmass, self.ntmp = field(n), field(n), field(n), field(n)
        # elements
        self.connectivity = field(e, 3, I)
        self.volume, self.dvol = field(e), field(e)         # dvol is volume / volume_old - 1
        self.strain_rate = field(e, 3)                      # xx, zz, xz
        self.edvoldt, self.dpressure, self.etmp = field(e), field(e), field(e)
        self.radiogenic_source = field(e)
        self.ttmp = field(e, 3)                             # tmp_result of update_temperature
        self.ftmp = qd.Matrix.field(3, 2, R, e)             # tmp_result of update_force
        self.bulkm, self.shearm, self.phi, self.cp, self.k = (field(e) for _ in range(5))
        self.markers = field((e, nmat))                     # share of each rock type in the element
        self.is_top = field(e, dtype=I)
        self.top_elems = field(b, dtype=I)
        # boundary facets: element, first node, second node
        self.facets_z0, self.facets_z1 = field(b, 3, I), field(b, 3, I)
        # the pressure force of each z0 and z1 facet on each of its nodes, and the nodes of those sides
        # with their facets (-1: none), which add it in a fixed order (BC.add_pressure)
        self.nbn = 2 * b
        self.pressure_z0, self.pressure_z1 = field(b, 2), field(b, 2)
        self.bnode_z0, self.bnode_z1 = field(self.nbn, dtype=I), field(self.nbn, dtype=I)
        self.bfacet_z0, self.bfacet_z1 = field(self.nbn, 2, I), field(self.nbn, 2, I)
        # phase changes on the GPU (port/phasechanges.py): the markers' element, barycentric coordinates,
        # material and serpentinization-grid cell; the materials' marker counts per element; the grid's
        # wet-crust-dominant cells and those with one below; and the rules by source material
        self.phases_on_gpu = bool(s.get("phases_on_gpu", 0))
        if self.phases_on_gpu:
            nm = self.nm_max = int(len(s["marker_mattype"]) * 1.25) + 16
            self.ncell_max = max(len(s["grid_dominant"]), 1)
            self.m_elem, self.m_mt, self.m_cell = field(nm, dtype=I), field(nm, dtype=I), field(nm, dtype=I)
            self.m_eta = field(nm, 3)
            self.counts, self.changed = field((e, nmat), dtype=I), field(e, dtype=I)
            self.dominant, self.below = field(self.ncell_max, dtype=I), field(self.ncell_max, dtype=I)
            self.rule_kind, self.rule_to, self.wet_crust = (field(nmat, dtype=I) for _ in range(3))
        # surface nodes from left to right, the segments between them, and their height change in this step
        self.top_nodes = field(b, dtype=I)
        self.seg_dx, self.seg_slope, self.dh = field(b), field(b), field(b)
        self.dh_n = field(n)                                # the same for all nodes, 0 below the surface
        # surface_process_option 102: x and water depth of the surface nodes, and the sediment added so far
        self.top_x, self.top_depth, self.dh_tmp = field(b), field(b), field(b)
        # how the speeds of the left and right wall change with time, see set_vbc_periods
        self.vbc_n = max(len(s["vbc_period_x0_time"]), len(s["vbc_period_x1_time"]))
        self.vbc_t, self.vbc_r, self.vbc_slope = (field((2, self.vbc_n)) for _ in range(3))
        self.vbc_now, self.vbc_ratio = field(()), field(2)
        # support: the elements around each node, and which corner the node is
        self.sup_idx, self.sup_el, self.sup_loc = field(n + 1, dtype=I), field(3 * e, dtype=I), field(3 * e, dtype=I)
        # single numbers
        self.dt, self.minl, self.maxdh = field(()), field(()), field(())
        self.dtlog = field(self.DTLOG)
        self.nyield, self.niter, self.nfail = (field((), dtype=I) for _ in range(3))
        # averaged fields (port/output.py): the window's start and sums, and this step's plastic strain
        self.avg_q = int(s.get("average_interval", 0))
        self.averaged = self.avg_q > 1
        self.avg_on, self.avg_time0 = False, 0.0
        if self.averaged:
            self.avg_coord0_h, self.avg_coord0_l = field(n, 2), field(n, 2)
            self.avg_strain0_h, self.avg_strain0_l = field(e, 3), field(e, 3)
            self.avg_stress, self.avg_dpls, self.delta_plstrain = field(e, 3), field(e), field(e)

    def fill(self, f, a):
        """Copy the NumPy array a into the first part of the field f."""
        dtype = np.int32 if a.dtype == np.int32 else self.npf
        b = np.zeros(f.shape + ((f.n,) if hasattr(f, "n") else ()), dtype)
        b[:len(a)] = a.reshape((len(a),) + b.shape[1:])
        f.from_numpy(b)

    def set_split(self, name, a):
        h = a.astype(self.npf)
        self.fill(getattr(self, name + "_h"), h)
        self.fill(getattr(self, name + "_l"), a - h.astype(np.float64))

    def get(self, name):
        """The array as 64-bit NumPy."""
        n = {"n": self.nn, "e": self.ne, "s": self.nz1}[WHERE[name]]
        g = lambda f: f.to_numpy()[:n].astype(np.float64)
        return g(getattr(self, name + "_h")) + g(getattr(self, name + "_l")) if name in SPLIT else g(getattr(self, name))

    def averages(self):
        """The averaging window, as 64-bit NumPy, for gpu_bridge.hpp."""
        g = lambda f, n: f.to_numpy()[:n].astype(np.float64)
        return {"avg_time0": self.avg_time0, "avg_on": self.avg_on,
                "avg_coord0": g(self.avg_coord0_h, self.nn) + g(self.avg_coord0_l, self.nn),
                "avg_strain0": g(self.avg_strain0_h, self.ne) + g(self.avg_strain0_l, self.ne),
                "avg_stress": g(self.avg_stress, self.ne), "avg_dpls": g(self.avg_dpls, self.ne)}

    def rebase(self):
        for name in SPLIT:
            self.set_split(name, self.get(name))
        self.set_vbc_periods()

    def set_vbc_periods(self):
        """The tables bc.vbc_period_*. Their times are stored relative to the model time now, because
        32-bit seconds since the start of the model would be too coarse."""
        t, r, slope = np.full((2, self.vbc_n), 1e30), np.zeros((2, self.vbc_n)), np.zeros((2, self.vbc_n))
        for w, (time, ratio) in enumerate(self.vbc_periods):
            t[w, :len(time)], r[w, :len(time)] = time - self.time(), ratio
            dt = np.diff(time)
            slope[w, :len(dt)] = np.divide(np.diff(ratio), dt, out=np.zeros(len(dt)), where=dt > 0)
        for f, a in ((self.vbc_t, t), (self.vbc_r, r), (self.vbc_slope, slope)):
            f.from_numpy(a.astype(self.npf))
        self.vbc_now[None] = 0

    def load(self, s):
        """Copy a state from DynEarthSol to the GPU."""
        self.nn, self.ne = s["nnode"], s["nelem"]
        self.ntop, self.nz0, self.nz1 = len(s["top_elems"]), len(s["facets_z0"]), len(s["facets_z1"])
        self.ntn = len(s["top_nodes"])
        for name in SPLIT:
            self.set_split(name, s[name])
        for name in ("vel", "bcflag", "connectivity", "dvol", "radiogenic_source"):
            self.fill(getattr(self, name), s[name])
        for name in ("top_elems", "facets_z0", "facets_z1", "top_nodes"):
            self.fill(getattr(self, name), s[name])
        for side in ("z0", "z1"):
            nodes, facets = node_facets(s["facets_" + side], self.nbn)
            getattr(self, "bnode_" + side).from_numpy(nodes)
            getattr(self, "bfacet_" + side).from_numpy(facets)
        self.dh_n.fill(0)
        top = np.zeros(self.ne, np.int32)
        top[s["top_elems"]] = 1
        self.fill(self.is_top, top)
        # rock properties of each element, from its markers (matprops.cxx: refresh_elem_cache)
        if self.phases_on_gpu:
            self.nm, self.ncell = len(s["marker_mattype"]), len(s["grid_dominant"])
            for name, key in (("m_elem", "marker_elem"), ("m_eta", "marker_eta"), ("m_mt", "marker_mattype"),
                              ("m_cell", "marker_cell"), ("dominant", "grid_dominant"), ("rule_kind", "rule_kind"),
                              ("rule_to", "rule_to"), ("wet_crust", "wet_crust")):
                self.fill(getattr(self, name), s[key])
            self.fill(self.counts, s["elemmarkers"])
            self.changed.fill(0)
        self.rock = {k: s[k] for k in ("bulk_modulus", "shear_modulus", "porosity", "heat_capacity", "therm_cond")}
        share, props = self.rock_properties(s["elemmarkers"])
        self.fill(self.markers, share)
        for name, a in zip(("bulkm", "shearm", "phi", "cp", "k"), props.T):
            self.fill(getattr(self, name), a)
        # support
        flat = s["connectivity"].ravel()
        order = np.argsort(flat, kind="stable")
        self.fill(self.sup_idx, np.concatenate([[0], np.cumsum(np.bincount(flat, minlength=self.nn))]).astype(np.int32))
        self.fill(self.sup_el, (order // 3).astype(np.int32))
        self.fill(self.sup_loc, (order % 3).astype(np.int32))
        self.steps, self.time_ref = int(s["steps"]), s["time"]
        self.dt[None] = self.dtlog[0] = s["dt"]
        self.dt_steps = [0]
        self.set_vbc_periods()
        if self.averaged:
            # a window is open if DynEarthSol has buffers for this mesh (none before the first window)
            self.avg_time0 = s["avg_time0"]
            self.avg_on = len(s["avg_coord0"]) == self.nn and len(s["avg_stress"]) == self.ne
            if self.avg_on:
                self.set_split("avg_coord0", s["avg_coord0"])
                self.set_split("avg_strain0", s["avg_strain0"])
                self.fill(self.avg_stress, s["avg_stress"])
                self.fill(self.avg_dpls, s["avg_dpls"])
        self.prepare(self.nn, self.ne)

    def rock_properties(self, counts):
        """refresh_elem_cache (matprops.cxx:313) for elements with these marker counts: the share of each
        rock type, and bulk and shear modulus, porosity, heat capacity and conductivity."""
        share = counts / counts.sum(axis=1, keepdims=True)
        r = self.rock
        props = np.stack([1 / (share @ (1 / r["bulk_modulus"])), 1 / (share @ (1 / r["shear_modulus"])),
                          share @ r["porosity"], share @ r["heat_capacity"], share @ r["therm_cond"]], axis=1)
        return share, props

    def set_param(self, s):
        """Numbers that stay the same for the whole run. They become constants in the kernels."""
        for k, v in s.items():
            if isinstance(v, float):
                setattr(self, "p_" + k, v)
        self.rheol = int(s["rheol_type"])
        if self.phases_on_gpu:                                          # port/phasechanges.py
            self.serpentinize = bool(s["serpentinize"])
            self.wet_crust_steps, self.grid_levels = int(s["wet_crust_steps"]), int(s["grid_levels"])
            self.mantle_mt, self.serpentinite_mt = int(s["mattype_mantle"]), int(s["mattype_serpentinite"])
        self.thermal = bool(s["has_thermal_diffusion"])
        self.mixed = bool(s["is_using_mixed_stress"])
        self.erosion = s["surface_process_option"] in (1, 102)       # 102 = 1 plus sedimentation in basins
        self.deposition = s["surface_process_option"] == 102
        self.vbc_periods = [(s[f"vbc_period_{w}_time"], s[f"vbc_period_{w}_ratio"]) for w in ("x0", "x1")]
        self.vbc_changes = any((ratio != 1).any() for _, ratio in self.vbc_periods)
        self.pseudo_speed = s["max_vbc_val"] * s["inertial_scaling"]
        self.dt_maxwell = 0.5 * s["visc_min"] / s["shear_modulus"].max()
        m = {k: [float(x) for x in s[k]] for k in (
            "rho0", "alpha", "pls0", "pls1", "cohesion0", "cohesion1", "friction_angle0", "friction_angle1",
            "dilation_angle0", "dilation_angle1", "visc_activation_energy", "visc_activation_volume",
            "bulk_modulus", "shear_modulus", "porosity", "heat_capacity", "therm_cond")}
        # parts of the creep law that depend only on the rock (end of MatProps::MatProps)
        n, A = s["visc_exponent"], s["visc_coefficient"]
        m["visc_pow"] = [float(x) for x in 1 / n - 1]
        m["visc_nR"] = [float(x) for x in n * 8.3144]
        m["visc_log"] = [float(x) for x in np.log(0.25e6) - np.log(0.75 * A) / n]
        self.mat = m



def node_facets(facets, size):
    """The nodes of a side's facets (element, node, node), and for each node its facets in
    ascending order, both padded with -1 to size. In 2D a node has at most two facets on a side."""
    nodes = np.full(size, -1, np.int32)
    out = np.full((size, 2), -1, np.int32)
    if len(facets):
        node = np.concatenate([facets[:, 1], facets[:, 2]])
        facet = np.concatenate([np.arange(len(facets)), np.arange(len(facets))]).astype(np.int32)
        order = np.lexsort((facet, node))
        node, facet = node[order], facet[order]
        first = np.r_[True, node[1:] != node[:-1]]
        k = np.cumsum(first) - 1                            # which node of the side
        slot = np.arange(len(node)) - np.flatnonzero(first)[k]
        if slot.max() > 1:
            raise ValueError("a boundary node with more than two facets on one side")
        nodes[:k[-1] + 1] = node[first]
        out[k, slot] = facet
    return nodes, out

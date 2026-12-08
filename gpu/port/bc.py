"""bc.cxx: boundary velocities and pressures, erosion, and the surface triangles."""
import quadrants as qd


class BC:
    @qd.func
    def side_wall_normal_vbc(self):                     # bc.cxx:285, interp1 in utils.hpp:269
        """Wall speeds that change with time: the number from the table vbc_period_* for this step."""
        for _ in range(1):
            t = self.vbc_now[None] + self.dt[None]              # time since the last set_vbc_periods
            self.vbc_now[None] = t
            for w in range(2):
                r = self.vbc_r[w, 0]
                for i in range(self.vbc_n):
                    if t >= self.vbc_t[w, i]:
                        r = self.vbc_r[w, i] + self.vbc_slope[w, i] * (t - self.vbc_t[w, i])
                self.vbc_ratio[w] = r

    @qd.func
    def apply_vbcs(self, nn):                           # bc.cxx:317
        if qd.static(self.vbc_changes):
            self.side_wall_normal_vbc()
        for n in range(nn):
            b, v = self.bcflag[n], self.vel[n]
            if b & 1:                                           # left wall, type 1 or 3
                v[0] = self.p_vbc_val_x0
                if qd.static(self.vbc_changes):
                    v[0] *= self.vbc_ratio[0]
                if qd.static(self.p_vbc_x0 == 3):
                    v[1] = 0.0
            if b & 2:                                           # right wall, type 1 or 3
                v[0] = self.p_vbc_val_x1
                if qd.static(self.vbc_changes):
                    v[0] *= self.vbc_ratio[1]
                if qd.static(self.p_vbc_x1 == 3):
                    v[1] = 0.0
            if b & 16:                                          # bottom, type 0, 1 or 3
                if qd.static(self.p_vbc_z0 == 3):
                    v[0] = 0.0
                if qd.static(self.p_vbc_z0 != 0):
                    v[1] = self.p_vbc_val_z0
            if b & 32:                                          # surface, type 0, 1 or 3
                if qd.static(self.p_vbc_z1 == 3):
                    v[0] = 0.0
                if qd.static(self.p_vbc_z1 != 0):
                    v[1] = self.p_vbc_val_z1
            self.vel[n] = v

    @qd.func
    def push(self, f, p):
        """The force of the pressure p on a boundary facet (element, node, node) on each of its nodes."""
        a, b = f[1], f[2]
        d = (self.coord_h[b] - self.coord_h[a]) + (self.coord_l[b] - self.coord_l[a])
        return 0.5 * p * qd.Vector([d[1], -d[0]])               # p times the outward normal, shared by 2 nodes

    @qd.func
    def add_pressure(self, nodes: qd.template(), facets: qd.template(), pressure: qd.template()):
        """Subtract the facet forces from the force of each node of a side, facet by facet in
        ascending order. Atomic adds from the facets would sum them in a different order each run."""
        for k in range(self.nbn):
            n = nodes[k]
            if n >= 0:
                f = self.force[n]
                for j in qd.static(range(2)):
                    if facets[k][j] >= 0:
                        f -= pressure[facets[k][j]]
                self.force[n] = f

    @qd.func
    def zcenter_above(self, f, z0):
        a, b = f[1], f[2]
        return 0.5 * ((self.coord_h[a][1] - z0) + (self.coord_h[b][1] - z0) + (self.coord_l[a][1] + self.coord_l[b][1]))

    @qd.func
    def winkler_foundation(self, nz0):                  # bc.cxx:740, the bottom in apply_stress_bcs
        for i in range(nz0):
            f = self.facets_z0[i]
            p = self.p_compensation_pressure - ((self.rho(f[0]) + self.p_winkler_delta_rho) * self.p_gravity
                                                * self.zcenter_above(f, -self.p_zlength))
            self.pressure_z0[i] = self.push(f, p)
        self.add_pressure(self.bnode_z0, self.bfacet_z0, self.pressure_z0)

    @qd.func
    def water_loading(self, nz1):                       # bc.cxx:740, the surface in apply_stress_bcs
        for i in range(nz1):
            f = self.facets_z1[i]
            depth = -self.zcenter_above(f, self.p_surf_base_level)
            self.pressure_z1[i] = self.push(f, self.p_sea_water_density * self.p_gravity * qd.max(depth, 0.0))
        self.add_pressure(self.bnode_z1, self.bfacet_z1, self.pressure_z1)

    @qd.func
    def apply_stress_bcs(self, nz0, nz1):                       # bc.cxx:740
        if qd.static(self.p_gravity != 0 and self.p_vbc_z0 == 0 and self.p_has_winkler_foundation):
            self.winkler_foundation(nz0)
        if qd.static(self.p_gravity != 0 and self.p_vbc_z1 == 0 and self.p_has_water_loading):
            self.water_loading(nz1)

    @qd.func
    def simple_diffusion(self, ntn):                            # bc.cxx:1003, the 2D part
        """Erosion and sedimentation: the surface height spreads out like heat."""
        for i in range(ntn - 1):
            a, b = self.top_nodes[i], self.top_nodes[i + 1]
            d = (self.coord_h[b] - self.coord_h[a]) + (self.coord_l[b] - self.coord_l[a])
            self.seg_dx[i] = qd.abs(d[0])
            self.seg_slope[i] = d[1] / qd.abs(d[0])
        for i in range(ntn):
            n, total_dx, total_slope = self.top_nodes[i], 0.0, 0.0
            if i > 0:
                total_dx += self.seg_dx[i - 1]
                total_slope += self.seg_slope[i - 1]
            if i < ntn - 1:
                total_dx += self.seg_dx[i]
                total_slope -= self.seg_slope[i]
            conv = self.p_surface_diffusivity * self.dt[None] * total_slope / total_dx
            land = (self.coord_h[n][1] - self.p_surf_base_level) + self.coord_l[n][1] > 0
            if land and conv > 0:
                conv *= self.p_surf_diff_ratio_terrig
            elif not land and conv < 0:
                conv *= self.p_surf_diff_ratio_marine
            self.dh[i] = -conv

    @qd.func
    def apply_surface_dh(self, ntn, nz1):                       # bc.cxx:1868
        for i in range(ntn):
            n = self.top_nodes[i]
            self.coord_l[n][1] += self.dh[i]
            self.dhacc_l[n] += self.dh[i]
            self.dh_n[n] = self.dh[i]
        for i in range(nz1):
            a, b = self.facets_z1[i][1], self.facets_z1[i][2]
            base = qd.abs((self.coord_h[a][0] - self.coord_h[b][0]) + (self.coord_l[a][0] - self.coord_l[b][0]))
            self.edvacc_surf_l[i] += 0.5 * (self.dh_n[a] + self.dh_n[b]) * base
        self.maxdh[None] = 0.0
        for i in range(ntn):
            qd.atomic_max(self.maxdh[None], qd.abs(self.dh[i]))

    @qd.func
    def surface_processes(self, ntop, ntn, nz1, deposit: qd.template()):   # bc.cxx:1945, without the marker part
        """deposit: False in the isostasy adjustment, where DynEarthSol's step count is still 0."""
        if qd.static(self.erosion):
            self.simple_diffusion(ntn)                          # compute_surface_dh, bc.cxx:1824
            if qd.static(self.deposition and deposit):          # surface_process_option 102
                self.terrigenous_deposition(ntn)
                if qd.static(self.p_hemipelagic_sedimentation_rate > 0 or self.p_pelagic_sedimentation_rate > 0):
                    self.hemipelagic_deposition(ntn)
            self.apply_surface_dh(ntn, nz1)
        self.correct_surface_element(ntop)

    # ---- surface_process_option 102: sediment from the sides fills the basins below sea level ----

    @qd.func
    def surface_depth(self, i):
        """Water depth at surface node i: surf_base_level minus its height (negative on land)."""
        n = self.top_nodes[i]
        return (self.p_surf_base_level - self.coord_h[n][1]) - self.coord_l[n][1]

    @qd.func
    def find_basin(self, ntn, side):                            # bc.cxx:1542
        """The first and last surface node under water of the basin next to the coast nearest the
        left (side 0) or right (side 1) end, from depth_tmp. Writes -1 if there is none."""
        b0, b1, found = -1, -1, False
        if side == 0:
            for i in range(ntn - 1):
                if not found and self.depth_tmp[i] * self.depth_tmp[i + 1] <= 0.0 and self.depth_tmp[i] < 0.0:
                    b0 = i + 1
                    # DynEarthSol goes on to j = ntn - 1 and then reads past the end; stop before that
                    for j in range(i + 1, ntn - 1):
                        if self.depth_tmp[j] * self.depth_tmp[j + 1] <= 0.0:
                            if self.depth_tmp[j + 1] < 0.0:
                                b1 = j
                                found = True
                            break
        else:
            for k in range(ntn - 1):
                i = ntn - 2 - k
                if not found and self.depth_tmp[i] * self.depth_tmp[i + 1] <= 0.0 and self.depth_tmp[i + 1] < 0.0:
                    b1 = i
                    for m in range(i):
                        j = i - 1 - m
                        if self.depth_tmp[j] * self.depth_tmp[j + 1] <= 0.0:
                            if self.depth_tmp[j] < 0.0:
                                b0 = j + 1
                                found = True
                            break
        self.basin[0] = b0
        self.basin[1] = b1

    @qd.func
    def terrigenous_diffusion(self, nb, side, dt_cycle):        # bc.cxx:1495
        """Sediment brought in from one side spreads into the basin; less of it in deep water."""
        s0, c0, c1 = self.p_terrig_sediment_area, self.p_terrig_sediment_diffusivity, self.p_terrig_depth_coefficient
        coeff = dt_cycle * c0
        for i in range(nb + 1):
            self.b_slope[i] = -(self.b_depth[i + 1] - self.b_depth[i]) / (self.b_x[i + 1] - self.b_x[i])
        if side == 0:
            self.b_slope[0] = -s0 / c0
        else:
            self.b_slope[nb] = s0 / c0
        for i in range(nb):
            self.b_dh[i] = coeff * qd.exp(-c1 * self.b_depth[i + 1]) * (self.b_slope[i + 1] - self.b_slope[i]) / self.b_dx[i]
        if nb > 1:
            if side == 0:
                self.b_dh[nb - 1] = 0.0
            else:
                self.b_dh[0] = 0.0
        for i in range(nb):
            if self.b_dh[i] < 0.0:                              # only deposition
                self.b_dh[i] = 0.0
            elif self.b_dh[i] > self.b_depth[i + 1]:            # not above sea level
                self.b_dh[i] = self.b_depth[i + 1] + 1e-2

    @qd.func
    def terrigenous_deposition(self, ntn):                      # bc.cxx:1632
        """Adds to dh. This runs on one GPU thread, node after node, as it does in DynEarthSol
        (where it is not parallel either): it looks for a basin, fills it, and looks again."""
        iterations = 10
        for _ in range(1):                                      # one thread; the loops inside run in order
            max_depth, min_depth = 0.0, 0.0
            for i in range(ntn):
                self.dh_tmp[i] = 0.0
                d = self.surface_depth(i)
                self.top_depth[i] = d
                max_depth = qd.max(max_depth, d)
                min_depth = qd.min(min_depth, d)
            if max_depth * min_depth < 0.0:                     # there is land and sea
                for side in range(2):
                    dt_next = 0.0
                    itry = 0
                    while True:
                        for j in range(ntn):
                            self.depth_tmp[j] = self.top_depth[j] - self.dh_tmp[j]
                        self.find_basin(ntn, side)
                        b0, b1 = self.basin[0], self.basin[1]
                        if b0 == -1 or b1 == -1:                # no room for sediment
                            break
                        itry += 1
                        nb = b1 - b0 + 1
                        dt_cycle = self.dt[None] / iterations
                        if dt_next > 0.0:
                            dt_cycle = dt_next
                            dt_next = 0.0
                        area_ref = self.p_terrig_sediment_area * dt_cycle
                        for j in range(nb + 2):                 # the basin and one node on each side
                            k = b0 + j - 1
                            n = self.top_nodes[k]
                            self.b_x[j] = self.coord_h[n][0] + self.coord_l[n][0]
                            self.b_depth[j] = self.depth_tmp[k]
                        area = 0.0
                        for j in range(nb):
                            self.b_dx[j] = qd.abs(self.b_x[j + 2] - self.b_x[j]) / 2.0
                            area += self.b_dx[j] * (self.b_depth[j + 1] + 1e-2)
                        if area <= area_ref:                    # the basin is full: fill it to the top
                            itry -= 1
                            dt_next = dt_cycle * (1.0 - area / area_ref)
                            for j in range(nb):
                                self.b_dh[j] = self.b_depth[j + 1] + 1e-2
                        else:
                            self.terrigenous_diffusion(nb, side, dt_cycle)
                        for j in range(nb):
                            self.dh_tmp[b0 + j] += self.b_dh[j]
                        if itry >= iterations:
                            break
                    if itry == 0:                               # as in DynEarthSol: then the other side is not tried
                        break
                for i in range(ntn):
                    self.dh[i] += self.dh_tmp[i]

    @qd.func
    def hemipelagic_deposition(self, ntn):                      # bc.cxx:1590
        """Slow sedimentation from the water, most at a certain depth (Emmerich et al., 2009)."""
        for i in range(ntn):
            depth = self.surface_depth(i)
            if depth > 0.0:
                a = (depth - self.p_hemipelagic_max_depth) / self.p_hemipelagic_width
                b = depth / self.p_pelagic_increasing_width
                self.dh[i] += self.dt[None] * (self.p_hemipelagic_sedimentation_rate * qd.exp(-a * a)
                                               + self.p_pelagic_sedimentation_rate * (1.0 - qd.exp(-b * b)))

    @qd.func
    def correct_surface_element(self, ntop):            # bc.cxx:1770
        for i in range(ntop):
            e = self.top_elems[i]
            g = self.growth(self.connectivity[e], self.dt[None])
            if g >= 0:
                q = -g / (1.0 + g)                              # 1 / (1 + g) - 1
                self.stress_l[e] += q * (self.stress_h[e] + self.stress_l[e])
                self.strain_l[e] += q * (self.strain_h[e] + self.strain_l[e])
                self.plstrain_l[e] += q * (self.plstrain_h[e] + self.plstrain_l[e])

    @qd.func
    def surface_plstrain_diffusion(self, ntop):         # bc.cxx:1749
        for i in range(ntop):
            e = self.top_elems[i]
            rate = 0.69314718056 / (1.0e2 * 365.2422 * 86400.0)
            self.plstrain_l[e] -= (self.plstrain_h[e] + self.plstrain_l[e]) * (rate * self.dt[None])

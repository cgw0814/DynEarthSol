"""bc.cxx: boundary velocities and pressures, erosion, and the surface triangles."""
import quadrants as qd

BASIN_BLOCK = 1024     # threads that fill the basins together: the most in one Metal threadgroup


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
                if qd.static(self.basin_block):
                    self.terrigenous_deposition_block(ntn)
                if qd.static(self.p_hemipelagic_sedimentation_rate > 0 or self.p_pelagic_sedimentation_rate > 0):
                    self.hemipelagic_deposition(ntn)
            self.apply_surface_dh(ntn, nz1)
            self.correct_surface_element(ntop)              # without a surface process only at marker steps, on the CPU

    # ---- surface_process_option 102: sediment from the sides fills the basins below sea level ----

    @qd.func
    def surface_depth(self, i):
        """Water depth at surface node i: surf_base_level minus its height (negative on land)."""
        n = self.top_nodes[i]
        return (self.p_surf_base_level - self.coord_h[n][1]) - self.coord_l[n][1]

    @qd.func
    def basin_depth(self, i):
        """Water depth at surface node i with the sediment added so far (depth_tmp in bc.cxx)."""
        return self.top_depth[i] - self.dh_tmp[i]

    @qd.func
    def find_basin(self, ntn, side):                            # bc.cxx:1507
        """First and last surface node under water of the basin next to the coast nearest the left
        (side 0) or right (side 1) end, or -1, -1. A coast whose sea reaches the end has no basin."""
        b0, b1 = -1, -1
        if side == 0:
            i = 0
            while i < ntn - 1:
                di, di1 = self.basin_depth(i), self.basin_depth(i + 1)
                if di * di1 <= 0.0 and di < 0.0:                # land, then sea
                    end, dj, j = -1, di1, i + 1
                    while j < ntn - 1:                          # the other side of this sea
                        dj1 = self.basin_depth(j + 1)
                        if dj * dj1 <= 0.0:
                            end = j
                            break
                        dj, j = dj1, j + 1
                    if end < 0:
                        break
                    if self.basin_depth(end + 1) < 0.0:         # land again: a basin
                        b0, b1 = i + 1, end
                        break
                    i = end                                     # no coast starts inside this sea
                else:
                    i += 1
        else:
            i = ntn - 2
            while i >= 0:
                di, di1 = self.basin_depth(i), self.basin_depth(i + 1)
                if di * di1 <= 0.0 and di1 < 0.0:               # sea, then land
                    end, dj1, j = -1, di, i - 1
                    while j >= 0:
                        dj = self.basin_depth(j)
                        if dj * dj1 <= 0.0:
                            end = j
                            break
                        dj1, j = dj, j - 1
                    if end < 0:
                        break
                    if self.basin_depth(end) < 0.0:
                        b0, b1 = end + 1, i
                        break
                    i = end
                else:
                    i -= 1
        return b0, b1

    @qd.func
    def terrigenous_deposition(self, ntn):                      # bc.cxx:1591
        """Adds to dh. It looks for a basin, fills it, and looks again (up to 10 times from each
        side), one node after the other on one GPU thread, as DynEarthSol does on the CPU. Each
        round reads only the land up to the basin and the basin itself. For surfaces of more
        than BASIN_BLOCK nodes; terrigenous_deposition_block does the others."""
        iterations = 10
        s0, c0, c1 = self.p_terrig_sediment_area, self.p_terrig_sediment_diffusivity, self.p_terrig_depth_coefficient
        for _ in range(1):                                      # one thread; the loops inside run in order
            if ntn > (BASIN_BLOCK if qd.static(self.basin_block) else -1):   # else terrigenous_deposition_block
                max_depth, min_depth = 0.0, 0.0
                for i in range(ntn):
                    n = self.top_nodes[i]
                    self.top_x[i] = self.coord_h[n][0] + self.coord_l[n][0]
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
                            b0, b1 = self.find_basin(ntn, side)
                            if b0 == -1 or b1 == -1:                # no room for sediment
                                break
                            itry += 1
                            nb = b1 - b0 + 1
                            dt_cycle = self.dt[None] / iterations
                            if dt_next > 0.0:
                                dt_cycle = dt_next
                                dt_next = 0.0
                            area_ref = s0 * dt_cycle
                            area = 0.0
                            for k in range(b0, b1 + 1):
                                area += qd.abs(self.top_x[k + 1] - self.top_x[k - 1]) / 2.0 * (self.basin_depth(k) + 1e-2)
                            if area <= area_ref:                    # the basin is full: fill it to the top
                                itry -= 1
                                dt_next = dt_cycle * (1.0 - area / area_ref)
                                for k in range(b0, b1 + 1):
                                    self.dh_tmp[k] += self.basin_depth(k) + 1e-2
                            else:                                   # terrigenous_diffusion, bc.cxx:1462
                                # slopes and depths are those before this round: node k is changed only
                                # after the slope to its right is taken
                                coeff = dt_cycle * c0
                                dk = self.basin_depth(b0)
                                left = -(dk - self.basin_depth(b0 - 1)) / (self.top_x[b0] - self.top_x[b0 - 1])
                                if side == 0:
                                    left = -s0 / c0
                                for k in range(b0, b1 + 1):
                                    dk1 = self.basin_depth(k + 1)
                                    right = -(dk1 - dk) / (self.top_x[k + 1] - self.top_x[k])
                                    if side == 1 and k == b1:
                                        right = s0 / c0
                                    dx = qd.abs(self.top_x[k + 1] - self.top_x[k - 1]) / 2.0
                                    dh = coeff * qd.exp(-c1 * dk) * (right - left) / dx
                                    if nb > 1 and ((side == 0 and k == b1) or (side == 1 and k == b0)):
                                        dh = 0.0
                                    if dh < 0.0:                    # only deposition
                                        dh = 0.0
                                    elif dh > dk:                   # not above sea level
                                        dh = dk + 1e-2
                                    self.dh_tmp[k] += dh
                                    left, dk = right, dk1
                            if itry >= iterations:
                                break
                        if itry == 0:                               # as in DynEarthSol: then the other side is not tried
                            break
                    for i in range(ntn):
                        self.dh[i] += self.dh_tmp[i]

    @qd.func
    def terrigenous_deposition_block(self, ntn):                # bc.cxx:1591
        """terrigenous_deposition with one group of GPU threads, one surface node each, which
        share the surface in threadgroup memory. In each round they list the coasts in order
        (a prefix sum), take the first (side 0) or last (side 1) pair of coasts with land on both
        sides as the basin, sum its area and fill it. Only the area is added in another order."""
        iterations = 10
        s0, c0, c1 = self.p_terrig_sediment_area, self.p_terrig_sediment_diffusivity, self.p_terrig_depth_coefficient
        qd.loop_config(block_dim=BASIN_BLOCK)
        for t in range(BASIN_BLOCK):
            xs = qd.simt.block.SharedArray((BASIN_BLOCK,), self.R)      # x of the surface nodes
            td = qd.simt.block.SharedArray((BASIN_BLOCK,), self.R)      # their water depth
            acc = qd.simt.block.SharedArray((BASIN_BLOCK,), self.R)     # sediment added so far (dh_tmp)
            z = qd.simt.block.SharedArray((BASIN_BLOCK,), qd.i32)       # the coasts, left to right
            if ntn <= BASIN_BLOCK:                              # the same for all threads
                d0 = 0.0
                acc[t] = 0.0
                if t < ntn:
                    n = self.top_nodes[t]
                    xs[t] = self.coord_h[n][0] + self.coord_l[n][0]
                    d0 = self.surface_depth(t)
                    td[t] = d0
                hi = qd.simt.block.reduce_all_max(d0, BASIN_BLOCK, self.R)
                lo = qd.simt.block.reduce_all_min(d0, BASIN_BLOCK, self.R)
                qd.simt.block.sync()
                skip = hi * lo >= 0.0                           # land only or sea only
                for side in qd.static(range(2)):
                    if not skip:
                        dt_next = 0.0
                        itry = 0
                        while True:
                            coast = 0
                            if t < ntn - 1:
                                if (td[t] - acc[t]) * (td[t + 1] - acc[t + 1]) <= 0.0:
                                    coast = 1
                            pos = qd.simt.block.exclusive_add(coast, BASIN_BLOCK, qd.i32)
                            ncoast = qd.simt.block.reduce_all_add(coast, BASIN_BLOCK, qd.i32)
                            if coast == 1:
                                z[pos] = t
                            qd.simt.block.sync()
                            pick = BASIN_BLOCK if qd.static(side == 0) else -1
                            if t < ncoast - 1:                  # land, sea, land: a basin
                                if td[z[t]] - acc[z[t]] < 0.0 and td[z[t + 1] + 1] - acc[z[t + 1] + 1] < 0.0:
                                    pick = t
                            if qd.static(side == 0):
                                pick = qd.simt.block.reduce_all_min(pick, BASIN_BLOCK, qd.i32)
                            else:
                                pick = qd.simt.block.reduce_all_max(pick, BASIN_BLOCK, qd.i32)
                            b0, b1 = -1, -1
                            if pick >= 0 and pick < BASIN_BLOCK:
                                b0, b1 = z[pick] + 1, z[pick + 1]
                            qd.simt.block.sync()                # z is written again in the next round
                            if b0 == -1:                        # no room for sediment
                                break
                            itry += 1
                            nb = b1 - b0 + 1
                            dt_cycle = self.dt[None] / iterations
                            if dt_next > 0.0:
                                dt_cycle = dt_next
                                dt_next = 0.0
                            area_ref = s0 * dt_cycle
                            k = b0 + t
                            dk = 0.0
                            term = 0.0
                            if k <= b1:
                                dk = td[k] - acc[k]
                                term = qd.abs(xs[k + 1] - xs[k - 1]) / 2.0 * (dk + 1e-2)
                            area = qd.simt.block.reduce_all_add(term, BASIN_BLOCK, self.R)
                            add = 0.0
                            if area <= area_ref:                # the basin is full: fill it to the top
                                itry -= 1
                                dt_next = dt_cycle * (1.0 - area / area_ref)
                                if k <= b1:
                                    add = dk + 1e-2
                            elif k <= b1:                       # terrigenous_diffusion, bc.cxx:1462
                                left = -(dk - (td[k - 1] - acc[k - 1])) / (xs[k] - xs[k - 1])
                                right = -((td[k + 1] - acc[k + 1]) - dk) / (xs[k + 1] - xs[k])
                                if qd.static(side == 0):
                                    if k == b0:
                                        left = -s0 / c0
                                else:
                                    if k == b1:
                                        right = s0 / c0
                                dx = qd.abs(xs[k + 1] - xs[k - 1]) / 2.0
                                add = dt_cycle * c0 * qd.exp(-c1 * dk) * (right - left) / dx
                                if nb > 1 and k == (b1 if qd.static(side == 0) else b0):
                                    add = 0.0
                                if add < 0.0:                   # only deposition
                                    add = 0.0
                                elif add > dk:                  # not above sea level
                                    add = dk + 1e-2
                            qd.simt.block.sync()                # every thread has read the depths of this round
                            if k <= b1:
                                acc[k] += add
                            qd.simt.block.sync()
                            if itry >= iterations:
                                break
                        if itry == 0:                           # as in DynEarthSol: then the other side is not tried
                            skip = True
                qd.simt.block.sync()
                if t < ntn:
                    self.dh[t] += acc[t]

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
    def correct_surface_element(self, ntop):            # bc.cxx: correct_surface_element
        """A top element that the surface move made larger holds its old material and the
        deposited share g / (1 + g), unstrained and under the water load of the sea floor."""
        for i in range(ntop):
            e = self.top_elems[i]
            c = self.connectivity[e]
            g = self.surface_growth(c)
            if g > 0:
                q = -g / (1.0 + g)                              # 1 / (1 + g) - 1
                self.stress_l[e] += q * (self.stress_h[e] + self.stress_l[e])
                self.strain_l[e] += q * (self.strain_h[e] + self.strain_l[e])
                self.plstrain_l[e] += q * (self.plstrain_h[e] + self.plstrain_l[e])
                if qd.static(self.p_has_water_loading):
                    depth, ntn = 0.0, 0                         # water depth at the element's top nodes
                    for k in qd.static(range(3)):
                        n = c[k]
                        if self.bcflag[n] & 32:                 # BOUNDZ1
                            depth += (self.p_surf_base_level - self.coord_h[n][1]) - self.coord_l[n][1]
                            ntn += 1
                    shift = self.p_sea_water_density * self.p_gravity * qd.max(depth / ntn, 0.0) * (g / (1.0 + g))
                    self.stress_l[e] -= qd.Vector([shift, shift, 0.0])

    @qd.func
    def surface_plstrain_diffusion(self, ntop):         # bc.cxx:1749
        for i in range(ntop):
            e = self.top_elems[i]
            rate = 0.69314718056 / (1.0e2 * 365.2422 * 86400.0)
            self.plstrain_l[e] -= (self.plstrain_h[e] + self.plstrain_l[e]) * (rate * self.dt[None])

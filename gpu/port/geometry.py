"""geometry.cxx: triangles, averaging over nodes, mass and time step."""
import quadrants as qd


class Geometry:
    @qd.func
    def edges(self, c):
        """Two sides of a triangle. The references are subtracted first, so the small part is kept."""
        a = (self.coord_h[c[1]] - self.coord_h[c[0]]) + (self.coord_l[c[1]] - self.coord_l[c[0]])
        b = (self.coord_h[c[2]] - self.coord_h[c[0]]) + (self.coord_l[c[2]] - self.coord_l[c[0]])
        return a, b

    @qd.func
    def shape_fn(self, c, vol):                                 # fields.cxx: get_local_shape_fn
        a, b = self.edges(c)
        iv = 1.0 / (2.0 * vol)
        return (iv * qd.Vector([a[1] - b[1], b[1], -a[1]]),
                iv * qd.Vector([b[0] - a[0], -b[0], a[0]]))

    @qd.func
    def triangle_area(self, c):
        a, b = self.edges(c)
        return 0.5 * qd.abs(a[0] * b[1] - a[1] * b[0])

    @qd.func
    def ratio(self, a, b, da, db):
        """new / old - 1 of a triangle with sides a, b that moved by da, db, about 1e-8. It comes
        from the moves, because two 32-bit volumes are too coarse to show it."""
        new = a[0] * b[1] - a[1] * b[0]
        d = (a[0] * db[1] - a[1] * db[0]) + (da[0] * b[1] - da[1] * b[0]) - (da[0] * db[1] - da[1] * db[0])
        return d / (new - d)

    @qd.func
    def growth(self, c, dt):
        """volume / volume_old - 1 of the last step by the velocities alone: the triangle before
        the surface move against the one before the step."""
        a, b = self.edges(c)
        if qd.static(self.erosion):
            a[1] -= self.dh_n[c[1]] - self.dh_n[c[0]]
            b[1] -= self.dh_n[c[2]] - self.dh_n[c[0]]
        da, db = (self.vel[c[1]] - self.vel[c[0]]) * dt, (self.vel[c[2]] - self.vel[c[0]]) * dt
        return self.ratio(a, b, da, db)

    @qd.func
    def surface_growth(self, c):
        """rdv - 1 in correct_surface_element: the growth by the surface move dh_n alone."""
        a, b = self.edges(c)
        da = qd.Vector([0.0, self.dh_n[c[1]] - self.dh_n[c[0]]])
        db = qd.Vector([0.0, self.dh_n[c[2]] - self.dh_n[c[0]]])
        return self.ratio(a, b, da, db)

    @qd.func
    def compute_volume_only(self, ne):
        for e in range(ne):
            self.volume[e] = self.triangle_area(self.connectivity[e])

    @qd.func
    def compute_volume(self, ne):                       # geometry.cxx: update_element_volumes
        for e in range(ne):
            c = self.connectivity[e]
            self.volume[e] = self.triangle_area(c)
            # correct_surface_element scales volume_old by its surface growth, so the
            # rheology's volume / volume_old - 1 is the mechanical change alone
            self.dvol[e] = self.growth(c, self.dt[None])

    @qd.func
    def compute_dvoldt(self, nn, ne):           # geometry.cxx:263
        for e in range(ne):
            self.etmp[e] = (self.strain_rate[e][0] + self.strain_rate[e][1]) * self.volume[e]
        for n in range(nn):
            s = 0.0
            for k in range(self.sup_idx[n], self.sup_idx[n + 1]):
                s += self.etmp[self.sup_el[k]]
            self.ntmp[n] = s / self.volume_n[n]

    @qd.func
    def compute_edvoldt(self, ne):                      # geometry.cxx:317
        for e in range(ne):
            c = self.connectivity[e]
            self.edvoldt[e] = (self.ntmp[c[0]] + self.ntmp[c[1]] + self.ntmp[c[2]]) / 3.0

    @qd.func
    def NMD_stress(self, nn, ne):               # geometry.cxx:356
        for e in range(ne):
            self.etmp[e] = self.dpressure[e] * self.volume[e]
        for n in range(nn):
            s = 0.0
            for k in range(self.sup_idx[n], self.sup_idx[n + 1]):
                s += self.etmp[self.sup_el[k]]
            self.ntmp[n] = s / self.volume_n[n]
        for e in range(ne):
            c = self.connectivity[e]
            dp_el = (self.ntmp[c[0]] + self.ntmp[c[1]] + self.ntmp[c[2]]) / 3.0
            ddp = 0.5 * (dp_el - self.dpressure[e])
            self.stress_l[e] += qd.Vector([ddp, ddp, 0.0])

    @qd.func
    def compute_mass(self, nn, ne):             # geometry.cxx:1880
        for n in range(nn):
            vn, m, tm = 0.0, 0.0, 0.0
            for k in range(self.sup_idx[n], self.sup_idx[n + 1]):
                e = self.sup_el[k]
                vn += self.volume[e]
                m += self.bulkm[e] / (self.pseudo_speed * self.pseudo_speed) * self.volume[e] / 3.0
                if qd.static(self.thermal):
                    tm += self.rho(e) * self.cp[e] * self.volume[e] / 3.0
            self.volume_n[n], self.mass[n], self.tmass[n] = vn, m, tm

    @qd.kernel
    def compute_dt(self, ne: qd.i32, i: qd.i32):                # geometry.cxx:1627
        self.minl[None] = 1e30
        for e in range(ne):
            a, b = self.edges(self.connectivity[e])
            d = b - a
            qd.atomic_min(self.minl[None], 2.0 * self.volume[e] / qd.sqrt(qd.max(a.dot(a), b.dot(b), d.dot(d))))
        for _ in range(1):
            l, speed = self.minl[None], self.p_max_vbc_val * 1.0
            if qd.static(self.erosion and self.p_characteristic_speed == 0):
                speed = qd.max(speed, 0.5 * self.maxdh[None] / self.dt[None])       # surfinfo.max_surf_vel
            dt = qd.min(0.5 * l / (speed * self.p_inertial_scaling), 0.5 * l / speed, self.dt_maxwell)
            if qd.static(self.thermal):
                dt = qd.min(dt, 0.5 * l * l / self.p_therm_diff_max)
            self.dt[None] = dt * self.p_dt_fraction
            self.dtlog[i] = self.dt[None]

"""fields.cxx: temperature, strain rate, force, velocity, coordinates, rotation."""
import quadrants as qd


class Fields:
    @qd.func
    def update_temperature(self, nn, ne):       # fields.cxx:157
        for e in range(ne):
            c, vol = self.connectivity[e], self.volume[e]
            gx, gz = self.shape_fn(c, vol)
            # differences from the first corner: only they matter, and they keep more digits
            d1 = (self.temperature_h[c[1]] - self.temperature_h[c[0]]) + (self.temperature_l[c[1]] - self.temperature_l[c[0]])
            d2 = (self.temperature_h[c[2]] - self.temperature_h[c[0]]) + (self.temperature_l[c[2]] - self.temperature_l[c[0]])
            dTdx, dTdz = gx[1] * d1 + gx[2] * d2, gz[1] * d1 + gz[2] * d2
            self.ttmp[e] = (gx * dTdx + gz * dTdz) * (self.k[e] * vol) - self.radiogenic_source[e] * vol * self.rho(e) / 3.0
        for n in range(nn):
            if self.bcflag[n] & 32:                             # BOUNDZ1, the surface
                self.temperature_h[n], self.temperature_l[n] = self.p_surface_temperature, 0.0
            else:
                tdot = 0.0
                for k in range(self.sup_idx[n], self.sup_idx[n + 1]):
                    tdot += self.ttmp[self.sup_el[k]][self.sup_loc[k]]
                self.temperature_l[n] -= self.dt[None] * tdot / self.tmass[n]

    @qd.func
    def update_strain_rate(self, ne):                   # fields.cxx:410
        for e in range(ne):
            c = self.connectivity[e]
            gx, gz = self.shape_fn(c, self.volume[e])
            r = qd.Vector([0.0, 0.0, 0.0])
            for i in qd.static(range(3)):
                v = self.vel[c[i]]
                r += qd.Vector([v[0] * gx[i], v[1] * gz[i], 0.5 * (v[0] * gz[i] + v[1] * gx[i])])
            self.strain_rate[e] = r

    @qd.func
    def update_force(self, nn, ne):             # fields.cxx:621
        for e in range(ne):
            vol = self.volume[e]
            gx, gz = self.shape_fn(self.connectivity[e], vol)
            h, l = self.stress_h[e], self.stress_l[e]
            buoy = (self.rho(e) * (1.0 - self.phi[e]) + 1000.0 * self.phi[e]) * self.p_gravity / 3.0
            for i in qd.static(range(3)):
                self.ftmp[e][i, 0] = (h[0] * gx[i] + h[2] * gz[i]) * vol + (l[0] * gx[i] + l[2] * gz[i]) * vol
                self.ftmp[e][i, 1] = (h[2] * gx[i] + h[1] * gz[i] + buoy) * vol + (l[2] * gx[i] + l[1] * gz[i]) * vol
        for n in range(nn):
            f = qd.Vector([0.0, 0.0])
            for k in range(self.sup_idx[n], self.sup_idx[n + 1]):
                e, i = self.sup_el[k], self.sup_loc[k]
                f -= qd.Vector([self.ftmp[e][i, 0], self.ftmp[e][i, 1]])
            self.force[n] = f

    @qd.func
    def apply_damping(self, nn):                        # fields.cxx:494, damping_option 1
        for n in range(nn):
            for j in qd.static(range(2)):
                v = self.vel[n][j]
                if qd.abs(v) > 1e-13:
                    sign = 1.0
                    if v < 0:
                        sign = -1.0
                    self.force[n][j] -= self.p_damping_factor * qd.abs(self.force[n][j]) * sign

    @qd.func
    def update_velocity(self, nn):                      # fields.cxx:786
        for n in range(nn):
            self.vel[n] += self.dt[None] * self.force[n] / self.mass[n]

    @qd.func
    def update_coordinate(self, nn):                    # fields.cxx:811
        for n in range(nn):
            self.coord_l[n] += self.vel[n] * self.dt[None]

    @qd.func
    def rotate_stress(self, ne):                        # fields.cxx:883
        for e in range(ne):
            c = self.connectivity[e]
            gx, gz = self.shape_fn(c, self.volume[e])
            w = 0.0
            for i in qd.static(range(3)):
                w += 0.5 * (self.vel[c[i]][1] * gx[i] - self.vel[c[i]][0] * gz[i])
            w *= self.dt[None]
            s, t = self.stress_h[e] + self.stress_l[e], self.strain_h[e] + self.strain_l[e]
            self.stress_l[e] += w * qd.Vector([-2.0 * s[2], 2.0 * s[2], s[0] - s[1]])
            self.strain_l[e] += w * qd.Vector([-2.0 * t[2], 2.0 * t[2], t[0] - t[1]])

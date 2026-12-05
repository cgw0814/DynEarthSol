"""matprops.cxx: rock properties of an element. `markers[e, m]` is the share of rock type m."""
import quadrants as qd

RAD_PER_DEG = 0.017453292519943295


class MatProps:
    @qd.func
    def mean(self, e, a: qd.template()):
        """Average of the rock property a, one value per rock type."""
        r = 0.0
        for m in qd.static(range(self.nmat)):
            r += a[m] * self.markers[e, m]
        return r

    @qd.func
    def rho(self, e):                                           # matprops.cxx:834
        c = self.connectivity[e]
        Tc = ((self.temperature_h[c[0]] - 273.0) + (self.temperature_h[c[1]] - 273.0) + (self.temperature_h[c[2]] - 273.0)
              + (self.temperature_l[c[0]] + self.temperature_l[c[1]] + self.temperature_l[c[2]])) / 3.0
        r = 0.0
        for m in qd.static(range(self.nmat)):
            r += self.mat["rho0"][m] * (1.0 - self.mat["alpha"][m] * Tc) * self.markers[e, m]
        return r

    @qd.func
    def visc(self, e, s, edot):                                 # matprops.cxx:368
        """The creep law. It is computed with logarithms: in 32-bit the factors themselves
        can be larger than the largest number (3e38)."""
        c = self.connectivity[e]
        T = ((self.temperature_h[c[0]] + self.temperature_h[c[1]] + self.temperature_h[c[2]])
             + (self.temperature_l[c[0]] + self.temperature_l[c[1]] + self.temperature_l[c[2]])) / 3.0
        pressure = -0.5 * (s[0] + s[1])                          # positive in compression
        # rates are scaled by 1e15, or their squares would be too small for 32-bit
        d, x = 0.5e15 * (edot[0] - edot[1]), 1e15 * edot[2]
        ln_rate = qd.log(qd.max(qd.sqrt(d * d + x * x), 1e-15)) - 34.538776394910684      # ln(1e15)
        r = 0.0
        for m in qd.static(range(self.nmat)):
            if self.markers[e, m] > 0:
                ln = (self.mat["visc_pow"][m] * ln_rate + self.mat["visc_log"][m]
                      + (self.mat["visc_activation_energy"][m] + self.mat["visc_activation_volume"][m] * pressure)
                      / (self.mat["visc_nR"][m] * T))
                r += self.markers[e, m] * qd.exp(-qd.min(ln, self.max_ln))
        return qd.min(qd.max(1.0 / r, self.p_visc_min), self.p_visc_max)

    # ---------- strength, as it weakens with plastic strain (weakening_means) ----------
    @qd.func
    def weakened(self, e, pls, a0: qd.template(), a1: qd.template()):
        """Average over the rock types of a value that goes from a0 (at pls0) to a1 (at pls1)."""
        r = 0.0
        for m in qd.static(range(self.nmat)):
            p0, p1 = self.mat["pls0"][m], self.mat["pls1"][m]
            w = 0.0
            if pls >= p0:
                w = 1.0
                if pls < p1:
                    w = (pls - p0) / qd.max(p1 - p0, 1e-30)
            r += (a0[m] + (a1[m] - a0[m]) * w) * self.markers[e, m]
        return r

    @qd.func
    def cohesion(self, e, pls):
        return self.weakened(e, pls, self.mat["cohesion0"], self.mat["cohesion1"])

    @qd.func
    def hardening(self, e, pls):
        """Change of cohesion with plastic strain, and the plastic strain where it changes next."""
        h, end = 0.0, 1e30
        for m in qd.static(range(self.nmat)):
            p0, p1 = self.mat["pls0"][m], self.mat["pls1"][m]
            if self.markers[e, m] > 0:
                if pls < p0:
                    end = qd.min(end, p0)
                elif pls < p1:
                    h += (self.mat["cohesion1"][m] - self.mat["cohesion0"][m]) / qd.max(p1 - p0, 1e-30) * self.markers[e, m]
                    end = qd.min(end, p1)
        return h, end

    @qd.func
    def tension_cap(self, coh, tanphi):
        cap = self.p_tension_max * 1.0
        if tanphi > 0:
            cap = qd.min(cap, coh / tanphi)
        return cap

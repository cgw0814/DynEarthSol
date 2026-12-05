"""rheology.cxx: stress from strain. Elastic, Maxwell, elasto-plastic, elasto-visco-plastic.

Each law returns the *change* of stress, which is small, so that it can be added to
stress_l without losing digits.
"""
import quadrants as qd

from .matprops import RAD_PER_DEG
from .variables import EP, EVP, MAXWELL


class Rheology:
    @qd.func
    def elastic(self, K, G, de):                                # rheology.cxx:339
        p = (K - 2.0 / 3.0 * G) * (de[0] + de[1])
        return qd.Vector([2.0 * G * de[0] + p, 2.0 * G * de[1] + p, 2.0 * G * de[2]])

    @qd.func
    def maxwell(self, K, G, q, dv, de, s):                      # rheology.cxx:393
        """q = t / (1 + t), with t = 0.5 dt G / viscosity. In the C++, f2 = 1 - q and f1 f2 - 1 = -2 q."""
        dev = 0.5 * (de[0] + de[1])
        half = 0.5 * (s[0] - s[1])
        a = -2.0 * q * half + 2.0 * G * (de[0] - dev) * (1.0 - q)
        return qd.Vector([a + K * dv, -a + K * dv, -2.0 * q * s[2] + 2.0 * G * de[2] * (1.0 - q)])

    # ---------- Mohr-Coulomb plasticity (rheology.cxx:1560, elasto_plastic, pure 2D) ----------
    # Principal stresses are p0 <= p1, tension positive. The rock yields when
    #   shear   p0 - N p1 + amc < 0,  N = (1 + sin phi) / (1 - sin phi),  amc = 2 c sqrt(N)
    #   tension p1 - cap > 0,         cap = min(tension_max, c / tan phi)
    @qd.func
    def plastic_size(self, d0, d1):
        """The plastic strain DynEarthSol records for principal plastic strains d0, d1."""
        m = 0.5 * (d0 + d1)
        return qd.sqrt(0.5 * (m * m + (d0 - m) ** 2 + (d1 - m) ** 2))

    @qd.func
    def return_fixed(self, t0, t1, a1, a2, N, Npsi, amc, cap, tol):
        """Bring the trial stress (t0, t1) back to a fixed yield surface: the shear face, the
        tension cap, their corner or the tip, whichever is allowed first."""
        ok, q0, q1, dep = 0, t0, t1, 0.0
        fs, ft = t0 - N * t1 + amc, t1 - cap
        if fs >= -tol and ft <= tol:
            ok = 1
        if ok == 0:                                             # shear face
            al = -fs / (a1 - a2 * Npsi + a1 * N * Npsi - a2 * N)
            c0, c1 = t0 + al * (a1 - a2 * Npsi), t1 + al * (a2 - a1 * Npsi)
            if al >= 0 and c0 <= c1 + tol and c1 <= cap + tol:
                ok, q0, q1, dep = 1, c0, c1, self.plastic_size(-al, al * Npsi)
        if ok == 0:                                             # tension cap
            al = ft / a1
            c0, c1 = t0 - al * a2, t1 - al * a1
            if al >= 0 and c0 <= c1 + tol and c0 - N * c1 + amc >= -tol:
                ok, q0, q1, dep = 1, c0, c1, self.plastic_size(0.0, al)
        if ok == 0:                                             # corner of the two, then the tip
            det = a1 * a1 - a2 * a2
            for corner in qd.static(range(2)):
                c0 = cap
                if qd.static(corner == 0):
                    c0 = N * cap - amc
                r0, r1 = t0 - c0, t1 - cap
                d0, d1 = (a1 * r0 - a2 * r1) / det, (a1 * r1 - a2 * r0) / det
                x0, x1 = d0, d1
                if qd.static(corner == 0):
                    x0, x1 = -d0, d1 + d0 * Npsi
                lim = -self.tol * qd.max(qd.abs(x0), qd.abs(x1))
                if ok == 0 and x0 >= lim and x1 >= lim and c0 <= cap + tol:
                    ok, q0, q1, dep = 1, c0, cap, self.plastic_size(d0, d1)
        return ok, q0, q1, dep

    @qd.func
    def plastic_return(self, e, h, l, pls, K, G):
        """Plastic correction of the elastic trial stress h + l.
        Returns (stress change, new plastic strain, code): 0 elastic, 1 shear, 2 by iteration, 3 failed."""
        half = 0.5 * ((h[0] - h[1]) + (l[0] - l[1]))
        sxz = h[2] + l[2]
        s0 = 0.5 * ((h[0] + h[1]) + (l[0] + l[1]))
        rad = qd.sqrt(half * half + sxz * sxz)
        t0, t1 = s0 - rad, s0 + rad
        sphi = qd.sin(self.weakened(e, pls, self.mat["friction_angle0"], self.mat["friction_angle1"]) * RAD_PER_DEG)
        spsi = qd.sin(self.weakened(e, pls, self.mat["dilation_angle0"], self.mat["dilation_angle1"]) * RAD_PER_DEG)
        tanphi = sphi / qd.sqrt(1.0 - sphi * sphi)
        N, Npsi = (1.0 + sphi) / (1.0 - sphi), (1.0 + spsi) / (1.0 - spsi)
        coh = self.cohesion(e, pls)
        amc, cap = 2.0 * coh * qd.sqrt(N), self.tension_cap(coh, tanphi)
        fs, ft = t0 - t1 * N + amc, t1 - cap
        ds, dep, code = qd.Vector([0.0, 0.0, 0.0]), 0.0, 0
        if fs <= 0 or ft >= 0:
            a1, a2 = K + 4.0 / 3.0 * G, K - 2.0 / 3.0 * G
            tol = self.tol * (qd.abs(t0) + qd.abs(t1) + amc)
            q0, q1 = t0, t1
            if fs < 0:
                # shear: the loss of cohesion is a straight line here, so it is solved exactly
                u = qd.sqrt((3.0 + 2.0 * Npsi + 3.0 * Npsi * Npsi) / 8.0)
                slope, end = self.hardening(e, pls)
                al = -fs / (a1 - a2 * Npsi + a1 * N * Npsi - a2 * N + 2.0 * qd.sqrt(N) * slope * u)
                c0, c1 = t0 + al * (a1 - a2 * Npsi), t1 + al * (a2 - a1 * Npsi)
                if (al >= 0 and pls + al * u <= end and c0 <= c1 + tol
                        and c1 <= self.tension_cap(self.cohesion(e, pls + al * u), tanphi) + tol):
                    q0, q1, dep, code = c0, c1, al * u, 1
            if code == 0:
                # tension, a corner, or a step across a bend of the strength law: repeat the
                # return with the cohesion that it leads to
                ok, code = 1, 2
                for _ in range(12):
                    c = self.cohesion(e, pls + dep)
                    ok, q0, q1, dep = self.return_fixed(t0, t1, a1, a2, N, Npsi, 2.0 * c * qd.sqrt(N),
                                                        self.tension_cap(c, tanphi), tol)
                if ok == 0:
                    q0, q1, dep, code = t0, t1, 0.0, 3
            d0, d1 = q0 - t0, q1 - t1
            c2, s2 = 1.0, 0.0
            if rad > 1e-15:
                c2, s2 = -half / rad, -sxz / rad
            ds = 0.5 * qd.Vector([(d0 + d1) + (d0 - d1) * c2, (d0 + d1) - (d0 - d1) * c2, (d0 - d1) * s2])
        return ds, dep, code

    @qd.func
    def update_stress(self, ne):                        # rheology.cxx:1981
        self.nyield[None] = 0
        for e in range(ne):
            K, G, dt = self.bulkm[e], self.shearm[e], self.dt[None]
            # anti-mesh-locking correction of the strain rate
            r = self.strain_rate[e]
            cor = 0.5 * (self.edvoldt[e] - (r[0] + r[1]))
            r += qd.Vector([cor, cor, 0.0])
            self.strain_rate[e] = r
            de = r * dt
            self.strain_l[e] += de
            h, l = self.stress_h[e], self.stress_l[e]
            s = h + l
            ds = qd.Vector([0.0, 0.0, 0.0])
            q = 0.0
            if qd.static(self.averaged):
                self.delta_plstrain[e] = 0.0                    # this step's plastic strain, for the averages
            if qd.static(self.rheol in (MAXWELL, EVP)):
                t = 0.5 * dt * G / self.visc(e, s, r)
                q = t / (1.0 + t)
            if qd.static(self.rheol == MAXWELL):
                ds = self.maxwell(K, G, q, self.dvol[e], de, s)
            else:
                ds = self.elastic(K, G, de)
            if qd.static(self.rheol in (EP, EVP)):
                dpl, dep, code = self.plastic_return(e, h, l + ds, self.plstrain_h[e] + self.plstrain_l[e], K, G)
                viscous = False
                if qd.static(self.rheol == EVP):
                    # Keep the law with the smaller shear stress. The two can differ by less than
                    # a 32-bit number shows, so their difference is computed directly:
                    # maxwell - elastic = -q (2 s + 2 G de), and the plastic law adds dpl.
                    D, dD, x, dx = s[0] - s[1], 2.0 * G * (de[0] - de[1]), s[2], 2.0 * G * de[2]
                    gap_D = -q * (2.0 * D + dD) - (dpl[0] - dpl[1])
                    gap_x = -q * (2.0 * x + dx) - dpl[2]
                    sum_D = 2.0 * (D + dD + dpl[0] - dpl[1]) + gap_D
                    sum_x = 2.0 * (x + dx + dpl[2]) + gap_x
                    viscous = 0.25 * gap_D * sum_D + gap_x * sum_x < 0
                if viscous:
                    ds = self.maxwell(K, G, q, self.dvol[e], de, s)
                elif code > 0:
                    ds += dpl
                    self.plstrain_l[e] += dep
                    if qd.static(self.averaged):
                        self.delta_plstrain[e] = dep
                    self.nyield[None] += 1
                    if code == 2:
                        self.niter[None] += 1
                    if code == 3:
                        self.nfail[None] += 1
            self.stress_l[e] = l + ds
            self.dpressure[e] = ds[0] + ds[1]

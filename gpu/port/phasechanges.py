"""phasechanges.cxx: the phase changes of mat.phase_change_option 3 (subduction_phase_changes) on the
markers, every 10 steps inside the GPU step (DynEarthSol.step_phases). gpu_bridge.hpp sends the markers,
the serpentinization grid's wet-crust-dominant cells and the rules with the state, and takes them back."""
import quadrants as qd

# TransitionKind in phasechanges.cxx
ECLOGITE, SERPENTINITE_OUT, HYDROUS_OUT, COMPACTION, METASEDIMENT, SCHIST = range(6)


class PhaseChanges:
    @qd.func
    def top_xz(self, i):
        n = self.top_nodes[i]
        return self.coord_h[n] + self.coord_l[n]

    @qd.func
    def surface_height(self, x, ntn):                   # SurfaceTopo::elev, geometry.cxx:1086
        """Height of the surface at x, linear between the surface nodes, which are left to right."""
        first, last = self.top_xz(0), self.top_xz(ntn - 1)
        h = first[1]
        if x >= last[0]:
            h = last[1]
        elif x > first[0]:
            lo, hi = 0, ntn                             # the first node right of x
            while lo < hi:
                mid = (lo + hi) // 2
                if x < self.top_xz(mid)[0]:
                    hi = mid
                else:
                    lo = mid + 1
            a, b = self.top_xz(lo - 1), self.top_xz(lo)
            h = b[1]
            if b[0] - a[0] > 0.0:
                h = a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0])
        return h

    @qd.func
    def marker_zpt(self, m, ntn):                       # MarkerSet::get_ZPT, markerset.cxx:927
        """Depth coordinate below the local surface, pressure (the element's in-plane mean stress,
        compression positive) and temperature at marker m."""
        e = self.m_elem[m]
        conn = self.connectivity[e]
        p = qd.Vector([0.0, 0.0])
        T = 0.0
        for i in qd.static(range(3)):
            n, w = conn[i], self.m_eta[m][i]
            p += w * (self.coord_h[n] + self.coord_l[n])
            T += w * (self.temperature_h[n] + self.temperature_l[n])
        s = self.stress_h[e] + self.stress_l[e]
        return p[1] - self.surface_height(p[0], ntn), -(s[0] + s[1]) / 2.0, T

    @qd.func
    def antigorite_stable(self, press, T):              # phasechanges.cxx:149
        Tc = T - 273.0
        trpres = 2.1e9 + (7.5e9 - 2.1e9) * (Tc - 730.0) / (500.0 - 730.0)
        trpres2 = 2.1e9 + (0.2e9 - 2.1e9) * (Tc - 730.0) / (650.0 - 730.0)
        return press < trpres and press > trpres2

    @qd.func
    def rule_applies(self, kind, depth, press, T):      # transition_rule_applies, phasechanges.cxx:216
        Tc = T - 273.0
        r = False
        if kind == ECLOGITE:                            # Hacker (2003)
            r = Tc >= 400.0 and depth >= 20e3 and press >= -0.3e9 + 2.2e6 * Tc and press >= 20.1e9 - 0.0375e9 * Tc
        elif kind == SERPENTINITE_OUT:
            r = Tc >= 550.0 and not self.antigorite_stable(press, T)
        elif kind == HYDROUS_OUT:                       # Grove et al. (2009)
            r = Tc >= 880.0 - 35e-9 * (depth - 62e3) * (depth - 62e3)
        elif kind == COMPACTION:
            r = Tc >= 80.0 and depth >= 2e3
        elif kind == METASEDIMENT:
            r = Tc >= 250.0 or depth >= 7e3
        elif kind == SCHIST:                            # Wei, Powell & Clarke (2004)
            r = press >= 0.88e9 - (0.88e9 - 0.704e9) * (710.8 - Tc) / (710.8 - 662.3)
        return r

    @qd.func
    def convert(self, m, to):
        e, mt = self.m_elem[m], self.m_mt[m]
        self.m_mt[m] = to
        qd.atomic_add(self.counts[e, mt], -1)
        qd.atomic_add(self.counts[e, to], 1)
        self.changed[e] = 1

    @qd.func
    def phase_changes(self, ne, nm, ntn, ncell):        # subduction_phase_changes, phasechanges.cxx:348
        """Pass 1: every rule except mantle -> serpentinite; a wet-crust marker that turns into
        something else drops its grid cell's dominance. Then the cells with a dominant cell at most
        wet_crust_steps below, and pass 2: mantle -> serpentinite there, inside the antigorite
        field, no deeper than serpentinization_max_depth. Last, refresh_elem_cache for the
        elements whose markers changed."""
        for m in range(nm):
            mt = self.m_mt[m]
            kind = self.rule_kind[mt]
            if kind >= 0 and not (qd.static(self.serpentinize) and mt == self.mantle_mt):
                Z, press, T = self.marker_zpt(m, ntn)
                if self.rule_applies(kind, qd.max(0.0, -Z), press, T):
                    to = self.rule_to[mt]
                    self.convert(m, to)
                    if qd.static(self.serpentinize):
                        if self.wet_crust[mt] == 1 and self.wet_crust[to] == 0 and self.m_cell[m] >= 0:
                            self.dominant[self.m_cell[m]] = 0
        if qd.static(self.serpentinize):
            for c in range(ncell):                      # VirtualTopology::cells_with_dominant_below
                level, below = c % self.grid_levels, 0
                for k in range(1, self.wet_crust_steps + 1):
                    if k <= level and self.dominant[c - k] == 1:
                        below = 1
                self.below[c] = below
            for m in range(nm):
                cell = self.m_cell[m]
                if self.m_mt[m] == self.mantle_mt and cell >= 0:
                    if self.below[cell] == 1:
                        Z, press, T = self.marker_zpt(m, ntn)
                        if qd.max(0.0, -Z) <= self.p_serpentinization_max_depth and self.antigorite_stable(press, T):
                            self.convert(m, self.serpentinite_mt)
        for e in range(ne):                             # refresh_elem_cache, matprops.cxx:313
            if self.changed[e] == 1:
                self.changed[e] = 0
                total = 0.0
                for k in qd.static(range(self.nmat)):
                    total += self.counts[e, k]
                inv_K, inv_G, phi, cp, kc = 0.0, 0.0, 0.0, 0.0, 0.0
                for k in qd.static(range(self.nmat)):
                    share = self.counts[e, k] / total
                    self.markers[e, k] = share
                    inv_K += share / self.mat["bulk_modulus"][k]
                    inv_G += share / self.mat["shear_modulus"][k]
                    phi += share * self.mat["porosity"][k]
                    cp += share * self.mat["heat_capacity"][k]
                    kc += share * self.mat["therm_cond"][k]
                self.bulkm[e], self.shearm[e], self.phi[e], self.cp[e], self.k[e] = 1.0 / inv_K, 1.0 / inv_G, phi, cp, kc

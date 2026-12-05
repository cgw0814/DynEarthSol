"""output.cxx: the averaged fields (sim.is_outputting_averaged_fields, the default).

DynEarthSol averages over each window of mesh.quality_check_step_interval steps, and adds to
the window in every step. The GPU does the same in its steps. The window's buffers come with
the state from gpu_bridge.hpp and go back with the result.

Coordinates and strain at the start of the window are kept as name_h + name_l like the fields
themselves: an average velocity is the small difference of two large coordinates.
"""
import quadrants as qd


class Output:
    @qd.func
    def average_fields(self, nn, ne, mode):                      # output.cxx: Output::average_fields
        """mode 1: the first step of a window (steps % interval == 1). mode 2: a later step."""
        for n in range(nn):
            if mode == 1:
                self.avg_coord0_h[n] = self.coord_h[n]
                self.avg_coord0_l[n] = self.coord_l[n]
        for e in range(ne):
            if mode == 1:
                self.avg_strain0_h[e] = self.strain_h[e]
                self.avg_strain0_l[e] = self.strain_l[e]
                self.avg_stress[e] = self.stress_h[e] + self.stress_l[e]
                self.avg_dpls[e] = 0.0
            elif mode == 2:
                self.avg_stress[e] += self.stress_h[e] + self.stress_l[e]
                self.avg_dpls[e] += self.delta_plstrain[e]

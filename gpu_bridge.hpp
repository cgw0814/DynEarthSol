// The link between DynEarthSol (C++, CPU) and the Python time-step kernels (GPU).
//
// run.py starts DynEarthSol with two pipes, given in DES_GPU_FDS="write_fd,read_fd".
// Before a step, gpu_advance() sends the whole state to Python, waits while the GPU runs
// as many steps as it may, and reads the new state back. It always stops one step before
// an output, a mesh quality check or the end. DynEarthSol does that last step itself, so
// markers, output, remeshing and everything else that is rare stay unchanged C++.
// Phase changes (every 10 steps): the GPU makes those of phases_on_gpu() itself, on the
// markers sent with the state and returned with it (fill_phases, receive_phases); for other
// options it sends the coordinates, temperature and stress at those steps, phase_changes()
// runs here, and the rows of elemmarkers that changed go back (answer_phase_changes).
//
// Without DES_GPU_FDS and DES_GPU_SNAP nothing here does anything.
//
// DES_GPU_SNAP="prefix:1000,1001,iso0" writes the state after those steps (or before those
// rounds of the isostasy adjustment) to prefix.1000.state ... for check.py.
//
// Included once, by dynearthsol.cxx.
#ifndef DES_GPU_BRIDGE_HPP
#define DES_GPU_BRIDGE_HPP
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <sstream>
#include <string>
#include <vector>

#include "markerset.hpp"
#include "mesh.hpp"
#include "phasechanges.hpp"

namespace gpu {

const int min_steps = 20;       // fewer steps than this are not worth a trip to the GPU

struct Link {
    FILE *out = nullptr, *in = nullptr;
    std::string snap_prefix;
    std::vector<std::string> snaps;
    Link() {
        if (const char* s = std::getenv("DES_GPU_FDS")) {
            int w, r;
            if (std::sscanf(s, "%d,%d", &w, &r) == 2) { out = fdopen(w, "wb"); in = fdopen(r, "rb"); }
            if (!out || !in) { std::cerr << "Error: DES_GPU_FDS is not usable: " << s << '\n'; std::exit(1); }
        }
        if (const char* s = std::getenv("DES_GPU_SNAP")) {
            std::string a(s), item;
            const std::size_t c = a.rfind(':');
            snap_prefix = a.substr(0, c);
            std::stringstream list(a.substr(c + 1));
            while (std::getline(list, item, ',')) snaps.push_back(item);
        }
    }
};
static Link& link() { static Link l; return l; }

// Options that the Python kernels do not have. An empty answer means the model can run.
static std::string unsupported(const Param& p, const Variables& var)
{
    std::ostringstream s;
    auto no = [&](bool bad, const char* what) { if (bad) s << "  - " << what << '\n'; };
#ifdef THREED
    no(true, "3D (use the 2D program)");
#endif
    const int r = p.mat.rheol_type;
    no(r != MatProps::rh_elastic && r != MatProps::rh_maxwell && r != MatProps::rh_ep && r != MatProps::rh_evp,
       "mat.rheology_type other than elastic, maxwell, elasto-plastic, elasto-visco-plastic");
    no(p.mat.is_plane_strain, "mat.is_plane_strain = yes");
    no(p.monitor.enabled, "monitor.enabled = yes");
    no(p.control.has_PT, "control.has_PT = yes");
    no(p.control.has_hydraulic_diffusion, "control.has_hydraulic_diffusion = yes");
    no(!p.control.is_quasi_static, "control.is_quasi_static = no");
    no(!p.control.has_moving_mesh, "control.has_moving_mesh = no");
    no(p.control.use_global_velocity_scaling, "control.use_global_velocity_scaling = yes");
    no(p.control.fixed_dt != 0, "control.fixed_dt");
    no(p.control.surface_process_option != 0 && p.control.surface_process_option != 1 && p.control.surface_process_option != 102,
       "control.surface_process_option other than 0, 1 and 102");
    no(p.control.damping_option != 1, "control.damping_option other than 1");
    no(p.control.iterative_return_mapping_option != 0, "control.iterative_return_mapping_option other than 0");
    no(p.ic.has_body_force_adjustment, "ic.has_body_force_adjustment = yes");
    no(p.control.has_shear_heating, "control.has_shear_heating = yes");
    no(p.control.has_thermal_pressurization, "control.has_thermal_pressurization = yes");
    no(p.control.has_darcy_heat_advection, "control.has_darcy_heat_advection = yes");
    no(p.control.has_highpass_damping, "control.has_highpass_damping = yes");
    no(p.heat_point_sources.enabled, "heat point sources (heat_source.*)");
    no(p.source.slip_option != 0, "slip_source.slip_option");
    no(!p.mat.ti_stiffness.empty() || !p.mat.ti_viscosity_ratios.empty() || var.mat->has_conductivity_shape,
       "material anisotropy (mat.ti_*, mat.conductivity_factor_tensor)");
    no(var.material_fractions, "material volume fractions (mesh.conservative_material_remap after a remesh)");
    const BC& b = p.bc;
    no((b.vbc_x0 != 1 && b.vbc_x0 != 3) || (b.vbc_x1 != 1 && b.vbc_x1 != 3), "bc.vbc_x0 or bc.vbc_x1 other than 1 and 3");
    no((b.vbc_z0 != 0 && b.vbc_z0 != 1 && b.vbc_z0 != 3) || (b.vbc_z1 != 0 && b.vbc_z1 != 1 && b.vbc_z1 != 3),
       "bc.vbc_z0 or bc.vbc_z1 other than 0, 1 and 3");
    no(b.vbc_val_z1_loading_period < 1e300, "bc.vbc_val_z1_loading_period");
    no(b.bottom_shear_zone_thickness > 0, "bc.bottom_shear_zone_thickness");
    no(b.bending_rate != 0, "bc.bending_rate");
    no(b.has_elastic_foundation, "bc.has_elastic_foundation = yes");
    no(b.consistent_pressure_load, "bc.consistent_pressure_load = yes");
    no(b.has_nondefault_temperature_boundary, "temperature boundaries other than the surface temperature (bc.tbc_*)");
    bool uniform = true, letters = false, traction = false, oblique = false;
    for (int i = 0; i < 4; ++i)
        uniform = uniform && var.vbc_vertical_ratio_x0[i] == 1 && var.vbc_vertical_ratio_x1[i] == 1;
    // With letters the integer codes above read 0, which is not what the side holds.
    for (int i = 0; i < nbdrytypes; ++i) letters = letters || !b.vbc_text[i].empty();
    for (int i = 0; i < nbdrytypes_hydro; ++i) {
        traction = traction || b.side[i].stress_axis >= 0;
        for (int d = 0; d < NDIMS; ++d) traction = traction || b.side[i].type[d] == 't';
    }
    for (int i = iboundn0; i <= iboundn3; ++i) oblique = oblique || (var.bfacets[i] && !var.bfacets[i]->empty());
    no(!uniform, "wall velocities that change with depth (bc.vbc_val_x0_ratio0 ...)");
    no(letters, "boundary conditions given as letters (bc.vbc_* = vft ...); use the integer codes");
    no(traction, "tractions on a side (bc.stress_bc_* or t in bc.vbc_*)");
    no(oblique, "oblique boundaries (n0 to n3)");
    return s.str();
}

// A state is a text header ("p name value", "a name type rows columns", "end"), then the arrays.
struct State {
    std::ostringstream head;
    std::vector<std::vector<char>> data;
    State() { head.precision(17); head << "DESGPU 1\n"; }
    template <class T> void par(const char* name, T v) { head << "p " << name << ' ' << +v << '\n'; }
    template <class T, class F> void arr(const char* name, std::size_t rows, int cols, F get) {
        head << "a " << name << (sizeof(T) == 8 ? " d " : " i ") << rows << ' ' << cols << '\n';
        data.emplace_back(rows * cols * sizeof(T));
        T* q = reinterpret_cast<T*>(data.back().data());
        #pragma omp parallel for
        for (long i = 0; i < (long)rows; ++i)
            for (int c = 0; c < cols; ++c) q[i * cols + c] = get(i, c);
    }
    void write(FILE* f) {
        const std::string h = head.str() + "end\n";
        bool ok = std::fwrite(h.data(), 1, h.size(), f) == h.size();
        for (auto& d : data) ok = ok && std::fwrite(d.data(), 1, d.size(), f) == d.size();
        if (!ok || std::fflush(f) != 0) { std::cerr << "Error: cannot write the state for the GPU\n"; std::exit(1); }
    }
};

// The averaging buffers of Output (Output::average_fields in output.cxx). DynEarthSol adds to
// them in every step, so the GPU does the same in its steps: they go with the state, and back.
struct OutputAccess {
    static bool on(const Variables& var)
    {
        return var.output && var.output->param_.sim.is_outputting_averaged_fields && var.output->average_interval > 1;
    }
    static void send(State& s, const Variables& var)
    {
        const Output& o = *var.output;
        s.par("average_interval", o.average_interval);
        s.par("avg_time0", o.time0);
        s.arr<double>("avg_coord0", o.coord0.size(), NDIMS, [&](long i, int c) { return o.coord0[i][c]; });
        s.arr<double>("avg_strain0", o.strain0.size(), NSTR, [&](long i, int c) { return o.strain0[i][c]; });
        s.arr<double>("avg_stress", o.stress_avg.size(), NSTR, [&](long i, int c) { return o.stress_avg[i][c]; });
        s.arr<double>("avg_dpls", o.delta_plstrain_avg.size(), 1, [&](long i, int) { return o.delta_plstrain_avg[i]; });
    }
    // After the GPU steps: the time and whether the GPU has a window (else nothing changed), then the arrays.
    static bool receive(Variables& var, FILE* in)
    {
        Output& o = *var.output;
        const int nn = var.nnode, ne = var.nelem;
        double h[2];
        if (std::fread(h, 8, 2, in) != 2) return false;
        if (h[1] == 0) return true;
        std::vector<double> b(std::size_t(nn) * NDIMS + 2 * std::size_t(ne) * NSTR + ne);
        if (std::fread(b.data(), 8, b.size(), in) != b.size()) return false;
        const double* q = b.data();
        o.time0 = h[0];
        o.window_opened_ = true; o.awaits_window_ = false;   // as Output::average_fields on a window's first step
        o.coord0.resize(nn, false); o.coord0.load_from_buffer(q, nn); q += std::size_t(nn) * NDIMS;
        o.strain0.resize(ne, false); o.strain0.load_from_buffer(q, ne); q += std::size_t(ne) * NSTR;
        o.stress_avg.resize(ne, false); o.stress_avg.load_from_buffer(q, ne); q += std::size_t(ne) * NSTR;
        o.delta_plstrain_avg.assign(q, q + ne);
        return true;
    }
};

// The phase changes the GPU makes itself (port/phasechanges.py): option 3 with the element's
// mean stress as pressure and without the wet-crust margin. Other options go through
// answer_phase_changes at each of their steps.
static bool phases_on_gpu(const Param& p)
{
    return p.mat.nmat > 1 && p.mat.phase_change_option == 3 && p.mat.phase_change_pressure_option == 0
           && p.mat.serpentinization_wet_crust_margin < 0;
}

// What the GPU needs for its phase changes: the markers (element, barycentric coordinates,
// material, serpentinization-grid cell), the grid's wet-crust-dominant cells, and the rules.
static void fill_phases(State& s, const Param& p, const Variables& var)
{
    const MarkerSet& ms = *var.markersets[0];
    const int n = ms.get_nmarkers(), nmat = p.mat.nmat;
    const bool serp = uses_serpentinization_grid(p);
    const VirtualTopology* vt = serp ? var.vtopo : nullptr;
    int_vec kind, to, wet;
    phase_change_rule_table(p, kind, to, wet);
    int nsteps = 0;                                     // wet_crust_walk_steps() in phasechanges.cxx
    if (vt)
        for (double d = vt->cell_size(); d <= p.mat.serpentinization_thickness && nsteps < vt->num_cells(); d += vt->cell_size())
            ++nsteps;
    s.par("phases_on_gpu", 1); s.par("serpentinize", vt ? 1 : 0); s.par("wet_crust_steps", nsteps);
    s.par("grid_levels", vt ? vt->num_levels() : 1);
    s.par("serpentinization_max_depth", p.mat.serpentinization_max_depth);
    s.par("mattype_mantle", p.mat.mattype_mantle); s.par("mattype_serpentinite", p.mat.mattype_serpentinite);
    s.arr<int32_t>("rule_kind", nmat, 1, [&](long i, int) { return kind[i]; });
    s.arr<int32_t>("rule_to", nmat, 1, [&](long i, int) { return to[i]; });
    s.arr<int32_t>("wet_crust", nmat, 1, [&](long i, int) { return wet[i]; });
    s.arr<int32_t>("marker_elem", n, 1, [&](long m, int) { return ms.get_elem(m); });
    s.arr<double>("marker_eta", n, NODES_PER_ELEM, [&](long m, int c) { return ms.get_eta(m, c); });
    s.arr<int32_t>("marker_mattype", n, 1, [&](long m, int) { return ms.get_mattype(m); });
    s.arr<int32_t>("marker_cell", n, 1, [&](long m, int) { return vt && m < vt->num_labels() ? vt->label_cell(m) : -1; });
    s.arr<int32_t>("grid_dominant", vt ? vt->num_cells() : 0, 1, [&](long c, int) { return vt->is_dominant(c) ? 1 : 0; });
}

// The GPU's phase changes back: the markers' materials, elemmarkers and the grid's dominant cells.
static bool receive_phases(const Param& p, Variables& var)
{
    MarkerSet& ms = *var.markersets[0];
    const int n = ms.get_nmarkers(), ne = var.nelem, nmat = p.mat.nmat;
    VirtualTopology* vt = uses_serpentinization_grid(p) ? var.vtopo : nullptr;
    const int ncell = vt ? vt->num_cells() : 0;
    std::vector<int32_t> mt(n), counts(std::size_t(ne) * nmat), dom(ncell);
    if (std::fread(mt.data(), 4, n, link().in) != std::size_t(n) ||
        std::fread(counts.data(), 4, counts.size(), link().in) != counts.size() ||
        std::fread(dom.data(), 4, ncell, link().in) != std::size_t(ncell)) return false;
    for (int m = 0; m < n; ++m) ms.set_mattype(m, mt[m]);
    for (int e = 0; e < ne; ++e)
        for (int k = 0; k < nmat; ++k) (*var.elemmarkers)[e][k] = counts[std::size_t(e) * nmat + k];
    for (int c = 0; c < ncell; ++c)
        if (!dom[c] && vt->is_dominant(c)) vt->invalidate_dominant_cell(c);
    return true;
}

static void fill(State& s, const Param& p, const Variables& var)
{
    const int nn = var.nnode, ne = var.nelem, nmat = p.mat.nmat;
    s.par("steps", var.steps); s.par("time", var.time); s.par("dt", var.dt);
    s.par("rheol_type", p.mat.rheol_type); s.par("phase_change_option", p.mat.nmat > 1 ? p.mat.phase_change_option : 0);
    s.par("gravity", p.control.gravity); s.par("damping_factor", p.control.damping_factor);
    s.par("dt_fraction", p.control.dt_fraction); s.par("inertial_scaling", p.control.inertial_scaling);
    s.par("max_vbc_val", var.max_vbc_val);
    s.par("is_using_mixed_stress", p.control.is_using_mixed_stress);
    s.par("has_thermal_diffusion", p.control.has_thermal_diffusion);
    s.par("surface_temperature", p.bc.surface_temperature);
    s.par("visc_min", p.mat.visc_min); s.par("visc_max", p.mat.visc_max);
    s.par("tension_max", p.mat.tension_max); s.par("therm_diff_max", p.mat.therm_diff_max);
    s.par("vbc_x0", p.bc.vbc_x0); s.par("vbc_x1", p.bc.vbc_x1); s.par("vbc_z0", p.bc.vbc_z0); s.par("vbc_z1", p.bc.vbc_z1);
    s.par("vbc_val_x0", p.bc.vbc_val_x0); s.par("vbc_val_x1", p.bc.vbc_val_x1);
    s.par("vbc_val_z0", p.bc.vbc_val_z0); s.par("vbc_val_z1", p.bc.vbc_val_z1);
    s.par("has_winkler_foundation", p.bc.has_winkler_foundation); s.par("has_water_loading", p.bc.has_water_loading);
    s.par("winkler_delta_rho", p.bc.winkler_delta_rho); s.par("sea_water_density", p.bc.sea_water_density);
    s.par("surf_base_level", p.control.surf_base_level); s.par("compensation_pressure", var.compensation_pressure);
    s.par("zlength", p.mesh.zlength);
    s.par("surface_process_option", p.control.surface_process_option); s.par("characteristic_speed", p.control.characteristic_speed);
    s.par("surface_diffusivity", p.control.surface_diffusivity);
    s.par("surf_diff_ratio_terrig", p.control.surf_diff_ratio_terrig); s.par("surf_diff_ratio_marine", p.control.surf_diff_ratio_marine);
    // surface_process_option 102
    s.par("terrig_sediment_area", p.control.terrig_sediment_area); s.par("terrig_sediment_diffusivity", p.control.terrig_sediment_diffusivity);
    s.par("terrig_depth_coefficient", p.control.terrig_depth_coefficient);
    s.par("hemipelagic_sedimentation_rate", p.control.hemipelagic_sedimentation_rate); s.par("hemipelagic_max_depth", p.control.hemipelagic_max_depth);
    s.par("hemipelagic_width", p.control.hemipelagic_width);
    s.par("pelagic_sedimentation_rate", p.control.pelagic_sedimentation_rate); s.par("pelagic_increasing_width", p.control.pelagic_increasing_width);

    // one value per rock type
    auto mat = [&](const char* name, const double_vec& a) {
        s.arr<double>(name, nmat, 1, [&](long m, int) { return a.empty() ? 0. : a.size() == 1 ? a[0] : a[m]; });
    };
    const Mat& m = p.mat;
    mat("rho0", m.rho0); mat("alpha", m.alpha); mat("bulk_modulus", m.bulk_modulus); mat("shear_modulus", m.shear_modulus);
    mat("heat_capacity", m.heat_capacity); mat("therm_cond", m.therm_cond);
    mat("visc_exponent", m.visc_exponent); mat("visc_coefficient", m.visc_coefficient);
    mat("visc_activation_energy", m.visc_activation_energy); mat("visc_activation_volume", m.visc_activation_volume);
    mat("pls0", m.pls0); mat("pls1", m.pls1); mat("cohesion0", m.cohesion0); mat("cohesion1", m.cohesion1);
    mat("friction_angle0", m.friction_angle0); mat("friction_angle1", m.friction_angle1);
    mat("dilation_angle0", m.dilation_angle0); mat("dilation_angle1", m.dilation_angle1);

    // how the speeds of the left and right wall change with time
    auto table = [&](const char* name, const double_vec& a, double unit) {
        s.arr<double>(name, a.size(), 1, [&](long i, int) { return a[i] * unit; });
    };
    table("vbc_period_x0_time", p.bc.vbc_period_x0_time_in_yr, YEAR2SEC); table("vbc_period_x0_ratio", p.bc.vbc_period_x0_ratio, 1);
    table("vbc_period_x1_time", p.bc.vbc_period_x1_time_in_yr, YEAR2SEC); table("vbc_period_x1_ratio", p.bc.vbc_period_x1_ratio, 1);

    s.arr<double>("coord", nn, NDIMS, [&](long i, int c) { return (*var.coord)[i][c]; });
    s.arr<double>("vel", nn, NDIMS, [&](long i, int c) { return (*var.vel)[i][c]; });
    s.arr<double>("temperature", nn, 1, [&](long i, int) { return (*var.temperature)[i]; });
    s.arr<int32_t>("bcflag", nn, 1, [&](long i, int) { return (int32_t)(*var.bcflag)[i]; });
    s.arr<int32_t>("connectivity", ne, NODES_PER_ELEM, [&](long i, int c) { return (*var.connectivity)[i][c]; });
    s.arr<double>("stress", ne, NSTR, [&](long i, int c) { return (*var.stress)[i][c]; });
    s.arr<double>("strain", ne, NSTR, [&](long i, int c) { return (*var.strain)[i][c]; });
    s.arr<double>("plstrain", ne, 1, [&](long i, int) { return (*var.plstrain)[i]; });
    s.arr<double>("dvol", ne, 1, [&](long i, int) { return (*var.volume)[i] / (*var.volume_old)[i] - 1; });
    s.arr<double>("radiogenic_source", ne, 1, [&](long i, int) { return (*var.radiogenic_source)[i]; });
    s.arr<int32_t>("elemmarkers", ne, nmat, [&](long i, int c) { return (*var.elemmarkers)[i][c]; });
    s.arr<int32_t>("top_elems", var.ntop_elems, 1, [&](long i, int) { return (*var.top_elems)[i]; });
    // boundary facets: element, first node, second node
    auto facets = [&](const char* name, int ib) {
        const auto& f = *var.bfacets[ib];
        s.arr<int32_t>(name, f.size(), 3, [&](long i, int c) {
            return c == 0 ? f[i].first : (*var.connectivity)[f[i].first][NODE_OF_FACET[f[i].second][c - 1]]; });
    };
    facets("facets_z0", iboundz0); facets("facets_z1", iboundz1);
    // surface: nodes from left to right, height and volume added by erosion and sedimentation so far
    const SurfaceInfo& sf = var.surfinfo;
    s.arr<int32_t>("top_nodes", sf.ntop, 1, [&](long i, int) { return (*sf.top_nodes)[i]; });
    s.arr<double>("dhacc", nn, 1, [&](long i, int) { return (*sf.dhacc)[i]; });
    s.arr<double>("edvacc_surf", sf.etop, 1, [&](long i, int) { return (*sf.edvacc_surf)[i]; });
    if (OutputAccess::on(var)) OutputAccess::send(s, var);
    if (phases_on_gpu(p)) fill_phases(s, p, var);
}

static void snapshot(const Param& p, const Variables& var, const std::string& tag)
{
    for (const std::string& t : link().snaps) {
        if (t != tag) continue;
        const std::string fn = link().snap_prefix + "." + tag + ".state";
        FILE* f = std::fopen(fn.c_str(), "wb");
        if (!f) { std::perror(fn.c_str()); std::exit(1); }
        State s; fill(s, p, var); s.write(f);
        std::fclose(f);
    }
}

// A request of the GPU in the middle of a run, at a step with phase changes: read the
// coordinates, temperature and stress, run phase_changes() as the main loop does at that
// step, and send back the rows of elemmarkers it changed (count, then element and counts).
static bool answer_phase_changes(const Param& p, Variables& var, const double* h)
{
    const int nn = var.nnode, ne = var.nelem, nmat = p.mat.nmat;
    std::vector<double> coord(2 * nn), T(nn), stress(3 * ne);
    if (std::fread(coord.data(), 8, coord.size(), link().in) != coord.size() ||
        std::fread(T.data(), 8, T.size(), link().in) != T.size() ||
        std::fread(stress.data(), 8, stress.size(), link().in) != stress.size()) return false;
    var.coord->load_from_buffer(coord.data(), nn);
    std::copy(T.begin(), T.end(), var.temperature->begin());
    var.stress->load_from_buffer(stress.data(), ne);
    const int steps = var.steps;
    const double time = var.time;
    var.steps = int(h[1]); var.time = h[2];
    static std::vector<int32_t> before;                 // elemmarkers before, flat: one copy, no allocation per element
    before.resize(std::size_t(ne) * nmat);
    for (int e = 0; e < ne; ++e)
        std::copy((*var.elemmarkers)[e].begin(), (*var.elemmarkers)[e].end(), before.begin() + std::size_t(e) * nmat);
    phase_changes(p, var);
    var.steps = steps; var.time = time;
    std::vector<int32_t> rows;
    for (int e = 0; e < ne; ++e) {
        const int_vec& now = (*var.elemmarkers)[e];
        if (std::equal(now.begin(), now.end(), before.begin() + std::size_t(e) * nmat)) continue;
        rows.push_back(e);
        rows.insert(rows.end(), now.begin(), now.end());
    }
    const int32_t n = int32_t(rows.size() / (1 + nmat));
    std::fwrite(&n, 4, 1, link().out);
    if (n) std::fwrite(rows.data(), 4, rows.size(), link().out);
    std::fflush(link().out);
    return true;
}

// Send the state, let the GPU run up to nsteps steps but not past time t_stop, read it back.
static void exchange(const Param& p, Variables& var, const char* mode, int nsteps, double t_stop)
{
    static bool checked = false;
    if (!checked) {
        checked = true;
        const std::string bad = unsupported(p, var);
        if (!bad.empty()) {
            std::cerr << "Error: the GPU version does not support these settings of the model:\n" << bad;
            std::exit(1);
        }
    }
    const int nn = var.nnode, ne = var.nelem;
    // the grid subduction_phase_changes() would build itself when a restart brought none
    if (phases_on_gpu(p) && uses_serpentinization_grid(p) && var.vtopo == nullptr) build_serpentinization_grid(p, var);
    State s;
    s.par(mode, 1); s.par("nsteps", nsteps); s.par("t_stop", t_stop);
    fill(s, p, var);
    s.write(link().out);

    double h[4];        // steps done, time, dt, sum of the sizes as a check; -1, step, time, ... asks for phase changes
    bool ok = std::fread(h, 8, 4, link().in) == 4;
    while (ok && h[0] == -1)
        ok = answer_phase_changes(p, var, h) && std::fread(h, 8, 4, link().in) == 4;
    ok = ok && h[3] == double(nn) + ne;
    auto read = [&](std::size_t n) {
        std::vector<double> b(n);
        ok = ok && std::fread(b.data(), 8, n, link().in) == n;
        return b;
    };
    const std::vector<double> coord = read(2 * nn), vel = read(2 * nn), T = read(nn),
        stress = read(3 * ne), strain = read(3 * ne), pls = read(ne), dvol = read(ne),
        dhacc = read(nn), edvacc = read(var.surfinfo.etop);
    if (OutputAccess::on(var)) ok = ok && OutputAccess::receive(var, link().in);
    if (phases_on_gpu(p)) ok = ok && receive_phases(p, var);
    if (!ok) { std::cerr << "Error: the GPU program stopped\n"; std::exit(1); }
    var.coord->load_from_buffer(coord.data(), nn); var.vel->load_from_buffer(vel.data(), nn);
    var.stress->load_from_buffer(stress.data(), ne); var.strain->load_from_buffer(strain.data(), ne);
    std::copy(T.begin(), T.end(), var.temperature->begin());
    std::copy(pls.begin(), pls.end(), var.plstrain->begin());
    std::copy(dhacc.begin(), dhacc.end(), var.surfinfo.dhacc->begin());
    std::copy(edvacc.begin(), edvacc.end(), var.surfinfo.edvacc_surf->begin());
    // what follows from the above, so that DynEarthSol can go on by itself
    compute_volume(*var.coord, *var.connectivity, *var.volume);
    for (int e = 0; e < ne; ++e) (*var.volume_old)[e] = (*var.volume)[e] / (1 + dvol[e]);
    compute_mass(p, var, var.max_vbc_val, *var.volume_n, *var.mass, *var.tmass, *var.hmass, *var.ymass, *var.tmp_result);
    if (std::strcmp(mode, "isostasy") == 0) return;
    var.steps += int(h[0]); var.time = h[1]; var.dt = h[2];
}

// Called at the top of the main loop.
static void advance(const Param& p, Variables& var, int next_frame)
{
    if (!link().snaps.empty()) snapshot(p, var, std::to_string(var.steps));
    if (!link().out) return;
    const int q = p.mesh.quality_check_step_interval;
    int64_t stop = std::min<int64_t>(p.sim.max_steps, (int64_t(var.steps) / q + 1) * q);
    if (p.sim.output_step_interval != std::numeric_limits<int>::max())
        stop = std::min(stop, var.output_start_step + int64_t(next_frame) * p.sim.output_step_interval);
    double t_stop = p.sim.max_time_in_yr * YEAR2SEC;
    if (p.sim.output_time_interval_in_yr != std::numeric_limits<double>::max())
        t_stop = std::min(t_stop, var.output_start_time + next_frame * p.sim.output_time_interval_in_yr * YEAR2SEC);
    if (std::min(double(stop - var.steps - 1), (t_stop - var.time) / var.dt) < min_steps) return;
    exchange(p, var, "run", int(stop - var.steps - 1), t_stop);
}

// Called before the isostasy loop; returns how many of its rounds are done.
static int isostasy(const Param& p, Variables& var, int rounds)
{
    if (!link().out || rounds <= min_steps) return 0;
    exchange(p, var, "isostasy", rounds - 1, 0);
    return rounds - 1;
}

} // namespace gpu
#endif

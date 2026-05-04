/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

// General includes common to most GR problems
#include "BosonStarLevel.hpp"
#include "BoxLoops.hpp"
#include "GammaCalculator.hpp"
#include "NanCheck.hpp"
#include "PositiveChiAndAlpha.hpp"
#include "TraceARemoval.hpp"

// For RHS update
#include "MatterCCZ4.hpp"

// For constraints calculation
#include "NewConstraints.hpp"
#include "NewMatterConstraints.hpp"

// For tag cells
#include "ComplexPhiAndChiExtractionTaggingCriterion.hpp"

// Problem specific includes
#include "BosonStar.hpp"
#include "ComplexPotential.hpp"
#include "ComplexScalarField.hpp"
#include "ComputePack.hpp"
#include "SetValue.hpp"

// For mass extraction
#include "ADMMass.hpp"
//#include "Density.hpp"
#include "EMTensor.hpp"
#include "MomFluxCalc.hpp"
#include "SourceIntPreconditioner.hpp"
//#include "MassExtraction.hpp"

// For GW extraction
#include "MatterWeyl4.hpp"
#include "WeylExtraction.hpp"

// For Noether Charge calculation
#include "NoetherCharge.hpp"
#include "SmallDataIO.hpp"

// For Star Tracking
// #include "GaussianFitTracking.hpp" // obsolete
// star tracking now included in BosonStarLevel.hpp in STAMR.hpp

// For Ang Mom Integrating
#include "AngMomFlux.hpp"

// for chombo grid Functions
#include "AMRReductions.hpp"
#include "FilesystemTools.hpp"
#include "InterpolationQuery.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <vector>

namespace
{
static const std::string DATA_DIR = "data";

inline void ensure_data_dir()
{
    if (!FilesystemTools::directory_exists(DATA_DIR))
    {
        FilesystemTools::mkdir_recursive(DATA_DIR);
    }
}

inline std::string data_prefix(const std::string &name)
{
    return DATA_DIR + "/" + name;
}

inline void force_data_output_path(SphericalExtraction::params_t &params)
{
    params.data_path = DATA_DIR + "/";
    params.extraction_path = DATA_DIR + "/";
}


inline double quiet_nan()
{
    return std::numeric_limits<double>::quiet_NaN();
}

inline bool finite_value(double x)
{
    return std::isfinite(x);
}

inline double safe_max(const std::vector<double> &v)
{
    double out = -std::numeric_limits<double>::infinity();
    for (double x : v)
    {
        if (finite_value(x)) out = std::max(out, x);
    }
    return finite_value(out) ? out : quiet_nan();
}

inline double safe_sum_positive(const std::vector<double> &v)
{
    double out = 0.0;
    for (double x : v)
    {
        if (finite_value(x) && x > 0.0) out += x;
    }
    return out;
}

inline int nearest_index_to_zero_coord(const std::vector<double> &coord,
                                       double centre)
{
    int idx = 0;
    double best = std::numeric_limits<double>::infinity();
    for (int i = 0; i < coord.size(); ++i)
    {
        const double d = std::abs(coord[i] - centre);
        if (d < best)
        {
            best = d;
            idx = i;
        }
    }
    return idx;
}

struct AxisSample
{
    std::vector<double> coord;
    std::vector<double> rho;
    std::vector<double> mod_phi;
    std::vector<double> phi_re;
    std::vector<double> chi;
};

struct NodeAxisInfo
{
    int raw_count = 0;
    int valid_count = 0;
    double max_abs_phi = 0.0;
    double support_radius = 0.0;
    double sep12 = quiet_nan();
    double sep23 = quiet_nan();
    double sep13 = quiet_nan();
};

struct Morphology3DInfo
{
    double rho_max = 0.0;
    double x_rho_max = quiet_nan();
    double y_rho_max = quiet_nan();
    double z_rho_max = quiet_nan();
    double x_rho_max_rel = quiet_nan();
    double y_rho_max_rel = quiet_nan();
    double z_rho_max_rel = quiet_nan();
    double total_weight = 0.0;
    double F_axis = 0.0;
    double F_off = 0.0;
    double D_axis = 0.0;
    double R_rms = 0.0;
    double transverse_max_over_R = 0.0;
    double rho_max_rel = 1.0;
    double total_weight_rel = 1.0;
    double BS_binary_flag = 0.0;
    double binary_stage = 0.0;
    double bridge_ratio = quiet_nan();
    double sep_cm = quiet_nan();
    double N_peak_axis = 0.0;
    double N_peak_y = 0.0;
    double N_peak_z = 0.0;
    double N_node_x = 0.0;
    double N_node_y = 0.0;
    double N_node_z = 0.0;
    double N_node_exp_bin = 0.0;
    double N_node_excess_x = 0.0;
    double A_node = 0.0;
    double S_chain = 0.0;
    double S_ring = 0.0;
    double label_code = 0.0;
};

inline NodeAxisInfo analyze_nodes_on_axis(const AxisSample &axis,
                                          double centre,
                                          double min_abs_phi,
                                          double support_rel_tol,
                                          double lobe_rel_tol)
{
    NodeAxisInfo out;
    const int n = axis.coord.size();
    if (n < 3) return out;

    for (double x : axis.phi_re)
    {
        if (finite_value(x)) out.max_abs_phi = std::max(out.max_abs_phi, std::abs(x));
    }

    const double support_threshold = support_rel_tol * out.max_abs_phi;
    const double lobe_threshold = lobe_rel_tol * out.max_abs_phi;
    const double active_threshold = std::max(min_abs_phi, lobe_threshold);

    std::vector<double> zeros;
    for (int i = 0; i < n; ++i)
    {
        if (std::abs(axis.phi_re[i]) >= support_threshold)
        {
            out.support_radius = std::max(out.support_radius,
                                          std::abs(axis.coord[i] - centre));
        }
    }

    for (int i = 0; i < n - 1; ++i)
    {
        const double f0 = axis.phi_re[i];
        const double f1 = axis.phi_re[i + 1];
        if (!finite_value(f0) || !finite_value(f1)) continue;
        if (std::abs(f0) < min_abs_phi && std::abs(f1) < min_abs_phi) continue;
        if (f0 == 0.0 || f0 * f1 < 0.0)
        {
            out.raw_count += 1;
            if (std::max(std::abs(f0), std::abs(f1)) >= active_threshold)
            {
                const double denom = std::abs(f0) + std::abs(f1);
                double xzero = 0.5 * (axis.coord[i] + axis.coord[i + 1]);
                if (denom > 0.0)
                {
                    xzero = (std::abs(f1) * axis.coord[i] +
                             std::abs(f0) * axis.coord[i + 1]) / denom;
                }
                zeros.push_back(xzero);
            }
        }
    }

    out.valid_count = zeros.size();
    std::sort(zeros.begin(), zeros.end());
    if (zeros.size() >= 2) out.sep12 = std::abs(zeros[1] - zeros[0]);
    if (zeros.size() >= 3)
    {
        out.sep23 = std::abs(zeros[2] - zeros[1]);
        out.sep13 = std::abs(zeros[2] - zeros[0]);
    }
    return out;
}

inline int count_axis_peaks(const std::vector<double> &rho,
                            double threshold,
                            int min_separation)
{
    const int n = rho.size();
    if (n < 3) return 0;
    std::vector<int> peaks;
    for (int i = 1; i < n - 1; ++i)
    {
        if (!finite_value(rho[i])) continue;
        if (rho[i] >= threshold && rho[i] >= rho[i - 1] && rho[i] >= rho[i + 1])
        {
            if (peaks.empty() || i - peaks.back() >= min_separation)
            {
                peaks.push_back(i);
            }
            else if (rho[i] > rho[peaks.back()])
            {
                peaks.back() = i;
            }
        }
    }
    return peaks.size();
}

inline double max_side_peak(const AxisSample &xaxis, double centre, bool right_side)
{
    double out = 0.0;
    for (int i = 0; i < xaxis.coord.size(); ++i)
    {
        const bool right = xaxis.coord[i] >= centre;
        if (right == right_side && finite_value(xaxis.rho[i]))
        {
            out = std::max(out, xaxis.rho[i]);
        }
    }
    return out;
}

inline double compute_second_moment_axis(const AxisSample &axis, double centre)
{
    double w = 0.0;
    double m2 = 0.0;
    for (int i = 0; i < axis.coord.size(); ++i)
    {
        const double rho = axis.rho[i];
        if (finite_value(rho) && rho > 0.0)
        {
            const double dx = axis.coord[i] - centre;
            w += rho;
            m2 += rho * dx * dx;
        }
    }
    return (w > 0.0) ? std::sqrt(m2 / w) : 0.0;
}

inline Morphology3DInfo analyze_morphology_3d(
    const AxisSample &xaxis, const AxisSample &yaxis, const AxisSample &zaxis,
    const NodeAxisInfo &nx, const NodeAxisInfo &ny, const NodeAxisInfo &nz,
    double cx, double cy, double cz, bool is_binary, int eigen,
    double initial_rho_max, double initial_total_weight,
    double morphology_peak_rel_threshold, int morphology_peak_min_separation,
    double morphology_chain_score_threshold, double morphology_ring_score_threshold,
    double morphology_chain_axis_min, double morphology_chain_offaxis_factor,
    double morphology_bridge_threshold, double morphology_min_rho_rel,
    double morphology_min_weight_rel)
{
    Morphology3DInfo out;
    out.BS_binary_flag = is_binary ? 1.0 : 0.0;
    out.N_node_x = nx.valid_count;
    out.N_node_y = ny.valid_count;
    out.N_node_z = nz.valid_count;
    out.N_node_exp_bin = is_binary ? 2.0 * double(eigen) : double(eigen);
    out.N_node_excess_x = std::max(0.0, out.N_node_x - out.N_node_exp_bin);

    const double x_max = safe_max(xaxis.rho);
    const double y_max = safe_max(yaxis.rho);
    const double z_max = safe_max(zaxis.rho);
    out.rho_max = std::max(x_max, std::max(y_max, z_max));

    auto set_max_coord = [](const AxisSample &axis, double &coord_out)
    {
        double best = -std::numeric_limits<double>::infinity();
        coord_out = quiet_nan();
        for (int i = 0; i < axis.coord.size(); ++i)
        {
            if (finite_value(axis.rho[i]) && axis.rho[i] > best)
            {
                best = axis.rho[i];
                coord_out = axis.coord[i];
            }
        }
    };
    set_max_coord(xaxis, out.x_rho_max);
    set_max_coord(yaxis, out.y_rho_max);
    set_max_coord(zaxis, out.z_rho_max);
    out.x_rho_max_rel = out.x_rho_max - cx;
    out.y_rho_max_rel = out.y_rho_max - cy;
    out.z_rho_max_rel = out.z_rho_max - cz;

    const double sum_x = safe_sum_positive(xaxis.rho);
    const double sum_y = safe_sum_positive(yaxis.rho);
    const double sum_z = safe_sum_positive(zaxis.rho);
    out.total_weight = sum_x + sum_y + sum_z;
    if (out.total_weight > 0.0)
    {
        out.F_axis = sum_x / out.total_weight;
        out.F_off = (sum_y + sum_z) / out.total_weight;
    }

    out.D_axis = compute_second_moment_axis(xaxis, cx);
    const double Ry = compute_second_moment_axis(yaxis, cy);
    const double Rz = compute_second_moment_axis(zaxis, cz);
    out.R_rms = std::sqrt(0.5 * (Ry * Ry + Rz * Rz));
    out.transverse_max_over_R =
        (out.rho_max > 0.0) ? std::max(y_max, z_max) / out.rho_max : 0.0;

    out.rho_max_rel = (initial_rho_max > 0.0) ? out.rho_max / initial_rho_max : 1.0;
    out.total_weight_rel = (initial_total_weight > 0.0) ? out.total_weight / initial_total_weight : 1.0;

    const double peak_threshold = morphology_peak_rel_threshold * out.rho_max;
    out.N_peak_axis = count_axis_peaks(xaxis.rho, peak_threshold,
                                       morphology_peak_min_separation);
    out.N_peak_y = count_axis_peaks(yaxis.rho, peak_threshold,
                                    morphology_peak_min_separation);
    out.N_peak_z = count_axis_peaks(zaxis.rho, peak_threshold,
                                    morphology_peak_min_separation);

    const int centre_idx = nearest_index_to_zero_coord(xaxis.coord, cx);
    const double centre_rho = xaxis.rho[centre_idx];
    const double left_peak = max_side_peak(xaxis, cx, false);
    const double right_peak = max_side_peak(xaxis, cx, true);
    const double side_ref = std::min(left_peak, right_peak);
    if (side_ref > 0.0) out.bridge_ratio = centre_rho / side_ref;

    if (is_binary)
    {
        if (finite_value(out.bridge_ratio) && out.bridge_ratio >= morphology_bridge_threshold)
            out.binary_stage = 2.0;
        else
            out.binary_stage = 1.0;
    }

    out.sep_cm = quiet_nan();
    if (left_peak > 0.0 && right_peak > 0.0)
    {
        double lx = quiet_nan(), rx = quiet_nan();
        double lb = -1.0, rb = -1.0;
        for (int i = 0; i < xaxis.coord.size(); ++i)
        {
            if (!finite_value(xaxis.rho[i])) continue;
            if (xaxis.coord[i] < cx && xaxis.rho[i] > lb)
            {
                lb = xaxis.rho[i]; lx = xaxis.coord[i];
            }
            if (xaxis.coord[i] >= cx && xaxis.rho[i] > rb)
            {
                rb = xaxis.rho[i]; rx = xaxis.coord[i];
            }
        }
        if (finite_value(lx) && finite_value(rx)) out.sep_cm = std::abs(rx - lx);
    }

    out.A_node = out.N_node_x / (1.0 + 0.5 * (out.N_node_y + out.N_node_z));

    const double axial_peak_factor = std::max(0.0, out.N_peak_axis - 1.0);
    const double axial_fraction_factor = std::max(0.0, out.F_axis - morphology_chain_axis_min);
    const double transverse_factor = std::max(
        0.0, 1.0 - out.F_off / std::max(1.0e-12, morphology_chain_offaxis_factor));
    const double node_factor = 0.5 * out.N_node_excess_x;
    const double bridge_factor = (finite_value(out.bridge_ratio) &&
                                  out.bridge_ratio >= morphology_bridge_threshold) ? 1.0 : 0.0;

    out.S_chain = bridge_factor * (axial_peak_factor * axial_fraction_factor *
                                   (1.0 + transverse_factor) + node_factor);
    out.S_ring = std::max(0.0, out.F_off - out.F_axis) *
                 std::max(0.0, out.N_peak_y + out.N_peak_z - 1.0);

    const bool weak_tail = (out.rho_max_rel < morphology_min_rho_rel) ||
                           (out.total_weight_rel < morphology_min_weight_rel);
    const bool chain = (!weak_tail && out.S_chain >= morphology_chain_score_threshold);
    const bool ring = (!weak_tail && out.S_ring >= morphology_ring_score_threshold);

    if (weak_tail) out.label_code = 5.0;
    else if (chain && ring) out.label_code = 3.0;
    else if (chain) out.label_code = 1.0;
    else if (ring) out.label_code = 2.0;
    else out.label_code = 0.0;

    return out;
}

inline bool label_is_chain(double label)
{
    return (std::abs(label - 1.0) < 0.5) || (std::abs(label - 3.0) < 0.5);
}

inline bool label_is_ring(double label)
{
    return (std::abs(label - 2.0) < 0.5) || (std::abs(label - 3.0) < 0.5);
}

} // namespace

// Things to do at each advance step, after the RK4 is calculated
void BosonStarLevel::specificAdvance()
{
    // Enforce trace free A_ij and positive chi and alpha
    BoxLoops::loop(make_compute_pack(TraceARemoval(), PositiveChiAndAlpha()),
                   m_state_new, m_state_new, INCLUDE_GHOST_CELLS);

    // Check for nan's
    if (m_p.nan_check)
        BoxLoops::loop(NanCheck(), m_state_new, m_state_new,
                       EXCLUDE_GHOST_CELLS, disable_simd());
}

// Initial data for field and metric variables
void BosonStarLevel::initialData()
{
    CH_TIME("BosonStarLevel::initialData");
    if (m_verbosity)
        pout() << "BosonStarLevel::initialData " << m_level << endl;

    // First initialise a BosonStar object
    BosonStar boson_star(m_p.bosonstar_params, m_p.potential_params,
                         m_p.G_Newton, m_dx, m_verbosity);

    if (m_verbosity)
        pout() << "BosonStarLevel::initialData - Compute_1d_solution " << m_level
               << endl;

    // the max radius the code might need to calculate out to is L*sqrt(3)
    boson_star.compute_1d_solution(4. * m_p.L);

    if (m_verbosity)
        pout() << "BosonStarLevel::initialData - Interpolate to 3D grid "
               << m_level << endl;

    // First set everything to zero ... we don't want undefined values in
    // constraints etc, then initial conditions for Boson Star
    BoxLoops::loop(make_compute_pack(SetValue(0.0), boson_star), m_state_new,
                   m_state_new, INCLUDE_GHOST_CELLS, disable_simd());

    if (m_verbosity)
        pout() << "BosonStarLevel::initialData - GammaCalc " << m_level << endl;

    BoxLoops::loop(GammaCalculator(m_dx), m_state_new, m_state_new,
                   EXCLUDE_GHOST_CELLS, disable_simd());

    fillAllGhosts();
}

// Things to do before outputting a checkpoint file
void BosonStarLevel::preCheckpointLevel()
{
    CH_TIME("BosonStarLevel::preCheckpointLevel");

    ensure_data_dir();

    fillAllGhosts();
    Potential potential(m_p.potential_params);
    ComplexScalarFieldWithPotential complex_scalar_field(potential);

    BoxLoops::loop(
        make_compute_pack(
            MatterWeyl4<ComplexScalarFieldWithPotential>(
                complex_scalar_field,
                m_p.extraction_params.extraction_center, m_dx,
                m_p.formulation, m_p.G_Newton),
            MatterConstraints<ComplexScalarFieldWithPotential>(
                complex_scalar_field, m_dx, m_p.G_Newton, c_Ham,
                Interval(c_Mom1, c_Mom3)),
            NoetherCharge(),
            EMTensor<ComplexScalarFieldWithPotential>(
                complex_scalar_field, m_dx, c_rho,
                Interval(c_s1, c_s3), Interval(c_s11, c_s33))),
        m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
}

// Things to do before outputting a plot file
void BosonStarLevel::prePlotLevel()
{
    CH_TIME("BosonStarLevel::prePlotLevel");

    ensure_data_dir();

    fillAllGhosts();
    Potential potential(m_p.potential_params);
    ComplexScalarFieldWithPotential complex_scalar_field(potential);

    BoxLoops::loop(
        make_compute_pack(
            MatterWeyl4<ComplexScalarFieldWithPotential>(
                complex_scalar_field, m_p.extraction_params.extraction_center,
                m_dx, m_p.formulation, m_p.G_Newton),
            MatterConstraints<ComplexScalarFieldWithPotential>(
                complex_scalar_field, m_dx, m_p.G_Newton, c_Ham,
                Interval(c_Mom1, c_Mom3)),
            NoetherCharge(),
            EMTensor_and_mom_flux<ComplexScalarFieldWithPotential>(
                complex_scalar_field, m_dx, m_p.L, m_p.angmomflux_params.center,
                c_Fphi_flux, c_Sphi_source, c_Qphi_density, c_rho,
                Interval(c_s1, c_s3), Interval(c_s11, c_s33))),
        m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
}

// Things to do in RHS update, at each RK4 step
void BosonStarLevel::specificEvalRHS(GRLevelData &a_soln, GRLevelData &a_rhs,
                                     const double a_time)
{
    // Enforce trace free A_ij and positive chi and alpha
    BoxLoops::loop(make_compute_pack(TraceARemoval(), PositiveChiAndAlpha()),
                   a_soln, a_soln, INCLUDE_GHOST_CELLS);

    // Calculate MatterCCZ4 right hand side with matter_t = ComplexScalarField
    // We don't want undefined values floating around in the constraints so
    // zero these
    Potential potential(m_p.potential_params);
    ComplexScalarFieldWithPotential complex_scalar_field(potential);

    MatterCCZ4RHS<ComplexScalarFieldWithPotential> my_ccz4_matter(
        complex_scalar_field, m_p.ccz4_params, m_dx, m_p.sigma,
        m_p.formulation, m_p.G_Newton);

    SetValue set_analysis_vars_zero(0.0, Interval(c_Pi_Im + 1, NUM_VARS - 1));
    auto compute_pack =
        make_compute_pack(my_ccz4_matter, set_analysis_vars_zero);

    BoxLoops::loop(compute_pack, a_soln, a_rhs, EXCLUDE_GHOST_CELLS);
}

// Things to do at ODE update, after soln + rhs
void BosonStarLevel::specificUpdateODE(GRLevelData &a_soln,
                                       const GRLevelData &a_rhs, Real a_dt)
{
    // Enforce trace free A_ij
    BoxLoops::loop(TraceARemoval(), a_soln, a_soln, INCLUDE_GHOST_CELLS);
}

// Things to do for analysis after each timestep and at the start
void BosonStarLevel::doAnalysis()
{
    CH_TIME("BosonStarLevel::specificPostTimeStep");
    bool first_step = (m_time == 0.0);

    ensure_data_dir();

    if (m_p.activate_weyl_extraction == 1 &&
        at_level_timestep_multiple(
            m_p.extraction_params.min_extraction_level()))
    {
        CH_TIME("BosonStarLevel::doAnalysis::Weyl4&ADMMass");

        // First compute the ADM Mass integrand values on the grid
        fillAllGhosts();
        Potential potential(m_p.potential_params);
        ComplexScalarFieldWithPotential complex_scalar_field(potential);

        auto weyl4_adm_compute_pack = make_compute_pack(
            MatterWeyl4<ComplexScalarFieldWithPotential>(
                complex_scalar_field, m_p.extraction_params.extraction_center,
                m_dx, m_p.formulation, m_p.G_Newton),
            ADMMass(m_p.L, m_dx));

        BoxLoops::loop(weyl4_adm_compute_pack, m_state_new, m_state_diagnostics,
                       EXCLUDE_GHOST_CELLS);

        // Do the extraction on the min extraction level
        if (m_level == m_p.extraction_params.min_extraction_level())
        {
            if (m_verbosity)
            {
                pout() << "BinaryBSLevel::specificPostTimeStep:"
                          " Extracting gravitational waves."
                       << endl;
            }

            // Refresh the interpolator and do the interpolation
            m_st_amr.m_interpolator->refresh();

            auto extraction_params = m_p.extraction_params;
            force_data_output_path(extraction_params);

            WeylExtraction gw_extraction(extraction_params, m_dt, m_time,
                                         first_step, m_restart_time);
            gw_extraction.execute_query(m_st_amr.m_interpolator);
        }
    }

    // ------------------------------------------------------------
    // Recompute analysis diagnostics on the current timestep.
    //
    // IMPORTANT:
    // Do NOT assume c_Ham / c_Mom were already freshly computed in
    // prePlotLevel() or preCheckpointLevel(). Those functions only run
    // when plot/checkpoint output is triggered.
    //
    // To ensure constraint_norms.dat is consistent with the current time,
    // recompute NoetherCharge (for c_N, c_mod_phi) and, if requested,
    // MatterConstraints here before doing AMR reductions.
    // ------------------------------------------------------------
    if (at_level_timestep_multiple(0))
    {
        fillAllGhosts();

        Potential potential(m_p.potential_params);
        ComplexScalarFieldWithPotential complex_scalar_field(potential);

        const bool need_rho_for_3d_diagnostics =
            (m_p.activate_morphology_diagnostics != 0) ||
            (m_p.activate_shell_diagnostics != 0);

        if (m_p.calculate_constraint_violations && need_rho_for_3d_diagnostics)
        {
            BoxLoops::loop(
                make_compute_pack(
                    NoetherCharge(),
                    EMTensor<ComplexScalarFieldWithPotential>(
                        complex_scalar_field, m_dx, c_rho,
                        Interval(c_s1, c_s3), Interval(c_s11, c_s33)),
                    MatterConstraints<ComplexScalarFieldWithPotential>(
                        complex_scalar_field, m_dx, m_p.G_Newton, c_Ham,
                        Interval(c_Mom1, c_Mom3))),
                m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
        }
        else if (m_p.calculate_constraint_violations)
        {
            BoxLoops::loop(
                make_compute_pack(
                    NoetherCharge(),
                    MatterConstraints<ComplexScalarFieldWithPotential>(
                        complex_scalar_field, m_dx, m_p.G_Newton, c_Ham,
                        Interval(c_Mom1, c_Mom3))),
                m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
        }
        else if (need_rho_for_3d_diagnostics)
        {
            BoxLoops::loop(
                make_compute_pack(
                    NoetherCharge(),
                    EMTensor<ComplexScalarFieldWithPotential>(
                        complex_scalar_field, m_dx, c_rho,
                        Interval(c_s1, c_s3), Interval(c_s11, c_s33))),
                m_state_new, m_state_diagnostics, EXCLUDE_GHOST_CELLS);
        }
        else
        {
            BoxLoops::loop(NoetherCharge(), m_state_new, m_state_diagnostics,
                           EXCLUDE_GHOST_CELLS);
        }
    }

    if (m_level == 0)
    {
        AMRReductions<VariableType::diagnostic> amr_reductions(m_st_amr);

        if (m_p.calculate_noether_charge)
        {
            // Compute integrated volume weighted Noether charge integral
            double noether_charge = amr_reductions.sum(c_N);

            SmallDataIO noether_charge_file(data_prefix("NoetherCharge"), m_dt,
                                            m_time, m_restart_time,
                                            SmallDataIO::APPEND, first_step);

            noether_charge_file.remove_duplicate_time_data();
            if (m_time == 0.)
            {
                noether_charge_file.write_header_line({"Noether Charge"});
            }
            noether_charge_file.write_time_data_line({noether_charge});
        }

        // Compute the maximum of mod_phi and write it to a file
        double mod_phi_max = amr_reductions.max(c_mod_phi);

        SmallDataIO mod_phi_max_file(data_prefix("mod_phi_max"), m_dt, m_time,
                                     m_restart_time, SmallDataIO::APPEND,
                                     first_step);

        mod_phi_max_file.remove_duplicate_time_data();
        if (m_time == 0.)
        {
            mod_phi_max_file.write_header_line({"max mod phi"});
        }
        mod_phi_max_file.write_time_data_line({mod_phi_max});

        // Compute the min of chi and write it to a file
        double min_chi = amr_reductions.min(c_chi);

        SmallDataIO min_chi_file(data_prefix("min_chi"), m_dt, m_time,
                                 m_restart_time, SmallDataIO::APPEND,
                                 first_step);

        min_chi_file.remove_duplicate_time_data();
        if (m_time == 0.)
        {
            min_chi_file.write_header_line({"min chi"});
        }
        min_chi_file.write_time_data_line({min_chi});

        // --------------------------------------------------------
        // 3D excited-BS node / morphology / collision-time diagnostics
        //
        // These are 3D analogues of the 2D/Cartoon diagnostics.  They use
        // interpolated one-dimensional cuts through the remnant centre:
        //   x-axis: collision axis
        //   y,z: transverse checks
        // The diagnostics are intentionally lightweight and are designed for
        // representative 3D validation runs rather than large parameter scans.
        // --------------------------------------------------------
        if ((m_p.activate_node_tracking != 0) ||
            (m_p.activate_morphology_diagnostics != 0) ||
            (m_p.activate_collision_timeline_diagnostics != 0))
        {
            const int npts = std::max(8, m_p.node_tracking_num_points);
            const double rmax = m_p.node_tracking_max_radius;
            const double cx = m_p.node_tracking_center[0];
            const double cy = m_p.node_tracking_center[1];
            const double cz = m_p.node_tracking_center[2];

            auto sample_axis = [&](int axis_dir) -> AxisSample
            {
                AxisSample out;
                out.coord.resize(npts);
                out.rho.assign(npts, 0.0);
                out.mod_phi.assign(npts, 0.0);
                out.phi_re.assign(npts, 0.0);
                out.chi.assign(npts, 0.0);

                std::vector<double> xs(npts, cx), ys(npts, cy), zs(npts, cz);
                for (int i = 0; i < npts; ++i)
                {
                    const double s = (npts == 1) ? 0.0 :
                        (-rmax + 2.0 * rmax * double(i) / double(npts - 1));
                    if (axis_dir == 0)
                    {
                        xs[i] = cx + s;
                        out.coord[i] = xs[i];
                    }
                    else if (axis_dir == 1)
                    {
                        ys[i] = cy + s;
                        out.coord[i] = ys[i];
                    }
                    else
                    {
                        zs[i] = cz + s;
                        out.coord[i] = zs[i];
                    }
                }

                InterpolationQuery query(npts);
                query.setCoords(0, xs.data());
                query.setCoords(1, ys.data());
                query.setCoords(2, zs.data());
                query.addComp(c_rho, out.rho.data(), Derivative::LOCAL,
                              VariableType::diagnostic);
                query.addComp(c_mod_phi, out.mod_phi.data(), Derivative::LOCAL,
                              VariableType::diagnostic);
                query.addComp(c_chi, out.chi.data(), Derivative::LOCAL,
                              VariableType::evolution);
                query.addComp(c_phi_Re, out.phi_re.data(), Derivative::LOCAL,
                              VariableType::evolution);
                m_st_amr.m_interpolator->interp(query);
                return out;
            };

            m_st_amr.m_interpolator->refresh();
            AxisSample xaxis = sample_axis(0);
            AxisSample yaxis = sample_axis(1);
            AxisSample zaxis = sample_axis(2);

            NodeAxisInfo nx = analyze_nodes_on_axis(
                xaxis, cx, m_p.node_tracking_min_abs_phi,
                m_p.node_tracking_support_rel_tol, m_p.node_tracking_lobe_rel_tol);
            NodeAxisInfo ny = analyze_nodes_on_axis(
                yaxis, cy, m_p.node_tracking_min_abs_phi,
                m_p.node_tracking_support_rel_tol, m_p.node_tracking_lobe_rel_tol);
            NodeAxisInfo nz = analyze_nodes_on_axis(
                zaxis, cz, m_p.node_tracking_min_abs_phi,
                m_p.node_tracking_support_rel_tol, m_p.node_tracking_lobe_rel_tol);

            const double node_alive_flag =
                ((nx.valid_count + ny.valid_count + nz.valid_count) > 0) ? 1.0 : 0.0;
            const double node_reliable_flag =
                (min_chi >= m_p.node_tracking_chi_reliable_min) ? 1.0 : 0.0;

            if (m_p.activate_node_tracking != 0)
            {
                SmallDataIO node_file(data_prefix("node_status"), m_dt, m_time,
                                      m_restart_time, SmallDataIO::APPEND,
                                      first_step);
                node_file.remove_duplicate_time_data();
                if (first_step)
                {
                    node_file.write_header_line(
                        {"expected_nodes", "min_chi",
                         "x_raw_count", "y_raw_count", "z_raw_count",
                         "x_valid_count", "y_valid_count", "z_valid_count",
                         "x_max_abs_phi", "y_max_abs_phi", "z_max_abs_phi",
                         "x_support_radius", "y_support_radius", "z_support_radius",
                         "x_sep12", "x_sep23", "x_sep13",
                         "y_sep12", "y_sep23", "y_sep13",
                         "z_sep12", "z_sep23", "z_sep13",
                         "node_alive_flag", "node_reliable_flag"});
                }
                node_file.write_time_data_line(
                    {double(m_p.bosonstar_params.eigen), min_chi,
                     double(nx.raw_count), double(ny.raw_count), double(nz.raw_count),
                     double(nx.valid_count), double(ny.valid_count), double(nz.valid_count),
                     nx.max_abs_phi, ny.max_abs_phi, nz.max_abs_phi,
                     nx.support_radius, ny.support_radius, nz.support_radius,
                     nx.sep12, nx.sep23, nx.sep13,
                     ny.sep12, ny.sep23, ny.sep13,
                     nz.sep12, nz.sep23, nz.sep13,
                     node_alive_flag, node_reliable_flag});
            }

            static double initial_3d_rho_max = -1.0;
            static double initial_3d_total_weight = -1.0;
            Morphology3DInfo morph;
            if (m_p.activate_morphology_diagnostics != 0 ||
                m_p.activate_collision_timeline_diagnostics != 0)
            {
                const double tmp_rho_max = std::max(
                    safe_max(xaxis.rho), std::max(safe_max(yaxis.rho), safe_max(zaxis.rho)));
                const double tmp_total_weight = safe_sum_positive(xaxis.rho) +
                                                safe_sum_positive(yaxis.rho) +
                                                safe_sum_positive(zaxis.rho);
                if (initial_3d_rho_max <= 0.0 && tmp_rho_max > 0.0)
                    initial_3d_rho_max = tmp_rho_max;
                if (initial_3d_total_weight <= 0.0 && tmp_total_weight > 0.0)
                    initial_3d_total_weight = tmp_total_weight;

                morph = analyze_morphology_3d(
                    xaxis, yaxis, zaxis, nx, ny, nz, cx, cy, cz,
                    m_p.bosonstar_params.BS_binary, m_p.bosonstar_params.eigen,
                    initial_3d_rho_max, initial_3d_total_weight,
                    m_p.morphology_peak_rel_threshold,
                    m_p.morphology_peak_min_separation,
                    m_p.morphology_chain_score_threshold,
                    m_p.morphology_ring_score_threshold,
                    m_p.morphology_chain_axis_min,
                    m_p.morphology_chain_offaxis_factor,
                    m_p.morphology_bridge_threshold,
                    m_p.morphology_min_rho_rel,
                    m_p.morphology_min_weight_rel);
            }

            if (m_p.activate_morphology_diagnostics != 0)
            {
                SmallDataIO morph_file(data_prefix("morphology_scores"), m_dt,
                                       m_time, m_restart_time,
                                       SmallDataIO::APPEND, first_step);
                morph_file.remove_duplicate_time_data();
                if (first_step)
                {
                    morph_file.write_header_line(
                        {"rho_max", "x_rho_max", "y_rho_max", "z_rho_max",
                         "x_rho_max_rel", "y_rho_max_rel", "z_rho_max_rel",
                         "total_weight", "F_axis", "F_off", "D_axis", "R_rms",
                         "transverse_max_over_R", "rho_max_rel", "total_weight_rel",
                         "BS_binary_flag", "binary_stage", "bridge_ratio", "sep_cm",
                         "N_peak_axis", "N_peak_y", "N_peak_z",
                         "N_node_x", "N_node_y", "N_node_z",
                         "N_node_exp_bin", "N_node_excess_x", "A_node",
                         "S_chain", "S_ring", "label_code"});
                }
                morph_file.write_time_data_line(
                    {morph.rho_max, morph.x_rho_max, morph.y_rho_max, morph.z_rho_max,
                     morph.x_rho_max_rel, morph.y_rho_max_rel, morph.z_rho_max_rel,
                     morph.total_weight, morph.F_axis, morph.F_off, morph.D_axis,
                     morph.R_rms, morph.transverse_max_over_R, morph.rho_max_rel,
                     morph.total_weight_rel, morph.BS_binary_flag, morph.binary_stage,
                     morph.bridge_ratio, morph.sep_cm, morph.N_peak_axis,
                     morph.N_peak_y, morph.N_peak_z, morph.N_node_x, morph.N_node_y,
                     morph.N_node_z, morph.N_node_exp_bin, morph.N_node_excess_x,
                     morph.A_node, morph.S_chain, morph.S_ring, morph.label_code});
            }

            if (m_p.activate_shell_diagnostics != 0)
            {
                // A lightweight 3D analogue of shell_energy.dat.
                // It uses the three sampled axes and separates the density into
                // three radial bins.  For node-resolved cases the first two
                // positive x-axis node radii are used as bin boundaries; if
                // fewer nodes are available, the max diagnostic radius is split
                // into thirds.  This is a diagnostic proxy, not a volume-exact
                // integral.
                std::vector<double> node_radii;
                auto collect_node_radii = [&](const AxisSample &axis, double centre)
                {
                    for (int i = 0; i < axis.coord.size() - 1; ++i)
                    {
                        const double f0 = axis.phi_re[i];
                        const double f1 = axis.phi_re[i + 1];
                        if (!finite_value(f0) || !finite_value(f1)) continue;
                        if (std::abs(f0) < m_p.node_tracking_min_abs_phi &&
                            std::abs(f1) < m_p.node_tracking_min_abs_phi) continue;
                        if (f0 == 0.0 || f0 * f1 < 0.0)
                        {
                            const double xzero = 0.5 * (axis.coord[i] + axis.coord[i + 1]);
                            node_radii.push_back(std::abs(xzero - centre));
                        }
                    }
                };
                collect_node_radii(xaxis, cx);
                std::sort(node_radii.begin(), node_radii.end());
                double r1 = rmax / 3.0;
                double r2 = 2.0 * rmax / 3.0;
                if (node_radii.size() >= 1) r1 = node_radii[0];
                if (node_radii.size() >= 2) r2 = node_radii[1];
                if (r2 <= r1) r2 = 2.0 * rmax / 3.0;

                double E0 = 0.0, E1 = 0.0, E2 = 0.0;
                auto accumulate_shells = [&](const AxisSample &axis, double centre)
                {
                    for (int i = 0; i < axis.coord.size(); ++i)
                    {
                        const double rho = axis.rho[i];
                        if (!finite_value(rho) || rho <= 0.0) continue;
                        const double rr = std::abs(axis.coord[i] - centre);
                        if (rr < r1) E0 += rho;
                        else if (rr < r2) E1 += rho;
                        else E2 += rho;
                    }
                };
                accumulate_shells(xaxis, cx);
                accumulate_shells(yaxis, cy);
                accumulate_shells(zaxis, cz);
                const double Etot = E0 + E1 + E2;
                const double f0 = (Etot > 0.0) ? E0 / Etot : 0.0;
                const double f1 = (Etot > 0.0) ? E1 / Etot : 0.0;
                const double f2 = (Etot > 0.0) ? E2 / Etot : 0.0;

                SmallDataIO shell_file(data_prefix("shell_energy"), m_dt,
                                       m_time, m_restart_time,
                                       SmallDataIO::APPEND, first_step);
                shell_file.remove_duplicate_time_data();
                if (first_step)
                {
                    shell_file.write_header_line(
                        {"E0", "E1", "E2", "Etot", "f0", "f1", "f2",
                         "r1", "r2"});
                }
                shell_file.write_time_data_line({E0, E1, E2, Etot, f0, f1, f2,
                                                 r1, r2});

                // A lightweight 3D shape proxy, analogous in spirit to the 2D Q/A
                // diagnostic.  This uses line-sampled density moments along the
                // collision and transverse axes.
                auto axis_second_raw = [](const AxisSample &axis, double centre)
                {
                    double w = 0.0;
                    double q = 0.0;
                    for (int i = 0; i < axis.coord.size(); ++i)
                    {
                        const double rho = axis.rho[i];
                        if (finite_value(rho) && rho > 0.0)
                        {
                            const double dx = axis.coord[i] - centre;
                            w += rho;
                            q += rho * dx * dx;
                        }
                    }
                    return (w > 0.0) ? q / w : 0.0;
                };
                const double Qx = axis_second_raw(xaxis, cx);
                const double Qy = axis_second_raw(yaxis, cy);
                const double Qz = axis_second_raw(zaxis, cz);
                const double Qp = 0.5 * (Qy + Qz);
                const double TrQ = Qx + Qy + Qz;
                const double Dx = Qx - Qp;
                const double A3D = (TrQ > 0.0) ?
                    std::sqrt((Qx - Qp) * (Qx - Qp) + 0.25 * (Qy - Qz) * (Qy - Qz)) / TrQ : 0.0;

                SmallDataIO shape_file(data_prefix("shape_Q"), m_dt,
                                       m_time, m_restart_time,
                                       SmallDataIO::APPEND, first_step);
                shape_file.remove_duplicate_time_data();
                if (first_step)
                {
                    shape_file.write_header_line(
                        {"Qx", "Qy", "Qz", "Qp", "TrQ", "Dx", "A3D"});
                }
                shape_file.write_time_data_line({Qx, Qy, Qz, Qp, TrQ, Dx, A3D});
            }

            if (m_p.activate_collision_timeline_diagnostics != 0)
            {
                static int contact_count = 0, common_count = 0, strong_count = 0;
                static int chain_count = 0, ring_count = 0, weak_count = 0;
                static double t_contact = quiet_nan(), t_common = quiet_nan();
                static double t_strong = quiet_nan(), t_chain = quiet_nan();
                static double t_ring = quiet_nan(), t_weak = quiet_nan();

                auto update_sustained_time = [&](bool condition, int &count,
                                                 double &stored_time)
                {
                    if (condition)
                    {
                        count += 1;
                        if (!finite_value(stored_time) &&
                            count >= m_p.collision_sustained_outputs)
                        {
                            stored_time = m_time;
                        }
                    }
                    else
                    {
                        count = 0;
                    }
                };

                update_sustained_time(finite_value(morph.bridge_ratio) &&
                                      morph.bridge_ratio >= m_p.collision_contact_bridge_threshold,
                                      contact_count, t_contact);
                update_sustained_time(finite_value(morph.bridge_ratio) &&
                                      morph.bridge_ratio >= m_p.collision_common_bridge_threshold,
                                      common_count, t_common);
                update_sustained_time(finite_value(morph.bridge_ratio) &&
                                      morph.bridge_ratio >= m_p.collision_strong_bridge_threshold,
                                      strong_count, t_strong);
                update_sustained_time(label_is_chain(morph.label_code),
                                      chain_count, t_chain);
                update_sustained_time(label_is_ring(morph.label_code),
                                      ring_count, t_ring);
                update_sustained_time(std::abs(morph.label_code - 5.0) < 0.5,
                                      weak_count, t_weak);

                SmallDataIO timeline_file(data_prefix("collision_timeline"),
                                          m_dt, m_time, m_restart_time,
                                          SmallDataIO::APPEND, first_step);
                timeline_file.remove_duplicate_time_data();
                if (first_step)
                {
                    timeline_file.write_header_line(
                        {"t_contact_bridge", "t_common_bridge", "t_strong_bridge",
                         "t_chain", "t_ring", "t_weak_tail"});
                }
                timeline_file.write_time_data_line(
                    {t_contact, t_common, t_strong, t_chain, t_ring, t_weak});
            }
        }

        // --------------------------------------------------------
        // Constraint diagnostics
        //
        // norm(var, 2, false) = global volume-weighted L2 norm
        //                     = ( ∫ |var|^2 dV )^(1/2)
        //
        // norm(var, 2, true)  = volume-normalized RMS
        //                     = ( (1/V) ∫ |var|^2 dV )^(1/2)
        //
        // norm(var, 1, true)  = volume-normalized L1 mean
        //                     = (1/V) ∫ |var| dV
        // --------------------------------------------------------
        if (m_p.calculate_constraint_violations)
        {
            const double L2_Ham_int =
                amr_reductions.norm(c_Ham, 2, false);
            const double RMS_Ham =
                amr_reductions.norm(c_Ham, 2, true);
            const double L1_Ham_mean =
                amr_reductions.norm(c_Ham, 1, true);

            const double L2_Mom_int =
                amr_reductions.norm(Interval(c_Mom1, c_Mom3), 2, false);
            const double RMS_Mom =
                amr_reductions.norm(Interval(c_Mom1, c_Mom3), 2, true);
            const double L1_Mom_mean =
                amr_reductions.norm(Interval(c_Mom1, c_Mom3), 1, true);

            const double domain_volume = amr_reductions.get_domain_volume();

            SmallDataIO constraints_file(data_prefix("constraint_norms"), m_dt,
                                         m_time, m_restart_time,
                                         SmallDataIO::APPEND, first_step);

            constraints_file.remove_duplicate_time_data();
            if (first_step)
            {
                constraints_file.write_header_line(
                    {"L2_Ham_int", "L2_Ham_RMS", "L1_Ham_mean",
                     "L2_Mom_int", "L2_Mom_RMS", "L1_Mom_mean",
                     "Volume"});
            }

            constraints_file.write_time_data_line(
                {L2_Ham_int, RMS_Ham, L1_Ham_mean,
                 L2_Mom_int, RMS_Mom, L1_Mom_mean,
                 domain_volume});
        }
    }

    double temp_dx;
    if (m_p.do_flux_integration &&
        at_level_timestep_multiple(m_p.flux_extraction_level))
    {
        CH_TIME("BosonStarLevel::doAnalysis::FphiSphi");
        Potential potential(m_p.potential_params);
        ComplexScalarFieldWithPotential complex_scalar_field(potential);

        // execute only on the finest level
        if (m_level == m_p.flux_extraction_level)
        {
            double S_phi_integral;
            double Q_phi_integral;

            std::vector<AMRLevel *> all_level_ptrs =
                getAMRLevelHierarchy().stdVector();

            auto angmomflux_params = m_p.angmomflux_params;
            force_data_output_path(angmomflux_params);

            std::vector<double> S_phi_integrals(
                angmomflux_params.num_extraction_radii);
            std::vector<double> Q_phi_integrals(
                angmomflux_params.num_extraction_radii);

            // fill grid with angular momentum variables on every level
            for (auto level_ptr : all_level_ptrs)
            {
                BosonStarLevel *bs_level_ptr =
                    dynamic_cast<BosonStarLevel *>(level_ptr);
                if (bs_level_ptr == nullptr)
                {
                    break;
                }

                temp_dx = bs_level_ptr->m_dx;
                BoxLoops::loop(
                    EMTensor_and_mom_flux<ComplexScalarFieldWithPotential>(
                        complex_scalar_field, temp_dx, m_p.L,
                        angmomflux_params.center, c_Fphi_flux,
                        c_Sphi_source, c_Qphi_density, c_rho,
                        Interval(c_s1, c_s3), Interval(c_s11, c_s33)),
                    bs_level_ptr->m_state_new,
                    bs_level_ptr->m_state_diagnostics, EXCLUDE_GHOST_CELLS);
            }

            // loop through levels and fill ghosts
            for (auto level_ptr : all_level_ptrs)
            {
                BosonStarLevel *bs_level_ptr =
                    dynamic_cast<BosonStarLevel *>(level_ptr);
                if (bs_level_ptr == nullptr)
                {
                    break;
                }
                bs_level_ptr->fillAllGhosts();
            }

            for (int i = angmomflux_params.num_extraction_radii - 1; i >= 0;
                 i--)
            {
                temp_dx = m_p.coarsest_dx;

                for (auto level_ptr : all_level_ptrs)
                {
                    BosonStarLevel *bs_level_ptr =
                        dynamic_cast<BosonStarLevel *>(level_ptr);
                    if (bs_level_ptr == nullptr)
                    {
                        break;
                    }

                    // set angmomsource and density to zero outside of
                    // extraction radius
                    temp_dx = bs_level_ptr->m_dx;
                    BoxLoops::loop(
                        SourceIntPreconditioner(
                            temp_dx, m_p.L, angmomflux_params.center,
                            c_Sphi_source, c_Qphi_density,
                            angmomflux_params.extraction_radii[i]),
                        bs_level_ptr->m_state_diagnostics,
                        bs_level_ptr->m_state_diagnostics,
                        INCLUDE_GHOST_CELLS);
                }

                AMRReductions<VariableType::diagnostic> amr_reductions(
                    m_st_amr);

                S_phi_integral = amr_reductions.sum(c_Sphi_source);
                S_phi_integrals[i] = S_phi_integral;

                Q_phi_integral = amr_reductions.sum(c_Qphi_density);
                Q_phi_integrals[i] = Q_phi_integral;
            }

            // save the source integral to dat file
            std::vector<string> title_line(
                angmomflux_params.num_extraction_radii);
            string dummy_string;

            for (int j = 0; j < angmomflux_params.num_extraction_radii; j++)
            {
                dummy_string =
                    "r = " +
                    to_string(angmomflux_params.extraction_radii[j]);
                title_line[j] = dummy_string;
            }

            SmallDataIO angmomsource_file(data_prefix("AngMomSource"), m_dt,
                                          m_time, m_restart_time,
                                          SmallDataIO::APPEND, first_step);

            if (m_time > 0)
                angmomsource_file.remove_duplicate_time_data();

            if (m_time == 0.)
            {
                angmomsource_file.write_header_line(title_line);
            }

            angmomsource_file.write_time_data_line(S_phi_integrals);

            // save the density integral to dat file
            std::vector<string> title_line2(
                angmomflux_params.num_extraction_radii);
            string dummy_string2;

            for (int j = 0; j < angmomflux_params.num_extraction_radii; j++)
            {
                dummy_string2 =
                    "r = " +
                    to_string(angmomflux_params.extraction_radii[j]);
                title_line2[j] = dummy_string2;
            }

            SmallDataIO density_file(data_prefix("AngMomDensity"), m_dt, m_time,
                                     m_restart_time, SmallDataIO::APPEND,
                                     first_step);

            if (m_time > 0)
                density_file.remove_duplicate_time_data();

            if (m_time == 0.)
            {
                density_file.write_header_line(title_line2);
            }

            density_file.write_time_data_line(Q_phi_integrals);

            // Refresh the interpolator and do the interpolation
            m_st_amr.m_interpolator->refresh();

            // setup and do angular momentum flux integral
            AngMomFlux ang_mom_flux(angmomflux_params, m_time, m_dt,
                                    m_restart_time, first_step);
            ang_mom_flux.run(m_st_amr.m_interpolator);
        }
    }

    if (m_p.do_star_track && m_level == m_p.star_track_level)
    {
        // if at restart time read data from dat file,
        // will default to param file if restart time is 0
        if (fabs(m_time - m_restart_time) < m_dt * 1.1)
        {
            m_st_amr.m_star_tracker.read_old_centre_from_dat(
                data_prefix("StarCentres"), m_dt, m_time, m_restart_time,
                first_step);
        }

        m_st_amr.m_star_tracker.update_star_centres(c_mod_phi);
        m_st_amr.m_star_tracker.write_to_dat(data_prefix("StarCentres"), m_dt,
                                             m_time, m_restart_time,
                                             first_step);
    }
}

void BosonStarLevel::computeTaggingCriterion(FArrayBox &tagging_criterion,
                                             const FArrayBox &current_state)
{
    BoxLoops::loop(ComplexPhiAndChiExtractionTaggingCriterion(
                       m_dx, m_level, m_p.mass_extraction_params,
                       m_p.regrid_threshold_phi, m_p.regrid_threshold_chi),
                   current_state, tagging_criterion);
}
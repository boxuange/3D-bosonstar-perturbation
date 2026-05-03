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

        if (m_p.calculate_constraint_violations)
        {
            BoxLoops::loop(
                make_compute_pack(
                    NoetherCharge(),
                    MatterConstraints<ComplexScalarFieldWithPotential>(
                        complex_scalar_field, m_dx, m_p.G_Newton, c_Ham,
                        Interval(c_Mom1, c_Mom3))),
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
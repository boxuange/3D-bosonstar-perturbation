/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#ifndef SIMULATIONPARAMETERS_HPP_
#define SIMULATIONPARAMETERS_HPP_

// General includes
#include "GRParmParse.hpp"
#include "SimulationParametersBase.hpp"

// Problem specific includes:
#include "BosonStarParams.hpp"
#include "ComplexPotential.hpp"

#include "AngMomFluxParams.hpp"

class SimulationParameters : public SimulationParametersBase
{
  public:
    SimulationParameters(GRParmParse &pp) : SimulationParametersBase(pp)
    {
        // Read the problem specific params
        readParams(pp);
    }

    void readParams(GRParmParse &pp)
    {
        // for regridding
        pp.load("regrid_threshold_phi", regrid_threshold_phi);
        pp.load("regrid_threshold_chi", regrid_threshold_chi);

        // Gravitional constant
        pp.load("G_Newton", G_Newton, 1.0);

        // Boson Star initial data params
        pp.load("central_amplitude_CSF",
                bosonstar_params.central_amplitude_CSF);
        pp.load("phase", bosonstar_params.phase, 0.0);
        pp.load("eigen", bosonstar_params.eigen, 0);
        pp.load("gridpoints", bosonstar_params.gridpoints, 400000);
        pp.load("star_centre", bosonstar_params.star_centre,
                {0.5 * L, 0.5 * L, 0.5 * L});

        // Potential params
        pp.load("scalar_mass", potential_params.scalar_mass, 1.0);
        pp.load("phi4_coeff", potential_params.phi4_coeff, 0.0);
        pp.load("solitonic", potential_params.solitonic, false);
        pp.load("sigma_soliton", potential_params.sigma_soliton, 0.02);
        pp.load("BS_binary", bosonstar_params.BS_binary, false);
        pp.load("BS_BH_binary", bosonstar_params.BS_BH_binary, false);
        pp.load("use_thomas_trick", bosonstar_params.use_thomas_trick, false);
        pp.load("print_asymptotics", bosonstar_params.print_asymptotics, false);
        pp.load("BlackHoleMass", bosonstar_params.BlackHoleMass, 0.);
        pp.load("BS_rapidity", bosonstar_params.BS_rapidity, 0.0);
        pp.load("BS_separation", bosonstar_params.BS_separation, 0.0);
        pp.load("BS_impact_parameter", bosonstar_params.BS_impact_parameter,
                0.0);
        pp.load("G_Newton", bosonstar_params.Newtons_constant, 1.0);


        // Optional perturbed-profile controls for the 1D boson-star solver.
        // With the defaults below, the initial data are unchanged.
        pp.load("bs_profile_mode", bosonstar_params.bs_profile_mode, 0);
        pp.load("bs_perturb_type", bosonstar_params.bs_perturb_type, 0);
        pp.load("bs_gauss_eps", bosonstar_params.bs_gauss_eps, 0.0);
        pp.load("bs_gauss_r0", bosonstar_params.bs_gauss_r0, 10.0);
        pp.load("bs_gauss_sigma", bosonstar_params.bs_gauss_sigma, 2.0);
        pp.load("bs_gauss_r0_mode", bosonstar_params.bs_gauss_r0_mode, 0);
        pp.load("bs_gauss_r0_fraction", bosonstar_params.bs_gauss_r0_fraction, 0.10);
        pp.load("bs_gauss_sigma_mode", bosonstar_params.bs_gauss_sigma_mode, 0);
        pp.load("bs_gauss_sigma_fraction", bosonstar_params.bs_gauss_sigma_fraction, 0.03);
        pp.load("bs_gauss_radius_fraction_ref",
                bosonstar_params.bs_gauss_radius_fraction_ref, 1.0e-2);

        // Mass extraction
        pp.load("activate_mass_extraction", activate_mass_extraction, 0);
        pp.load("num_mass_extraction_radii",
                mass_extraction_params.num_extraction_radii, 1);
        pp.load("mass_extraction_levels",
                mass_extraction_params.extraction_levels,
                mass_extraction_params.num_extraction_radii, 0);
        pp.load("mass_extraction_radii",
                mass_extraction_params.extraction_radii,
                mass_extraction_params.num_extraction_radii, 0.1);
        pp.load("num_points_phi_mass", mass_extraction_params.num_points_phi,
                2);
        pp.load("num_points_theta_mass",
                mass_extraction_params.num_points_theta, 4);
        pp.load("mass_extraction_center",
                mass_extraction_params.extraction_center,
                {0.5 * L, 0.5 * L, 0.5 * L});

        // Weyl extraction
        pp.load("activate_gw_extraction", activate_weyl_extraction, 0);

        // Star Tracking
        /*pp.load("do_star_tracking", gaussfit_params.do_star_tracking, 0);
        pp.load("num_points_gaussian_fit", gaussfit_params.num_points, 50);
        // will be replaced
        pp.load("tracked_field_index", gaussfit_params.field_index, 30);
        pp.load("search_width", gaussfit_params.search_width, 16.);
        pp.load("tracking_BH_cutoff", gaussfit_params.BH_cutoff, 0.05);
        pp.load("tracking_AMR_level", gaussfit_params.AMR_level,0);
        pp.load("track_both_centres", gaussfit_params.track_both_centres, true);
        pp.load("track_min_separation",
        gaussfit_params.track_min_separation, 5.); pp.load("tracking_centre",
        gaussfit_params.track_centre, {0.,0.,0.}); pp.load("tracking_centres",
        gaussfit_params.track_centres, {0.,0.,0.,0.,0.,0.});*/ //THIS MIGHT ALL BE TOO OLD

        // Work out the minimum extraction level
        auto min_extraction_level_it =
            mass_extraction_params.min_extraction_level();

        // Do we cant to calculate L2 norms of constraint violations
        pp.load("calculate_constraint_violations",
                calculate_constraint_violations, false);

        // Do we want to calculate and write the Noether Charge to a file
        pp.load("calculate_noether_charge", calculate_noether_charge, false);

        // Variables for outputting to plot files
        // pp.load("num_plot_vars", num_plot_vars, 0);
        // pp.load("plot_vars", plot_vars, num_plot_vars, 0);

        // Variables for outputting inf-norm
        pp.load("num_vars_inf_norm", num_vars_inf_norm, 0);
        pp.load("vars_inf_norm", vars_inf_norm, num_vars_inf_norm, 0);

        pp.load("flux_extraction_level", flux_extraction_level, 0);

        // 3D excited-BS diagnostics adapted from the 2D/Cartoon workflow.
        // These diagnostics do not change the evolution.
        pp.load("activate_node_tracking", activate_node_tracking, 0);
        pp.load("node_tracking_num_points", node_tracking_num_points, 1024);
        pp.load("node_tracking_max_radius", node_tracking_max_radius, 160.0);
        pp.load("node_tracking_rel_tol", node_tracking_rel_tol, 1.0e-8);
        pp.load("node_tracking_min_abs_phi", node_tracking_min_abs_phi, 1.0e-12);
        pp.load("node_tracking_support_rel_tol", node_tracking_support_rel_tol, 1.0e-3);
        pp.load("node_tracking_lobe_rel_tol", node_tracking_lobe_rel_tol, 5.0e-3);
        pp.load("node_tracking_chi_reliable_min", node_tracking_chi_reliable_min, 1.0e-2);
        pp.load("node_tracking_center", node_tracking_center,
                {0.5 * L, 0.5 * L, 0.5 * L});

        pp.load("activate_shell_diagnostics", activate_shell_diagnostics, 0);
        pp.load("shell_diagnostic_num_x", shell_diagnostic_num_x, 320);
        pp.load("shell_diagnostic_num_y", shell_diagnostic_num_y, 160);
        pp.load("shell_diagnostic_max_radius", shell_diagnostic_max_radius, 160.0);

        pp.load("activate_morphology_diagnostics", activate_morphology_diagnostics, 0);
        pp.load("morphology_axis_fraction", morphology_axis_fraction, 0.10);
        pp.load("morphology_off_axis_fraction", morphology_off_axis_fraction, 0.20);
        pp.load("morphology_peak_rel_threshold", morphology_peak_rel_threshold, 0.25);
        pp.load("morphology_peak_min_separation", morphology_peak_min_separation, 3);
        pp.load("morphology_chain_score_threshold", morphology_chain_score_threshold, 0.05);
        pp.load("morphology_ring_score_threshold", morphology_ring_score_threshold, 0.05);
        pp.load("morphology_chain_axis_min", morphology_chain_axis_min, 0.30);
        pp.load("morphology_chain_offaxis_factor", morphology_chain_offaxis_factor, 0.75);
        pp.load("morphology_bridge_threshold", morphology_bridge_threshold, 0.35);
        pp.load("morphology_min_rho_rel", morphology_min_rho_rel, 1.0e-3);
        pp.load("morphology_min_weight_rel", morphology_min_weight_rel, 1.0e-3);

        pp.load("activate_collision_timeline_diagnostics",
                activate_collision_timeline_diagnostics, 0);
        pp.load("collision_sustained_outputs", collision_sustained_outputs, 3);
        pp.load("collision_contact_bridge_threshold", collision_contact_bridge_threshold, 0.10);
        pp.load("collision_common_bridge_threshold", collision_common_bridge_threshold, 0.35);
        pp.load("collision_strong_bridge_threshold", collision_strong_bridge_threshold, 0.50);

        pp.load("star_track_centre", star_track_centre,
                {0.5 * L, 0.5 * L, 0.5 * L});
        pp.load("do_star_track", do_star_track, false);
        pp.load("number_of_stars", number_of_stars, 1);
        pp.load("initial_star_centres", initial_star_centres,
                3 * number_of_stars);
        pp.load("star_track_resolution", star_track_resolution, 21);
        pp.load("star_track_width", star_track_width, 20.);
        pp.load("star_track_level", star_track_level, 0);


        pp.load("robin_manual_origin", robin_manual_origin,
                {0., 0., 0.}); // currently unused

        /*pp.load("flux_number_of_radii", angmomflux_params.number_radii,1);
        pp.load("flux_do", angmomflux_params.do_flux_integration,false);
        pp.load("flux_extraction_level", angmomflux_params.extraction_level,0);
        pp.load("flux_num_theta", angmomflux_params.num_theta,10);
        pp.load("flux_num_phi", angmomflux_params.num_phi,10);
        pp.load("flux_extraction_centre", angmomflux_params.centre,
                                                {0.5 * L, 0.5 * L, 0.5 * L});

        angmomflux_params.radii.resize(angmomflux_params.number_radii);
        pp.load("flux_extraction_radii", angmomflux_params.radii,
                                                angmomflux_params.number_radii);*/
    }

    // Tagging thresholds
    Real regrid_threshold_phi, regrid_threshold_chi;

    // Initial data for matter and potential
    double G_Newton;
    BosonStar_params_t bosonstar_params;
    Potential::params_t potential_params;
    // GaussFit_params_t gaussfit_params; THIS MIGHT BE TOO OLD!

    // Mass extraction
    int activate_mass_extraction;
    extraction_params_t mass_extraction_params;

    int activate_weyl_extraction;

    // Do we want to write a file with the L2 norms of contraints?
    bool calculate_constraint_violations;

    // Do we want to write the Noether Charge to a file
    bool calculate_noether_charge;

    std::array<double, CH_SPACEDIM> robin_manual_origin; // currently unused

    // Vars for outputting in plot files
    // int num_plot_vars;
    // std::vector<int> plot_vars;

    // Vars for outputting inf-norms
    int num_vars_inf_norm;
    std::vector<int> vars_inf_norm;

    std::array<double, CH_SPACEDIM> star_track_centre;
    bool do_star_track;
    int number_of_stars;
    std::vector<double> initial_star_centres;
    int star_track_resolution;
    double star_track_width;
    int star_track_level;
    int flux_extraction_level;

    // 3D excited-BS diagnostics adapted from the 2D/Cartoon workflow.
    int activate_node_tracking;
    int node_tracking_num_points;
    double node_tracking_max_radius;
    double node_tracking_rel_tol;
    double node_tracking_min_abs_phi;
    double node_tracking_support_rel_tol;
    double node_tracking_lobe_rel_tol;
    double node_tracking_chi_reliable_min;
    std::array<double, CH_SPACEDIM> node_tracking_center;

    int activate_shell_diagnostics;
    int shell_diagnostic_num_x;
    int shell_diagnostic_num_y;
    double shell_diagnostic_max_radius;

    int activate_morphology_diagnostics;
    double morphology_axis_fraction;
    double morphology_off_axis_fraction;
    double morphology_peak_rel_threshold;
    int morphology_peak_min_separation;
    double morphology_chain_score_threshold;
    double morphology_ring_score_threshold;
    double morphology_chain_axis_min;
    double morphology_chain_offaxis_factor;
    double morphology_bridge_threshold;
    double morphology_min_rho_rel;
    double morphology_min_weight_rel;

    int activate_collision_timeline_diagnostics;
    int collision_sustained_outputs;
    double collision_contact_bridge_threshold;
    double collision_common_bridge_threshold;
    double collision_strong_bridge_threshold;
};

#endif /* SIMULATIONPARAMETERS_HPP_ */

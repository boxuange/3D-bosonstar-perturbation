/* GRChombo
 * Copyright 2012 The GRChombo collaboration.
 * Please refer to LICENSE in GRChombo's root directory.
 */

#include <array>

#ifndef BOSONSTARPARAMS_HPP_
#define BOSONSTARPARAMS_HPP_

//! A structure for the input params for the boson star
struct BosonStar_params_t
{
    int gridpoints; // numer of gridpoints used to create boson star
    double central_amplitude_CSF; //!< Central amplitude of the star
    double phase;
    int eigen; // radial eigenstate of the boson star (0=ground)
    double BS_separation;
    double BS_impact_parameter;
    bool BS_binary;
    bool BS_BH_binary;
    bool print_asymptotics;
    bool use_thomas_trick;
    double Newtons_constant;
    double BlackHoleMass;
    double BS_rapidity;
    std::array<double, CH_SPACEDIM>
        star_centre; //!< coordinates of the centre of the star


    // Optional perturbed-profile controls for the 1D single-star solver.
    // Defaults are read in SimulationParameters.hpp, so existing params.txt files
    // remain valid if these keys are absent.
    int bs_profile_mode;   //!< 0 = equilibrium, 1 = perturbed_profile
    int bs_perturb_type;   //!< 0 = gaussian_multiplicative, 1 = gaussian_additive
    double bs_gauss_eps;   //!< Gaussian amplitude
    double bs_gauss_r0;    //!< Gaussian centre radius, if absolute mode is used
    double bs_gauss_sigma; //!< Gaussian width, if absolute mode is used

    // Gaussian position/width modes.
    // mode = 0: use the absolute value above.
    // mode = 1: use fraction * R_ref, where R_ref is the profile outer radius
    //           defined by |p(r)|/max|p| = bs_gauss_radius_fraction_ref.
    int bs_gauss_r0_mode;
    double bs_gauss_r0_fraction;
    int bs_gauss_sigma_mode;
    double bs_gauss_sigma_fraction;
    double bs_gauss_radius_fraction_ref;
};

#endif /* BOSONSTARPARAMS_HPP_ */

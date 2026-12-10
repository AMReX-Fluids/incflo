#include <AMReX_BC_TYPES.H>
#include <incflo.H>
#ifdef AMREX_USE_EB
#include <AMReX_EB_Redistribution.H>
#endif

#include <cmath>

using namespace amrex;

void incflo::ReadParameters ()
{
    {
        // Variables without prefix in inputs file
    ParmParse pp;

    pp.query("stop_time", m_stop_time);
    pp.query("max_step", m_max_step);
    pp.query("steady_state", m_steady_state);
    if (m_steady_state) {
        // SteadyStateReached() is a stub that Aborts, so refuse the option up
        // front instead of taking one step (with the stop_time cap disabled) first.
        amrex::Abort("steady_state = 1: SteadyStateReached() is not implemented yet");
    }
    }

    { // Prefix amr
        ParmParse pp("amr");
        pp.query("regrid_int", m_regrid_int);
#ifdef AMREX_USE_EB
        pp.query("refine_cutcells", m_refine_cutcells);
#endif
#ifdef INCFLO_USE_PARTICLES
        pp.query("refine_particles", m_refine_particles);
#endif
        pp.query("KE_int", m_KE_int);
        if (m_KE_int > 0) {
            // ComputeKineticEnergy() is not implemented (its body is #if 0'd and it
            // returns 0), so refuse the option here rather than printing a zero as if
            // it were a real diagnostic.  Checked here so that restarts refuse it too.
            amrex::Abort("incflo.KE_int > 0: ComputeKineticEnergy() is not implemented yet");
        }

    } // end prefix amr

    { // Prefix incflo
        ParmParse pp("incflo");

        pp.query("verbose", m_verbose);

        pp.query("steady_state_tol", m_steady_state_tol);
        pp.query("initial_iterations", m_initial_iterations);
        pp.query("do_initial_proj", m_do_initial_proj);
        pp.query("do_initial_pressure_proj", m_do_initial_pressure_proj);

        pp.query("fixed_dt", m_fixed_dt);
        pp.query("cfl", m_cfl);

        // This will multiply the time-step in the very first step only
        pp.query("init_shrink", m_init_shrink);
        if (m_init_shrink > 1.0) {
            amrex::Abort("We require m_init_shrink <= 1.0");
        }

        // This limits dt growth per time step
        pp.query("dt_change_max", m_dt_change_max);
        if ( m_dt_change_max < 1.0_rt || m_dt_change_max > 1.1_rt ) {
            amrex::Abort("We require 1. <= dt_change_max <= 1.1");
        }

        // Physics
        pp.queryarr("delp", m_delp, 0, AMREX_SPACEDIM);
        pp.queryarr("gravity", m_gravity, 0, AMREX_SPACEDIM);

        pp.query("constant_density"         , m_constant_density);
        pp.query("advect_tracer"            , m_advect_tracer);
        pp.query("test_tracer_conservation" , m_test_tracer_conservation);

        // Are we advecting velocity or momentum (default is velocity)
        pp.query("advect_momentum"                  , m_advect_momentum);

        // Are we using MOL or Godunov?
        pp.query("advection_type"                   , m_advection_type);
        pp.query("use_ppm"                          , m_godunov_ppm);
        pp.query("godunov_use_forces_in_trans"      , m_godunov_use_forces_in_trans);
        pp.query("godunov_include_diff_in_forcing"  , m_godunov_include_diff_in_forcing);
        pp.query("use_mac_phi_in_godunov"           , m_use_mac_phi_in_godunov);
        if (m_use_mac_phi_in_godunov) {
            // Only half of this option exists: it drops grad p from the forcing used
            // to predict the MAC velocities, and mac_phi is solved for and doubled
            // (see compute_MAC_projected_velocities) but never read back as the
            // pressure anywhere in the Godunov forcing.
            amrex::Abort("incflo.use_mac_phi_in_godunov is not implemented: mac_phi is "
                         "never used as the pressure in the Godunov forcing");
        }
        pp.query("use_cc_proj"                      , m_use_cc_proj);

        // What type of redistribution algorithm;
        // {NoRedist, FluxRedist, StateRedist}
#ifdef AMREX_USE_EB
        pp.query("redistribution_type"              , m_redistribution_type);
        if (m_redistribution_type != "NoRedist" &&
            m_redistribution_type != "FluxRedist" &&
            m_redistribution_type != "StateRedist")
            amrex::Abort("redistribution type must be NoRedist, FluxRedist, or StateRedist");

        if (m_advection_type == "Godunov" && m_godunov_ppm) amrex::Abort("Can't use PPM with EBGodunov");
        pp.query("write_geom_chk", m_write_geom_chk);
#endif

        if (m_advection_type == "MOL") m_godunov_include_diff_in_forcing = false;

        if (m_advection_type != "MOL" && m_advection_type != "Godunov" && m_advection_type != "BDS")
            amrex::Abort("advection type must be MOL, Godunov, or BDS");

        // The default for diffusion_type is 2, i.e. the default m_diff_type is DiffusionType::Implicit
        int diffusion_type = 2;
        pp.query("diffusion_type", diffusion_type);
        if (diffusion_type == 0) {
            m_diff_type = DiffusionType::Explicit;
        } else if (diffusion_type == 1) {
            m_diff_type = DiffusionType::Crank_Nicolson;
        } else if (diffusion_type == 2) {
            m_diff_type = DiffusionType::Implicit;
        } else {
            amrex::Abort("We currently require diffusion_type = 0 for explicit, 1 for Crank-Nicolson or 2 for implicit");
        }

        // Default is true; should we use tensor solve instead of separate solves for each component?
        pp.query("use_tensor_solve",use_tensor_solve);
        pp.query("use_tensor_correction",use_tensor_correction);

        if (use_tensor_solve && use_tensor_correction) {
            amrex::Abort("We cannot have both use_tensor_solve and use_tensor_correction be true");
        }

        if (m_diff_type != DiffusionType::Implicit && use_tensor_correction) {
            amrex::Abort("We cannot have use_tensor_correction be true and diffusion type not Implicit");
        }

        // With use_tensor_correction, compute_divtau redefines divtau as the
        // (tensor - scalar) difference, because the scalar part is handled by the
        // implicit solve in update_velocity.  ld.divtau_o is then *not* the full
        // explicit viscous term that the Godunov edge-state forcing expects, so
        // including it there would give the predictor essentially no viscous
        // forcing instead of div(eta grad u)/rho.
        if (use_tensor_correction && m_godunov_include_diff_in_forcing) {
            m_godunov_include_diff_in_forcing = false;
            amrex::Print() << "WARNING: incflo.use_tensor_correction = 1 sets "
                              "godunov_include_diff_in_forcing = 0, because divtau_o then holds "
                              "only the tensor-minus-scalar correction, not the full viscous term\n";
        }

        if (m_advection_type == "MOL" && m_cfl > 0.5) {
            amrex::Abort("We currently require cfl <= 0.5 when using the MOL advection scheme");
        }
        if (m_advection_type != "MOL" && m_cfl > 1.0) {
            amrex::Abort("We currently require cfl <= 1.0 when using this advection scheme");
        }

        pp.query("ntrac", m_ntrac);

        if (m_ntrac <= 0) m_advect_tracer = false;

        if (m_ntrac < 1) {
            amrex::Abort("We currently require at least one tracer");
        }

        // Initial conditions
        pp.query("probtype", m_probtype);
        pp.query("ic_u", m_ic_u);
        pp.query("ic_v", m_ic_v);
        pp.query("ic_w", m_ic_w);
        pp.query("ic_p", m_ic_p);
        if (std::abs(m_ic_p) > Real(0.0)) {
            // set_background_pressure copies ic_p into m_p000, and nothing reads
            // m_p000, so a non-zero initial pressure would be silently dropped.
            amrex::Abort("incflo.ic_p is not implemented: it only sets m_p000, which no code "
                         "reads, so a non-zero initial pressure would be silently ignored");
        }
        if ( !pp.queryarr("ic_t", m_ic_t, 0, m_ntrac) ) {
            m_ic_t.resize(m_ntrac, 0.);
        }
        pp.query("ic_tem", m_ic_tem);

        // Viscosity (if constant)
        pp.query("mu", m_mu);

        // Density (if constant)
        pp.query("ro_0", m_ro_0);
        AMREX_ALWAYS_ASSERT(m_ro_0 >= 0.0);

        // Scalar diffusion coefficients
        m_mu_s.resize(m_ntrac, 0.0);
        pp.queryarr("mu_s", m_mu_s, 0, m_ntrac );

        amrex::Print() << "Scalar diffusion coefficients\n";
        for (int i = 0; i < m_ntrac; i++) {
            amrex::Print() << "Tracer diffusion coeff: " << i << ":" << m_mu_s[i] << "\n";
        }

        pp.query("use_temperature", m_use_temperature);
        // Checks for things not yet implemented/checked
        if (m_use_temperature && m_advection_type == "MOL") {
            // temperature equation not added to the corrector
            amrex::Abort("Temperature equation not yet implemented with MOL option");
        }
#ifdef AMREX_USE_EB
        std::string geom_type = "all_regular";
        pp.query("geometry", geom_type);
#endif

        // Thermal diffusivity (if constant)
        pp.query("mu_T", m_mu_T);
        pp.query("cp", m_cp);

        // Divergence constraint div(u) = S
        pp.query("use_divu_source", m_use_divu_source);
        if (m_use_divu_source) {
            pp.query("divu_source_allow_closed", m_divu_source_allow_closed);
            if (m_advection_type != "Godunov") {
                amrex::Abort("incflo.use_divu_source is only implemented for incflo.advection_type = Godunov");
            }
            if (m_use_cc_proj) {
                amrex::Abort("incflo.use_divu_source is not yet implemented with the CC projection");
            }
            if (Geom(0).IsRZ()) {
                amrex::Abort("incflo.use_divu_source is not yet implemented in RZ");
            }
#ifdef AMREX_USE_EB
            if (!geom_type.empty() && geom_type != "all_regular") {
                amrex::Abort("incflo.use_divu_source is not yet implemented with embedded boundaries");
            }
#endif
            // The face-centered velocities in the ghost cells at the coarse/fine boundary
            // are filled with the divergence-preserving interpolation, which keeps
            // div(u_mac) = S there.  It only exists for refinement ratios 2 and 4.
            for (int lev = 0; lev < max_level; ++lev) {
                for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                    if (refRatio(lev)[d] != 2 && refRatio(lev)[d] != 4) {
                        amrex::Abort("incflo.use_divu_source requires refinement ratios of 2 or 4");
                    }
                }
            }
            // With the density fixed, div(u) = S cannot conserve mass
            if (m_constant_density) {
                amrex::Print() << "WARNING: incflo.use_divu_source with incflo.constant_density: "
                                  "mass is not conserved, because div(u) = S adds mass at the "
                                  "rate ro_0 S per unit volume.  This is not a low Mach number "
                                  "model.\n";
            }
        }

    } // end prefix incflo

    ReadIOParameters();
    ReadRheologyParameters();

    { // Prefix mac
        ParmParse pp_mac("mac_proj");
        pp_mac.query( "mg_rtol"                , m_mac_mg_rtol );
        pp_mac.query( "mg_atol"                , m_mac_mg_atol );
        pp_mac.query( "mg_max_coarsening_level", m_mac_mg_max_coarsening_level );
        pp_mac.query( "mixed_precision"        , m_mac_mixed_precision );
    } // end prefix mac

    { // Prefix nodal
        ParmParse pp_nodal("nodal_proj");
        pp_nodal.query( "mg_max_coarsening_level", m_nodal_mg_max_coarsening_level );
        pp_nodal.query( "mg_rtol"                , m_nodal_mg_rtol );
        pp_nodal.query( "mg_atol"                , m_nodal_mg_atol );
        pp_nodal.query( "mixed_precision"        , m_nodal_mixed_precision );
    } // end prefix nodal

#ifdef AMREX_USE_EB
    { // Prefix eb_flow
       ParmParse pp_eb_flow("eb_flow");

       pp_eb_flow.query("density", m_eb_flow.density);

       if (m_advect_tracer) {
           pp_eb_flow.queryarr("tracer", m_eb_flow.tracer);
       }

       if (m_use_temperature) {
           pp_eb_flow.queryarr("temperature", m_eb_flow.temperature);
       }

       if (pp_eb_flow.contains("vel_mag")) {
          m_eb_flow.enabled = true;
          m_eb_flow.is_mag = true;
          pp_eb_flow.query("vel_mag", m_eb_flow.vel_mag);
       } else if (pp_eb_flow.contains("velocity")) {
          m_eb_flow.enabled = true;
          pp_eb_flow.getarr("velocity", m_eb_flow.velocity, 0, AMREX_SPACEDIM);
       }

       if (pp_eb_flow.contains("normal")) {
          m_eb_flow.has_normal = true;
          pp_eb_flow.getarr("normal", m_eb_flow.normal, 0, AMREX_SPACEDIM);

          amrex::Real tol_deg(0.);
          pp_eb_flow.query("normal_tol", tol_deg);
          m_eb_flow.normal_tol = tol_deg*amrex::Real(M_PI)/amrex::Real(180);
       }

       if (m_advect_tracer && m_eb_flow.enabled && m_eb_flow.tracer.empty()) {
           Abort("Must specify tracer EB value for flow through EB");
       }
       // set_eb_tracer reads m_eb_flow.tracer[n] for every n < m_ntrac, and is
       // called whenever the list is non-empty -- whether or not eb_flow itself
       // is enabled -- so the list must have exactly ntrac entries.
       if (!m_eb_flow.tracer.empty() &&
           static_cast<int>(m_eb_flow.tracer.size()) != m_ntrac) {
           Abort("eb_flow.tracer must have exactly ntrac values");
       }
       if (m_use_temperature && m_eb_flow.enabled && m_eb_flow.temperature.empty()) {
           Abort("Must specify temperature EB value for flow through EB");
       }
    } // end prefix eb_flow
#endif

#ifdef INCFLO_USE_PARTICLES
    readTracerParticlesParams();
#endif

    if (m_use_cc_proj && max_level > 0) {
        amrex::Abort("Can't yet do multilevel with cell-centered projection");
    }
}

void incflo::ReadIOParameters()
{
    // Prefix amr
    ParmParse pp("amr");

    pp.query("check_file", m_check_file);
    pp.query("check_int", m_check_int);
    pp.query("restart", m_restart_file);

    pp.query("plotfile_on_restart", m_plotfile_on_restart);
    pp.query("regrid_on_restart", m_regrid_on_restart);

    pp.query("plot_file", m_plot_file);
    pp.query("plot_int"       , m_plot_int);
    pp.query("plot_per_exact" , m_plot_per_exact);
    pp.query("plot_per_approx", m_plot_per_approx);

    if ( (m_plot_int       > 0 && m_plot_per_exact  > 0) ||
         (m_plot_int       > 0 && m_plot_per_approx > 0) ||
         (m_plot_per_exact > 0 && m_plot_per_approx > 0) ) {
        amrex::Abort("Must choose only one of plot_int or plot_per_exact or plot_per_approx"); }

    //
    // Choose which variables to write to plotfile
    //
    // The plt_ccse_regtest resets plotfile variables for the regression tests
    int plt_ccse_regtest = 0;
    pp.query("plt_ccse_regtest", plt_ccse_regtest);

    if (plt_ccse_regtest != 0)
    {
#if (AMREX_SPACEDIM == 3)
        m_plotVars = {"velx","vely","velz","gpx","gpy","gpz","density","tracer"};
#else
        m_plotVars = {"velx","vely","gpx","gpy","density","tracer"};
#endif

#ifdef INCFLO_USE_PARTICLES
        m_plotVars.push_back("particle_count");
#endif
    }

    if (m_use_temperature) {
        // Add temperature to the default list
        m_plotVars.push_back("temperature");
    }

    if (m_use_divu_source) {
        // Add S to the default list
        m_plotVars.push_back("divu_source");
    }

    // Helper function to update m_plotVars according to m_plt_* flags
    auto update_plotVars = [this] (std::string const& a_name, bool plot_flag) {
        for (int n = 0; n < m_plotVars.size(); n++) {
            if ( m_plotVars[n] == a_name ) {
                if ( plot_flag ) {
                    return; /* already there */}
                else {
                    //std::erase(m_plotVars, a_name); // Requires c++20
                    m_plotVars.erase(std::remove(m_plotVars.begin(), m_plotVars.end(), a_name),
                                     m_plotVars.end());
                    return;
                }
            }
        }
        if (plot_flag) { m_plotVars.push_back(a_name); }
    };

    // Check for flags to change inclusion of individual fields
    int plt_var;
    if ( pp.query("plt_velx", plt_var) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("velx", plt_var);
    }
    if ( pp.query("plt_vely", plt_var) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("vely", plt_var);
    }
    if ( pp.query("plt_velz", plt_var) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("velz", plt_var);
    }

    if ( pp.query("plt_gpx",  plt_var) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("gpx", plt_var);
    }
    if ( pp.query("plt_gpy",  plt_var) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("gpy", plt_var);
    }
    if ( pp.query("plt_gpz",  plt_var) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("gpz", plt_var);
    }

    if ( pp.query("plt_rho",        plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("density",plt_var);
    }
    if ( pp.query("plt_tracer",     plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("tracer",plt_var);
    }
    if ( pp.query("plt_p",       plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("p",plt_var);
    }
    if ( pp.query("plt_macphi",     plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("macphi",plt_var);
    }
    if ( pp.query("plt_eta",        plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("eta",plt_var);
    }
    if ( pp.query("plt_magvel",     plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("magvel",plt_var);
    }
    if ( pp.query("plt_vort",       plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("vort",plt_var);
    }
    if ( pp.query("plt_strainrate", plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("strainrate",plt_var);
    }
    if ( pp.query("plt_divu",       plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("divu",plt_var);
    }
    if ( pp.query("plt_vfrac",      plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("vfrac",plt_var);
    }

    if ( pp.query("plt_forcing",    plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("forcing",plt_var);
    }

    if ( pp.query("plt_error_u",    plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("error_u",plt_var);
    }
    if ( pp.query("plt_error_v",    plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("error_v",plt_var);
    }
    if ( pp.query("plt_error_w",    plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("error_w",plt_var);
    }
    if ( pp.query("plt_error_p",    plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("error_p",plt_var);
    }
    if ( pp.query("plt_error_mac_p",plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("error_mac_p",plt_var);
    }

#ifdef INCFLO_USE_PARTICLES
    if ( pp.query("plt_particle_count", plt_var ) ) {
        Warning("amr.plt_* is depreciated. Please use amr.plotVariables");
        update_plotVars("particle_count",plt_var);
    }
#endif

    // Set according to a variable list
    if ( pp.contains("plotVariables") ) {
        m_plotVars.clear();
        pp.queryarr("plotVariables", m_plotVars);
    }

    // Small plot options
    pp.query("smallplot_file"      , m_smallplot_file);
    pp.query("smallplot_int"       , m_smallplot_int);
    pp.query("smallplot_per_approx", m_smallplot_per_approx);
    pp.query("smallplotfile_on_restart", m_smallplotfile_on_restart);

    if ( m_smallplot_int > 0 && m_smallplot_per_approx > 0 ) {
        amrex::Abort("Must choose only one of smallplot_int or smallplot_per_approx"); }

    if ( pp.contains("smallplotVariables") ) {
        m_smallplotVars.clear();
        pp.queryarr("smallplotVariables", m_smallplotVars);
    }

    // "divu" is accepted by the parsing above (amr.plt_divu, amr.plotVariables or
    // amr.smallplotVariables), but WritePlotVariables has no implementation for it
    // and only aborts.  Refuse it here rather than after the whole initialization,
    // at the first plotfile.
    for (auto const& v : m_plotVars) {
        if (v == "divu") {
            amrex::Abort("plotfile variable 'divu' (amr.plt_divu) is not implemented");
        }
    }
    for (auto const& v : m_smallplotVars) {
        if (v == "divu") {
            amrex::Abort("smallplotfile variable 'divu' is not implemented");
        }
    }
}

//
// Perform initial pressure iterations
//
void incflo::InitialIterations ()
{
    BL_PROFILE("incflo::InitialIterations()");

    int ng = nghost_state();
    for (int lev = 0; lev <= finest_level; ++lev) {
        fillpatch_velocity(lev, m_cur_time, m_leveldata[lev]->velocity, ng);
        fillpatch_density(lev, m_cur_time, m_leveldata[lev]->density, ng);
        if (m_advect_tracer) {
            fillpatch_tracer(lev, m_cur_time, m_leveldata[lev]->tracer, ng);
        }
        if (m_use_temperature) {
            fillpatch_temperature(lev, m_cur_time, m_leveldata[lev]->temperature, ng);
        }
    }

    copy_from_new_to_old_velocity(IntVect(ng));
    copy_from_new_to_old_density(IntVect(ng));
    copy_from_new_to_old_tracer(IntVect(ng));
    copy_from_new_to_old_temperature(IntVect(ng));
    copy_from_new_to_old_divu_source();

    int initialisation = 1;
    bool explicit_diffusion = (m_diff_type == DiffusionType::Explicit);
    ComputeDt(initialisation, explicit_diffusion, m_cur_time);

    if (m_verbose && m_initial_iterations > 0)
    {
        amrex::Print() << "Doing initial pressure iterations with dt = " << m_dt << "\n";
    }

    auto mac_phi = get_mac_phi();

    for (int lev = 0; lev <= finest_level; ++lev) m_t_old[lev] = m_t_new[lev];
    for (int lev = 0; lev <= finest_level; ++lev) mac_phi[lev]->setVal(0.);

#ifdef AMREX_USE_EB
    set_eb_bcs();
#endif

    for (int iter = 0; iter < m_initial_iterations; ++iter)
    {
        if (m_verbose) amrex::Print() << "\n In initial_iterations: iter = " << iter << "\n";

        ApplyPredictor(true);

        // Each iteration improves the estimate of dS/dt used by the next one and by
        // the first step, as in IAMR
        compute_dsdt();

        copy_from_old_to_new_velocity();
        copy_from_old_to_new_density();
        copy_from_old_to_new_tracer();
        copy_from_old_to_new_temperature();
        copy_from_old_to_new_divu_source();
    }

    // Reset dt to get initial step as specified, otherwise we can see increase to dt
    m_prev_dt = Real(-1.0);
    m_dt = Real(-1.0);
}

// Project velocity field to make sure initial velocity is divergence-free
void incflo::InitialProjection()
{
    BL_PROFILE("incflo::InitialProjection()");

    // *************************************************************************************
    // Allocate space for the temporary MAC velocities
    // *************************************************************************************
    Vector<MultiFab> u_mac_tmp(finest_level+1), v_mac_tmp(finest_level+1), w_mac_tmp(finest_level+1);
    int ngmac = nghost_mac();

    for (int lev = 0; lev <= finest_level; ++lev) {
        AMREX_D_TERM(u_mac_tmp[lev].define(amrex::convert(grids[lev],IntVect::TheDimensionVector(0)), dmap[lev],
                          1, ngmac, MFInfo(), Factory(lev));,
                     v_mac_tmp[lev].define(amrex::convert(grids[lev],IntVect::TheDimensionVector(1)), dmap[lev],
                          1, ngmac, MFInfo(), Factory(lev));,
                     w_mac_tmp[lev].define(amrex::convert(grids[lev],IntVect::TheDimensionVector(2)), dmap[lev],
                          1, ngmac, MFInfo(), Factory(lev)););
        if (ngmac > 0) {
            AMREX_D_TERM(u_mac_tmp[lev].setBndry(0.0);,
                         v_mac_tmp[lev].setBndry(0.0);,
                         w_mac_tmp[lev].setBndry(0.0););
        }
    }

    Real dummy_dt = 1.0;
    bool incremental_projection = false;
    for (int lev = 0; lev <= finest_level; lev++)
    {
        m_leveldata[lev]->density.FillBoundary(geom[lev].periodicity());
    }

    ApplyProjection(get_density_new_const(),
                    AMREX_D_DECL(GetVecOfPtrs(u_mac_tmp), GetVecOfPtrs(v_mac_tmp),
                    GetVecOfPtrs(w_mac_tmp)),m_cur_time,dummy_dt,incremental_projection);


    // We set p and gp back to zero (p0 may still be still non-zero)
    for (int lev = 0; lev <= finest_level; lev++)
    {
        if (m_use_cc_proj) {
            m_leveldata[lev]->p_cc.setVal(0.0);
        } else {
            m_leveldata[lev]->p_nd.setVal(0.0);
        }
        m_leveldata[lev]->gp.setVal(0.0);
    }
}

// Project to enforce hydrostatic equilibrium
void incflo::InitialPressureProjection()
{
    BL_PROFILE("incflo::InitialPressureProjection()");

    if (m_verbose > 0) { Print() << " Initial pressure projection \n"; }

    Real dummy_dt = 1.0;
    int  nGhost = 1;

    // fixme??? are density ghosts fill already???
    //I think we only need to worry about this if doing outflow bcs...
    for (int lev = 0; lev <= finest_level; lev++)
    {
        m_leveldata[lev]->density.FillBoundary(geom[lev].periodicity());
    }

    // *************************************************************************************
    // Allocate space for the temporary MAC velocities
    // *************************************************************************************
    Vector<MultiFab> u_mac_tmp(finest_level+1), v_mac_tmp(finest_level+1), w_mac_tmp(finest_level+1);
    int ngmac = nghost_mac();

    for (int lev = 0; lev <= finest_level; ++lev) {
        AMREX_D_TERM(u_mac_tmp[lev].define(amrex::convert(grids[lev],IntVect::TheDimensionVector(0)), dmap[lev],
                          1, ngmac, MFInfo(), Factory(lev));,
                     v_mac_tmp[lev].define(amrex::convert(grids[lev],IntVect::TheDimensionVector(1)), dmap[lev],
                          1, ngmac, MFInfo(), Factory(lev));,
                     w_mac_tmp[lev].define(amrex::convert(grids[lev],IntVect::TheDimensionVector(2)), dmap[lev],
                          1, ngmac, MFInfo(), Factory(lev)););
        if (ngmac > 0) {
            AMREX_D_TERM(u_mac_tmp[lev].setBndry(0.0);,
                         v_mac_tmp[lev].setBndry(0.0);,
                         w_mac_tmp[lev].setBndry(0.0););
        }
    }

    // Set the velocity to the gravity field
    Vector<MultiFab> vel(finest_level + 1);
    for (int lev = 0; lev <= finest_level; ++lev) {
        vel[lev].define(grids[lev], dmap[lev], AMREX_SPACEDIM, nGhost,
                        MFInfo(), *m_factory[lev]);

        for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
            vel[lev].setVal(m_gravity[idim], idim, 1, 1);
        }

        auto& ld = *m_leveldata[lev];

        Real rho0 = m_ro_0;
        if (rho0 > 0.0) {
            for (MFIter mfi(ld.density,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                Box const& bx = mfi.growntilebox(1);
                Array4<Real const> const& rho_arr = ld.density.const_array(mfi);
                Array4<Real      > const& vel_arr = vel[lev].array(mfi);

                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    Real rhofac = (rho_arr(i,j,k) - rho0) / rho_arr(i,j,k);
                    AMREX_D_TERM(vel_arr(i,j,k,0) *= rhofac;,
                                 vel_arr(i,j,k,1) *= rhofac;,
                                 vel_arr(i,j,k,2) *= rhofac;);
                });
            } // mfi
        } // rho0
    } // lev

    // Cell-centered divergence condition source term
    // Always zero this here
    Vector<MultiFab*> Source(finest_level+1, nullptr);

    // The field being projected is a body force, (rho-rho0)/rho * g, not a velocity,
    // so its ghost cells must not be filled with the inflow velocity (and there is
    // nothing meaningful for enforceInOutSolvability to rescale).  Leave the ghost
    // cells at zero, as the incremental/small-dt projections do, so that the
    // boundary nodes see grad(phi).n = F.n, i.e. hydrostatic balance.
    // FIXME FIXME FIXME - THIS ONLY WORKS RIGHT FOR NODAL PROJ
    ApplyProjection(get_density_new_const(), GetVecOfPtrs(vel), Source,
                    m_cur_time, dummy_dt, false /*incremental*/,
                    false /*set_inflow_bc*/);
}

#ifdef AMREX_USE_EB
void
incflo::InitialRedistribution ()
{
    // Next we must redistribute the initial solution if we are going to use
    // StateRedist redistribution scheme
    if (m_redistribution_type == "StateRedist")
    {
      for (int lev = 0; lev <= finest_level; lev++)
      {
        auto& ld = *m_leveldata[lev];

        // We use the "old" data as the input here
        // We must fill internal ghost values before calling redistribution
        // We also need any physical boundary conditions imposed if we are
        //    calling state redistribution (because that calls the slope routine)

        ld.velocity.FillBoundary(geom[lev].periodicity());
        MultiFab::Copy(ld.velocity_o, ld.velocity, 0, 0, AMREX_SPACEDIM, ld.velocity.nGrow());
        fillpatch_velocity(lev, m_t_new[lev], ld.velocity_o, 3);

        if (!m_constant_density)
        {
            ld.density.FillBoundary(geom[lev].periodicity());
            MultiFab::Copy(ld.density_o, ld.density, 0, 0, 1, ld.density.nGrow());
            fillpatch_density(lev, m_t_new[lev], ld.density_o, 3);
        }
        if (m_advect_tracer)
        {
            ld.tracer.FillBoundary(geom[lev].periodicity());
            MultiFab::Copy(ld.tracer_o, ld.tracer, 0, 0, m_ntrac, ld.tracer.nGrow());
            fillpatch_tracer(lev, m_t_new[lev], ld.tracer_o, 3);
        }
        if (m_use_temperature)
        {
            ld.temperature.FillBoundary(geom[lev].periodicity());
            MultiFab::Copy(ld.temperature_o, ld.temperature, 0, 0, 1, ld.temperature.nGrow());
            fillpatch_temperature(lev, m_t_new[lev], ld.temperature_o, 3);
        }

        for (MFIter mfi(ld.density,TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            const Box& bx = mfi.tilebox();
            auto const& fact = EBFactory(lev);

            EBCellFlagFab const& flagfab = fact.getMultiEBCellFlagFab()[mfi];
            Array4<EBCellFlag const> const& flag = flagfab.const_array();

            if ( (flagfab.getType(bx)                != FabType::covered) &&
                 (flagfab.getType(amrex::grow(bx,4)) != FabType::regular) )
            {
                Array4<Real const> AMREX_D_DECL(fcx, fcy, fcz), ccc, vfrac, AMREX_D_DECL(apx, apy, apz);
                AMREX_D_TERM(fcx = fact.getFaceCent()[0]->const_array(mfi);,
                             fcy = fact.getFaceCent()[1]->const_array(mfi);,
                             fcz = fact.getFaceCent()[2]->const_array(mfi););
                ccc   = fact.getCentroid().const_array(mfi);
                AMREX_D_TERM(apx = fact.getAreaFrac()[0]->const_array(mfi);,
                             apy = fact.getAreaFrac()[1]->const_array(mfi);,
                             apz = fact.getAreaFrac()[2]->const_array(mfi););
                vfrac = fact.getVolFrac().const_array(mfi);

                int ncomp = AMREX_SPACEDIM;
                auto const& bc_vel = get_velocity_bcrec_device_ptr();
                ApplyInitialRedistribution( bx,ncomp,
                                          ld.velocity.array(mfi), ld.velocity_o.array(mfi),
                                          flag, AMREX_D_DECL(apx, apy, apz), vfrac,
                                          AMREX_D_DECL(fcx, fcy, fcz), ccc,
                                          bc_vel, geom[lev], m_redistribution_type);

                if (!m_constant_density)
                {
                    ncomp = 1;
                    auto const& bc_den = get_density_bcrec_device_ptr();
                    ApplyInitialRedistribution( bx,ncomp,
                                              ld.density.array(mfi), ld.density_o.array(mfi),
                                              flag, AMREX_D_DECL(apx, apy, apz), vfrac,
                                              AMREX_D_DECL(fcx, fcy, fcz), ccc,
                                              bc_den, geom[lev], m_redistribution_type);
                }
                if (m_advect_tracer)
                {
                    ncomp = m_ntrac;
                    auto const& bc_tra = get_tracer_bcrec_device_ptr();
                    ApplyInitialRedistribution( bx,ncomp,
                                              ld.tracer.array(mfi), ld.tracer_o.array(mfi),
                                              flag, AMREX_D_DECL(apx, apy, apz), vfrac,
                                              AMREX_D_DECL(fcx, fcy, fcz), ccc,
                                              bc_tra, geom[lev], m_redistribution_type);
                }
                if (m_use_temperature)
                {
                    ncomp = 1;
                    auto const& bc_T = get_temperature_bcrec_device_ptr();
                    ApplyInitialRedistribution( bx,ncomp,
                                              ld.temperature.array(mfi), ld.temperature_o.array(mfi),
                                              flag, AMREX_D_DECL(apx, apy, apz), vfrac,
                                              AMREX_D_DECL(fcx, fcy, fcz), ccc,
                                              bc_T, geom[lev], m_redistribution_type);
                }
            }
        }

        // We fill internal ghost values after calling redistribution
        ld.velocity.FillBoundary(geom[lev].periodicity());
        ld.density.FillBoundary(geom[lev].periodicity());
        ld.tracer.FillBoundary(geom[lev].periodicity());
        if (m_use_temperature) {
            ld.temperature.FillBoundary(geom[lev].periodicity());
        }
    }
  }
}
#endif

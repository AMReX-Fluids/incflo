#include <incflo.H>

using namespace amrex;

//
// Source term S in the divergence constraint div(u) = S.
//
// S^n is the S^(n+1) computed at the end of the previous step: the projection does not
// change the scalars, so there is nothing to recompute at the start of a step.  The MAC
// projection and the Godunov edge-state prediction use S^(n+1/2) = S^n + dt/2 dS/dt,
// where dS/dt is lagged from the previous step, and the nodal projection uses S^(n+1).
// This follows IAMR.
//

void
incflo::compute_divu_source (Vector<MultiFab      *> const& divu_source,
                             Vector<MultiFab const*> const& density,
                             Vector<MultiFab const*> const& tracer,
                             Vector<MultiFab const*> const& temperature,
                             Real time)
{
    BL_PROFILE("incflo::compute_divu_source()");

    // Compute from analytic S, if it exists for probtype
    bool analytic = prob_divu_source(divu_source, time);
    // else S from the state
    if (!analytic) {
        compute_divu_source_from_state(divu_source, density, tracer, temperature, time);
    }
}

//
// S from the state.  The default is a single-component ideal gas at a constant thermodynamic
// pressure P, heated only by conduction, as in a low Mach number model: with rho T = P and
// rho cp DT/Dt = div(k grad T),
//   S = div(u) = (1/T) DT/Dt = div(k grad T) / (rho cp T).
// k comes from compute_temperature_diff_coeff and cp from compute_cp, and div(k grad T) from
// the operator of the temperature diffusion (compute_laps_T), with the same face values of k
// and the same boundary conditions, so that S matches the conduction in the temperature
// update.  The temperature needs one filled ghost cell.
//
void
incflo::compute_divu_source_from_state (Vector<MultiFab      *> const& divu_source,
                                        Vector<MultiFab const*> const& density,
                                        Vector<MultiFab const*> const& /*tracer*/,
                                        Vector<MultiFab const*> const& temperature,
                                        Real time)
{
    BL_PROFILE("incflo::compute_divu_source_from_state()");
    if (!m_use_temperature) {
        amrex::Abort("incflo.use_divu_source: the default S, of an ideal gas heated by "
                     "conduction, needs incflo.use_temperature = 1 (or a derived class that "
                     "overrides compute_divu_source_from_state)");
    }

    Vector<MultiFab> k(finest_level+1);
    for (int lev = 0; lev <= finest_level; ++lev) {
        k[lev].define(grids[lev], dmap[lev], 1, 1, MFInfo(), Factory(lev));
    }
    compute_temperature_diff_coeff(time, GetVecOfPtrs(k));

    // div(k grad T) into divu_source
    compute_laps_T(divu_source, temperature, GetVecOfConstPtrs(k));

    for (int lev = 0; lev <= finest_level; ++lev) {
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(*divu_source[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
        {
            Box const& bx = mfi.tilebox();
            FArrayBox cp_fab(bx, 1, The_Async_Arena());
            compute_cp(lev, mfi, cp_fab);
            Array4<Real const> const& cp = cp_fab.const_array();
            Array4<Real> const& S = divu_source[lev]->array(mfi);
            Array4<Real const> const& rho = density[lev]->const_array(mfi);
            Array4<Real const> const& T = temperature[lev]->const_array(mfi);
            ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int kk) noexcept
            {
                S(i,j,kk) /= rho(i,j,kk) * cp(i,j,kk) * T(i,j,kk);
            });
        }
    }
}

// Compute S from the new-time state into divu_source.  The coarse data under the fine
// levels is replaced by the average of the fine data, as for the state.
void
incflo::update_divu_source (Real time)
{
    if (!m_use_divu_source) { return; }

    // Fill one ghost cell of the state, so that compute_divu_source can use a stencil
    for (int lev = 0; lev <= finest_level; ++lev) {
        auto& ld = *m_leveldata[lev];
        fillpatch_density(lev, m_t_new[lev], ld.density, 1);
        if (m_advect_tracer) {
            fillpatch_tracer(lev, m_t_new[lev], ld.tracer, 1);
        }
        if (m_use_temperature) {
            fillpatch_temperature(lev, m_t_new[lev], ld.temperature, 1);
        }
    }

    compute_divu_source(get_divu_source_new(), get_density_new_const(),
                        get_tracer_new_const(), get_temperature_new_const(), time);

    for (int lev = finest_level-1; lev >= 0; --lev) {
        amrex::average_down(m_leveldata[lev+1]->divu_source, m_leveldata[lev]->divu_source,
                            0, 1, refRatio(lev));
    }
}

void
incflo::compute_divu_source_nph ()
{
    if (!m_use_divu_source) { return; }

    Real const half_dt = Real(0.5) * m_dt;
    for (int lev = 0; lev <= finest_level; ++lev) {
        auto& ld = *m_leveldata[lev];
        MultiFab::LinComb(ld.divu_source_nph, Real(1.0), ld.divu_source_o, 0,
                          half_dt, ld.dsdt, 0, 0, 1, 0);
    }

    // The edge-state prediction reads S in ghost cells, including those at the
    // coarse/fine boundary
    Real const time_nph = m_cur_time + half_dt;
    auto divu_source_nph = get_divu_source_nph();
    for (int lev = 0; lev <= finest_level; ++lev) {
        fillpatch_divu_source(lev, time_nph, *divu_source_nph[lev], divu_source_nph,
                              nghost_divu_source_nph());
    }
}

void
incflo::compute_dsdt ()
{
    if (!m_use_divu_source) { return; }

    Real const dtinv = Real(1.0) / m_dt;
    for (int lev = 0; lev <= finest_level; ++lev) {
        auto& ld = *m_leveldata[lev];
        MultiFab::LinComb(ld.dsdt, dtinv, ld.divu_source, 0,
                          -dtinv, ld.divu_source_o, 0, 0, 1, 0);
    }
}

//
// incflo supports div(u) = S in open domains: the volume that S makes leaves through a
// pressure outflow (or enters through it, where S < 0).
//
// - Pressure inflow and mixed boundaries abort: no test covers them, and S could make the
//   fluid leave through a pressure inflow.  Direction-dependent boundaries abort too:
//   enforceInOutSolvability matches the outflow to the inflow, which assumes that the
//   integral of S is zero.
// - Mass inflow without a pressure outflow aborts: the flow through every boundary is then
//   prescribed and cannot match the integral of S, and MLMG would silently remove the
//   mismatch from the right-hand sides of the projections.
// - A closed domain (only walls and periodic boundaries) aborts unless
//   incflo.divu_source_allow_closed = 1, see print_divu_source_integral.
//
void
incflo::check_divu_source_bcs () const
{
    if (!m_use_divu_source) { return; }

    bool has_pressure_outflow = false;
    bool has_mass_inflow = false;
    for (OrientationIter oit; oit; ++oit) {
        auto const bct = m_bc_type[oit()];
        if (bct == BC::pressure_inflow || bct == BC::mixed || bct == BC::direction_dependent) {
            amrex::Abort("incflo.use_divu_source is not yet implemented with pressure inflow, "
                         "mixed or direction_dependent boundaries");
        }
        if (bct == BC::pressure_outflow) { has_pressure_outflow = true; }
        if (bct == BC::mass_inflow) { has_mass_inflow = true; }
    }
    if (has_mass_inflow && !has_pressure_outflow) {
        amrex::Abort("incflo.use_divu_source: mass inflow needs a pressure outflow, since the "
                     "flow through the other boundaries is prescribed and cannot match the "
                     "integral of S");
    }

    if (closed_domain()) {
        if (!m_divu_source_allow_closed) {
            amrex::Abort("incflo.use_divu_source is not supported in a closed domain (only "
                         "walls and periodic boundaries); set "
                         "incflo.divu_source_allow_closed = 1 to run anyway");
        }
        amrex::Print() << "WARNING: incflo.use_divu_source in a closed domain "
                          "(incflo.divu_source_allow_closed = 1): the integral of S must be "
                          "zero, as in a periodic or adiabatic closed domain.  The projections "
                          "remove any nonzero mean of S and the advection does not, so a "
                          "nonzero integral (above truncation error) gives inconsistent results.  "
                          "incflo does not evolve the thermodynamic pressure or add the "
                          "compression heating that a nonzero integral implies.\n";
    }
}

bool
incflo::closed_domain () const
{
    for (OrientationIter oit; oit; ++oit) {
        auto const bct = m_bc_type[oit()];
        if (bct != BC::periodic && bct != BC::slip_wall && bct != BC::no_slip_wall) {
            return false;
        }
    }
    return true;
}

//
// In a closed domain the projections are singular, and MLMG removes the mean of their
// right-hand sides, so the velocity satisfies div(u) = S - mean(S).  The integral of S is a
// sum over the cells, so even when the exact integral is zero it is only zero to truncation
// error (larger with AMR).  Print it relative to the integral of |S| (with incflo.verbose > 1).
//
void
incflo::print_divu_source_integral () const
{
    if (!closed_domain()) { return; }

    Vector<MultiFab const*> S(finest_level+1);
    Vector<MultiFab> abs_S(finest_level+1);
    for (int lev = 0; lev <= finest_level; ++lev) {
        S[lev] = &m_leveldata[lev]->divu_source;
        abs_S[lev].define(grids[lev], dmap[lev], 1, 0, MFInfo(), Factory(lev));
        MultiFab::Copy(abs_S[lev], *S[lev], 0, 0, 1, 0);
        abs_S[lev].abs(0, 1);
    }
    Real const sum_S     = amrex::volumeWeightedSum(S, 0, Geom(), refRatio());
    Real const sum_abs_S = amrex::volumeWeightedSum(GetVecOfConstPtrs(abs_S), 0, Geom(),
                                                    refRatio());
    Real const ratio = (sum_abs_S > Real(0.0)) ? std::abs(sum_S) / sum_abs_S : Real(0.0);

    amrex::Print() << "Closed domain: integral of S = " << sum_S << ", " << ratio
                   << " of the integral of |S|\n";
}

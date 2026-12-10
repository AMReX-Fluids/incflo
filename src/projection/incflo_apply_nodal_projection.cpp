#include <AMReX_BC_TYPES.H>
#include <AMReX_PhysBCFunct.H>
#include <hydro_utils.H>
#include <incflo.H>
#include <prob_bc.H>
#include <memory>

using namespace amrex;

//
// Computes the following decomposition:
//
//    u + dt grad(phi) / ro = u*,     where div(u) = S
//
// where u* is a non-div-free velocity field, stored
// by components in u, v, and w. The resulting velocity field, u, overwrites the value
// of u* in u, v, and w.  S is zero unless incflo.use_divu_source = 1.
//
// phi is an auxiliary function related to the pressure p by the relation:
//
//     new p  = phi
//
// except in the initial projection when
//
//     new p  = old p + phi     (nstep has its initial value -1)
//
// Note: scaling_factor equals dt except when called during initial projection, when it is 1.0
//
void incflo::ApplyNodalProjection (Vector<MultiFab const*> density,
                                   Real time, Real scaling_factor, bool incremental)
{
    // If we have dropped the dt substantially for whatever reason,
    // use a different form of the approximate projection that
    // projects (U^*-U^n + dt Gp) rather than (U^* + dt Gp)

    bool proj_for_small_dt = (time > 0.0 && m_dt < 0.1 * m_prev_dt);

    // Add the ( grad p /ro ) back to u* (note the +dt)
    if (!incremental)
    {
        for (int lev = 0; lev <= finest_level; lev++)
        {
            auto& ld = *m_leveldata[lev];
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(ld.velocity,TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                Box const& bx = mfi.tilebox();
                Array4<Real> const& u = ld.velocity.array(mfi);
                Array4<Real const> const& rho = density[lev]->const_array(mfi);
                Array4<Real const> const& gp = ld.gp.const_array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    Real soverrho = scaling_factor / rho(i,j,k);
                    AMREX_D_TERM(u(i,j,k,0) += gp(i,j,k,0) * soverrho;,
                                 u(i,j,k,1) += gp(i,j,k,1) * soverrho;,
                                 u(i,j,k,2) += gp(i,j,k,2) * soverrho;);
                });
            }
        }
    }

    // Define "vel" to be U^* - U^n rather than U^*
    if (proj_for_small_dt || incremental)
    {
        for (int lev = 0; lev <= finest_level; ++lev) {
            MultiFab::Subtract(m_leveldata[lev]->velocity,
                               m_leveldata[lev]->velocity_o, 0, 0, AMREX_SPACEDIM, 0);
        }
    }

    Vector<MultiFab*> vel;
    for (int lev = 0; lev <= finest_level; ++lev) {
        vel.push_back(&(m_leveldata[lev]->velocity));
    }

    // Cell-centered source term for the divergence constraint div(u) = S.  The nodal
    // projector solves div(sigma grad(phi)) = div(vel) + S_cc, so S_cc = -S.  When the
    // projected field is U^* - U^n, the source is the change in S over the step.
    Vector<MultiFab> neg_S;
    Vector<MultiFab* > Source(finest_level+1, nullptr);
    if (m_use_divu_source)
    {
        if (m_verbose > 1) { print_divu_source_integral(); }

        neg_S.resize(finest_level+1);
        for (int lev = 0; lev <= finest_level; ++lev) {
            auto const& ld = *m_leveldata[lev];
            neg_S[lev].define(grids[lev], dmap[lev], 1, 0, MFInfo(), Factory(lev));
            if (proj_for_small_dt || incremental) {
                MultiFab::LinComb(neg_S[lev], Real(-1.0), ld.divu_source, 0,
                                  Real(1.0), ld.divu_source_o, 0, 0, 1, 0);
            } else {
                MultiFab::Copy(neg_S[lev], ld.divu_source, 0, 0, 1, 0);
                neg_S[lev].mult(Real(-1.0));
            }
            Source[lev] = &neg_S[lev];
        }
    }

    bool set_inflow_bc = !proj_for_small_dt && !incremental;
    ApplyNodalProjection(density, vel, Source, time, scaling_factor,
                         incremental, set_inflow_bc);

    // Define "vel" to be U^{n+1} rather than (U^{n+1}-U^n)
    if (proj_for_small_dt || incremental)
    {
        for (int lev = 0; lev <= finest_level; ++lev) {
            MultiFab::Add(m_leveldata[lev]->velocity,
                          m_leveldata[lev]->velocity_o, 0, 0, AMREX_SPACEDIM, 0);
        }
    }
}

void incflo::ApplyNodalProjection (Vector<MultiFab const*> const& density,
                                   Vector<MultiFab      *>        vel,
                                   Vector<MultiFab      *> const& divu_Source,
                                   Real time, Real scaling_factor, bool incremental,
                                   bool set_inflow_bc)
{
    Vector<amrex::MultiFab> sigma(finest_level+1);
    if (!m_constant_density)
    {
        for (int lev = 0; lev <= finest_level; ++lev )
        {
            sigma[lev].define(grids[lev], dmap[lev], 1, 0, MFInfo(), *m_factory[lev]);
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
            for (MFIter mfi(sigma[lev],TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                Box const& bx = mfi.tilebox();
                Array4<Real> const& sig = sigma[lev].array(mfi);
                Array4<Real const> const& rho = density[lev]->const_array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    sig(i,j,k) = scaling_factor / rho(i,j,k);
                });
            }
        }
    }

    // Perform projection
    std::unique_ptr<Hydro::NodalProjector> nodal_projector;

    auto bclo = get_projection_bc(Orientation::low);
    auto bchi = get_projection_bc(Orientation::high);

    for (int lev = 0; lev <= finest_level; ++lev) {
#ifdef AMREX_USE_EB
        if (m_eb_flow.enabled) {
           set_eb_velocity(lev, time, *get_velocity_eb()[lev], 1);
        }
#endif
        vel[lev]->setBndry(0.0);
        if (set_inflow_bc) {
            // Only the inflow boundary gets set here
            IntVect nghost(1);
            amrex::Vector<amrex::BCRec> inflow_bcr;
            inflow_bcr.resize(AMREX_SPACEDIM);
            for (OrientationIter oit; oit; ++oit) {
                if (m_bc_type[oit()] == BC::mass_inflow) {
                    AMREX_D_TERM(inflow_bcr[0].set(oit(), BCType::ext_dir);,
                                 inflow_bcr[1].set(oit(), BCType::ext_dir);,
                                 inflow_bcr[2].set(oit(), BCType::ext_dir));
                } else if (m_bc_type[oit()] == BC::direction_dependent) {
                    AMREX_D_TERM(inflow_bcr[0].set(oit(), BCType::direction_dependent);,
                                 inflow_bcr[1].set(oit(), BCType::direction_dependent);,
                                 inflow_bcr[2].set(oit(), BCType::direction_dependent));
                }
            }

            PhysBCFunct<GpuBndryFuncFab<IncfloVelFill> > physbc
                (geom[lev], inflow_bcr, IncfloVelFill{m_probtype, m_bc_velocity});

            physbc(*vel[lev], 0, AMREX_SPACEDIM, nghost, time, 0);

            // We make sure to only fill "nghost" ghost cells so we don't accidentally
            // over-write good ghost cell values with unfilled ghost cell values
            vel[lev]->EnforcePeriodicity(0, AMREX_SPACEDIM, nghost, geom[lev].periodicity());
        }
    }

    // Enforce solvability by matching outflow to inflow.
    if (has_inout_bndry && set_inflow_bc)
    {
        Vector<Array<MultiFab, AMREX_SPACEDIM>> vel_vec(finest_level+1);

        for (int lev = 0; lev <= finest_level; lev++) {
            AMREX_D_TERM(vel_vec[lev][0] = MultiFab(*vel[lev], amrex::make_alias, 0, 1);,
                         vel_vec[lev][1] = MultiFab(*vel[lev], amrex::make_alias, 1, 1);,
                         vel_vec[lev][2] = MultiFab(*vel[lev], amrex::make_alias, 2, 1););
        }

        HydroUtils::enforceInOutSolvability(GetVecOfArrOfPtrs(vel_vec), get_velocity_bcrec().data(), geom, true);
    }

    LPInfo info;
    info.setMaxCoarseningLevel(m_nodal_mg_max_coarsening_level);
    info.setMixedPrecision(m_nodal_mixed_precision);

    // Cell-centered source, -S (see above); none for div(u) = 0
    Vector<MultiFab*> S_cc;
    if (!divu_Source.empty() && divu_Source[0] != nullptr) {
        S_cc = divu_Source;
    }

    if (m_constant_density)
    {
        Real constant_sigma = scaling_factor / m_ro_0;
        nodal_projector = std::make_unique<Hydro::NodalProjector>(vel, constant_sigma,
                                         Geom(0,finest_level), info, S_cc);
    } else
    {
        nodal_projector = std::make_unique<Hydro::NodalProjector>(vel, GetVecOfConstPtrs(sigma),
                                         Geom(0,finest_level), info, S_cc);
    }
    nodal_projector->setDomainBC(bclo, bchi);

#ifdef AMREX_USE_EB
    if (m_eb_flow.enabled) {
       for(int lev = 0; lev <= finest_level; ++lev) {
          nodal_projector->getLinOp().setEBInflowVelocity(lev, *get_velocity_eb()[lev]);
       }
    }

    if(m_has_mixedBC)
    {
        // We use an overset mask to effectively apply the mixed BC
        for(int lev = 0; lev <= finest_level; ++lev)
        {
            const auto mask = make_nodalBC_mask(lev);
            nodal_projector->getLinOp().setOversetMask(lev, mask);
        }
    }

#endif

    nodal_projector->project(m_nodal_mg_rtol, m_nodal_mg_atol);

    // Get phi and fluxes
    auto phi = nodal_projector->getPhi();
    auto gradphi = nodal_projector->getGradPhi();

    for(int lev = 0; lev <= finest_level; lev++)
    {
        auto& ld = *m_leveldata[lev];
#ifdef _OPENMP
#pragma omp parallel if (Gpu::notInLaunchRegion())
#endif
        for (MFIter mfi(ld.gp,TilingIfNotGPU()); mfi.isValid(); ++mfi) {
            Box const& tbx = mfi.tilebox();
            Box const& nbx = mfi.nodaltilebox();
            Array4<Real> const& gp_lev = ld.gp.array(mfi);
            Array4<Real> const& p_lev = ld.p_nd.array(mfi);
            Array4<Real const> const& gp_proj = gradphi[lev]->const_array(mfi);
            Array4<Real const> const& p_proj = phi[lev]->const_array(mfi);
            if (incremental) {
                ParallelFor(tbx, AMREX_SPACEDIM,
                [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
                {
                    gp_lev(i,j,k,n) += gp_proj(i,j,k,n);
                });
                ParallelFor(nbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    p_lev (i,j,k) += p_proj(i,j,k);
                });
            } else {
                ParallelFor(tbx, AMREX_SPACEDIM,
                [=] AMREX_GPU_DEVICE (int i, int j, int k, int n) noexcept
                {
                    gp_lev(i,j,k,n) = gp_proj(i,j,k,n);
                });
                ParallelFor(nbx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    p_lev(i,j,k) = p_proj(i,j,k);
                });
            }
        }
    }

    for (int lev = finest_level-1; lev >= 0; --lev) {
#ifdef AMREX_USE_EB
        amrex::EB_average_down(m_leveldata[lev+1]->gp, m_leveldata[lev]->gp,
                               0, AMREX_SPACEDIM, refRatio(lev));
#else
        amrex::average_down(m_leveldata[lev+1]->gp, m_leveldata[lev]->gp,
                            0, AMREX_SPACEDIM, refRatio(lev));
#endif
    }
}

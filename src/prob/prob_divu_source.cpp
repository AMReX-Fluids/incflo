#include <incflo.H>
#include <prob_divu_ballistic.H>

using namespace amrex;

//
// Analytic S(x,t) of the probtypes that have one, on every level.  Returns false, without
// touching divu_source, for the other probtypes, whose S compute_divu_source then computes
// from the state.  A new probtype with an analytic S only needs a block here.
//
bool incflo::prob_divu_source (Vector<MultiFab*> const& divu_source, Real time) const
{
    if (603 == m_probtype)
    {
        // The ballistic potential flow (prob_divu_ballistic.H)
        GpuArray<Real,AMREX_SPACEDIM> const U{AMREX_D_DECL(m_ic_u, m_ic_v, m_ic_w)};
        for (int lev = 0; lev <= finest_level; ++lev)
        {
            auto const& dx = geom[lev].CellSizeArray();
            auto const& problo = geom[lev].ProbLoArray();
            auto const& probhi = geom[lev].ProbHiArray();
            GpuArray<int,AMREX_SPACEDIM> wall;
            for (int d = 0; d < AMREX_SPACEDIM; ++d) { wall[d] = geom[lev].isPeriodic(d) ? 0 : 1; }
            for (MFIter mfi(*divu_source[lev], TilingIfNotGPU()); mfi.isValid(); ++mfi)
            {
                Box const& bx = mfi.tilebox();
                Array4<Real> const& S = divu_source[lev]->array(mfi);
                ParallelFor(bx, [=] AMREX_GPU_DEVICE (int i, int j, int k) noexcept
                {
                    IntVect const iv(AMREX_D_DECL(i,j,k));
                    GpuArray<Real,AMREX_SPACEDIM> x;
                    for (int d = 0; d < AMREX_SPACEDIM; ++d) {
                        x[d] = problo[d] + (Real(iv[d]) + Real(0.5)) * dx[d];
                    }
                    IncfloDivuBallistic r;
                    incflo_divu_ballistic(x, time, U, problo, probhi, wall, r);
                    S(i,j,k) = r.S;
                });
            }
        }
        return true;
    }

    return false;
}

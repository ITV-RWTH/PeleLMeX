#include <PeleLMeX.H>
#include <PeleLMeX_K.H>
#ifdef PELE_USE_PLASMA
#include <PeleLMeX_EF_Constants.H>
#endif

void
PeleLM::advanceChemistry(const std::unique_ptr<AdvanceAdvData>& advData)
{
  BL_PROFILE("PeleLMeX::advanceChemistry()");

  for (int lev = finest_level; lev >= 0; --lev) {
    if (lev != finest_level) {
      advanceChemistryBAChem(lev, m_dt, advData->Forcing[lev]);
    } else {
      // If we defined a new BA for chem on finest level, use that instead of
      // the default one
      if (m_max_grid_size_chem.min() > 0) {
        advanceChemistryBAChem(lev, m_dt, advData->Forcing[lev]);
      } else {
        advanceChemistry(lev, m_dt, advData->Forcing[lev]);
      }
    }
  }
}

// This advanceChemistry is called on the finest level
// It works with the AmrCore BoxArray and do not involve ParallelCopy
void
PeleLM::advanceChemistry(
  const int lev, const amrex::Real a_dt, amrex::MultiFab& a_extForcing)
{
  BL_PROFILE("PeleLMeX::advanceChemistry_Lev" + std::to_string(lev) + "()");

  auto* ldataOld_p = getLevelDataPtr(lev, AmrOldTime);
  auto* ldataNew_p = getLevelDataPtr(lev, AmrNewTime);
  auto* ldataR_p = getLevelDataReactPtr(lev);

  // Setup EB-covered cells mask
  amrex::iMultiFab mask(grids[lev], dmap[lev], 1, 0);
#ifdef AMREX_USE_EB
  getCoveredIMask(lev, mask);
#else
  mask.setVal(1);
#endif

  amrex::MFItInfo mfi_info;
  if (amrex::Gpu::notInLaunchRegion()) {
    mfi_info.EnableTiling().SetDynamic(true);
  }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
  for (amrex::MFIter mfi(ldataNew_p->state, mfi_info); mfi.isValid(); ++mfi) {
    const amrex::Box& bx = mfi.tilebox();
    auto const& rhoY_o = ldataOld_p->state.const_array(mfi, FIRSTSPEC);
    auto const& rhoH_o = ldataOld_p->state.const_array(mfi, RHOH);
    auto const& temp_o = ldataOld_p->state.const_array(mfi, TEMP);
    auto const& rhoY_n = ldataNew_p->state.array(mfi, FIRSTSPEC);
    auto const& rhoH_n = ldataNew_p->state.array(mfi, RHOH);
    auto const& temp_n = ldataNew_p->state.array(mfi, TEMP);
    auto const& extF_rhoY = a_extForcing.array(mfi, 0);
    auto const& extF_rhoH = a_extForcing.array(mfi, NUM_SPECIES);
    auto const& fcl = ldataR_p->functC.array(mfi);
    auto const& mask_arr = mask.array(mfi);

    // Reset new to old and convert MKS -> CGS
    amrex::ParallelFor(
      bx, NUM_SPECIES,
      [rhoY_o, rhoY_n,
       extF_rhoY] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
        rhoY_n(i, j, k, n) = m2c::Rho(rhoY_o(i, j, k, n));
        extF_rhoY(i, j, k, n) = m2c::Rho(extF_rhoY(i, j, k, n));
        ;
      });
    amrex::ParallelFor(
      bx, [temp_n, temp_o, rhoH_n, rhoH_o,
           extF_rhoH] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        temp_n(i, j, k) = temp_o(i, j, k);
        rhoH_n(i, j, k) = m2c::RhoH(rhoH_o(i, j, k));
        extF_rhoH(i, j, k) = m2c::RhoH(extF_rhoH(i, j, k));
      });

#ifdef PELE_USE_PLASMA
    // Pass nE -> rhoY_e & FnE -> FrhoY_e
    auto const& nE_o = ldataOld_p->state.const_array(mfi, NE);
    auto const& FnE = a_extForcing.array(mfi, NUM_SPECIES + 1);
    auto const& rhoYe_n = ldataNew_p->state.array(mfi, FIRSTSPEC + E_ID);
    auto const& FrhoYe = a_extForcing.array(mfi, E_ID);
    auto eos = pele::physics::PhysicsType::eos(&eos_parms.host_parm());
    amrex::Real mwt[NUM_SPECIES] = {0.0};
    eos.molecular_weight(mwt);
    amrex::ParallelFor(
      bx, [rhoYe_n, nE_o, mwt, FrhoYe,
           FnE] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        rhoYe_n(i, j, k) = nE_o(i, j, k) / Na * mwt[E_ID] * 1.0e-6;
        FrhoYe(i, j, k) = FnE(i, j, k) / Na * mwt[E_ID] * 1.0e-6;
      });
#endif

    amrex::Real dt_incr = a_dt;
    amrex::Real time_chem = 0;
    /* Solve */
    m_reactor->react(
      bx, rhoY_n, extF_rhoY, temp_n, rhoH_n, extF_rhoH, fcl, mask_arr, dt_incr,
      time_chem
#ifdef AMREX_USE_GPU
      ,
      amrex::Gpu::gpuStream()
#endif
    );

    // Convert CGS -> MKS
    amrex::ParallelFor(
      bx, NUM_SPECIES,
      [rhoY_n,
       extF_rhoY] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
        rhoY_n(i, j, k, n) = c2m::Rho(rhoY_n(i, j, k, n));
        extF_rhoY(i, j, k, n) = c2m::Rho(extF_rhoY(i, j, k, n));
      });
    amrex::ParallelFor(
      bx, [rhoH_n, extF_rhoH] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        rhoH_n(i, j, k) = c2m::RhoH(rhoH_n(i, j, k));
        extF_rhoH(i, j, k) = c2m::RhoH(extF_rhoH(i, j, k));
      });
#ifdef PELE_USE_PLASMA
    // rhoY_e -> nE and set rhoY_e to zero
    auto const& nE_n = ldataNew_p->state.array(mfi, NE);
    amrex::Real invmwt[NUM_SPECIES] = {0.0};
    eos.inv_molecular_weight(invmwt);
    amrex::ParallelFor(
      bx, [nE_n, rhoYe_n, invmwt,
           extF_rhoY] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        nE_n(i, j, k) = rhoYe_n(i, j, k) * Na * invmwt[E_ID] * 1.0e3;
        rhoYe_n(i, j, k) = 0.0;
        extF_rhoY(i, j, k, E_ID) = 0.0;
      });
#endif

#ifdef AMREX_USE_GPU
    amrex::Gpu::Device::streamSynchronize();
#endif
  }

  // Set reaction term

  auto const& state_o_ma = ldataOld_p->state.const_arrays();
  auto const& state_n_ma = ldataNew_p->state.const_arrays();
  auto const& extF_ma = a_extForcing.const_arrays();
  auto const& rhoYdot_ma = ldataR_p->I_R.arrays();
  const amrex::Real dt_inv = 1.0 / a_dt;
  amrex::ParallelFor(
    ldataNew_p->state, amrex::IntVect(0), NUM_SPECIES,
    [state_o_ma, state_n_ma, extF_ma, rhoYdot_ma,
     dt_inv] AMREX_GPU_DEVICE(int box_no, int i, int j, int k, int n) noexcept {
      amrex::Array4<amrex::Real const> rhoY_o(state_o_ma[box_no], FIRSTSPEC);
      amrex::Array4<amrex::Real const> rhoY_n(state_n_ma[box_no], FIRSTSPEC);
      rhoYdot_ma[box_no](i, j, k, n) =
        -(rhoY_o(i, j, k, n) - rhoY_n(i, j, k, n)) * dt_inv -
        extF_ma[box_no](i, j, k, n);
    });
#ifdef PELE_USE_PLASMA
  amrex::ParallelFor(
    ldataNew_p->state,
    [state_n_ma, state_o_ma, extF_ma, rhoYdot_ma,
     dt_inv] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
      amrex::Array4<amrex::Real const> nE_o(state_o_ma[box_no], NE);
      amrex::Array4<amrex::Real const> nE_n(state_n_ma[box_no], NE);
      amrex::Array4<amrex::Real const> FnE(extF_ma[box_no], NUM_SPECIES + 1);
      amrex::Array4<amrex::Real> nEdot(rhoYdot_ma[box_no], NUM_SPECIES);
      nEdot(i, j, k) = -(nE_o(i, j, k) - nE_n(i, j, k)) * dt_inv - FnE(i, j, k);
    });
#endif
  amrex::Gpu::streamSynchronize();
}

// This advanceChemistry works with BoxArrays built such that each box
// is either covered or uncovered and chem. integrator is called only
// on uncovered boxes.
void
PeleLM::advanceChemistryBAChem(
  const int lev, const amrex::Real a_dt, amrex::MultiFab& a_extForcing)
{
  BL_PROFILE("PeleLMeX::advanceChemistry_Lev" + std::to_string(lev) + "()");

  auto* ldataOld_p = getLevelDataPtr(lev, AmrOldTime);
  auto* ldataNew_p = getLevelDataPtr(lev, AmrNewTime);
  auto* ldataR_p = getLevelDataReactPtr(lev);

  // Set chemistry MFs based on baChem and dmapChem
  amrex::MultiFab chemState(
    *m_baChem[lev], *m_dmapChem[lev], NUM_SPECIES + 3, 0);
  amrex::MultiFab chemForcing(
    *m_baChem[lev], *m_dmapChem[lev], nCompForcing(), 0);
  amrex::MultiFab functC(*m_baChem[lev], *m_dmapChem[lev], 1, 0);
#ifdef PELE_USE_PLASMA
  amrex::MultiFab chemnE(*m_baChem[lev], *m_dmapChem[lev], 1, 0);
#endif

  // Setup EB covered cells mask
  amrex::iMultiFab mask(*m_baChem[lev], *m_dmapChem[lev], 1, 0);
#ifdef AMREX_USE_EB
  getCoveredIMask(lev, mask);
#else
  mask.setVal(1);
#endif

  // ParallelCopy into chem MFs
  chemState.ParallelCopy(ldataOld_p->state, FIRSTSPEC, 0, NUM_SPECIES + 3);
  chemForcing.ParallelCopy(a_extForcing, 0, 0, nCompForcing());
#ifdef PELE_USE_PLASMA
  chemnE.ParallelCopy(ldataOld_p->state, NE, 0, 1);
#endif

  amrex::MFItInfo mfi_info;
  if (amrex::Gpu::notInLaunchRegion()) {
    mfi_info.EnableTiling().SetDynamic(true);
  }
#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
  for (amrex::MFIter mfi(chemState, mfi_info); mfi.isValid(); ++mfi) {
    const amrex::Box& bx = mfi.tilebox();
    auto const& rhoY_o = chemState.array(mfi, 0);
    auto const& rhoH_o = chemState.array(mfi, NUM_SPECIES);
    auto const& temp_o = chemState.array(mfi, NUM_SPECIES + 1);
    auto const& extF_rhoY = chemForcing.array(mfi, 0);
    auto const& extF_rhoH = chemForcing.array(mfi, NUM_SPECIES);
    auto const& fcl = functC.array(mfi);
    auto const& mask_arr = mask.array(mfi);

    // Convert MKS -> CGS
    amrex::ParallelFor(
      bx, NUM_SPECIES,
      [rhoY_o,
       extF_rhoY] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
        rhoY_o(i, j, k, n) = m2c::Rho(rhoY_o(i, j, k, n));
        extF_rhoY(i, j, k, n) = m2c::Rho(extF_rhoY(i, j, k, n));
        ;
      });
    amrex::ParallelFor(
      bx, [rhoH_o, extF_rhoH] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        rhoH_o(i, j, k) = m2c::RhoH(rhoH_o(i, j, k));
        extF_rhoH(i, j, k) = m2c::RhoH(extF_rhoH(i, j, k));
      });
#ifdef PELE_USE_PLASMA
    // Pass nE -> rhoY_e & FnE -> FrhoY_e
    auto const& nE_o = chemnE.array(mfi);
    auto const& FnE = chemForcing.array(mfi, NUM_SPECIES + 1);
    auto const& rhoYe_o = chemState.array(mfi, E_ID);
    auto const& FrhoYe = chemForcing.array(mfi, E_ID);
    auto eos = pele::physics::PhysicsType::eos(&eos_parms.host_parm());
    amrex::Real mwt[NUM_SPECIES] = {0.0};
    eos.molecular_weight(mwt);
    amrex::ParallelFor(
      bx, [rhoYe_o, nE_o, mwt, FrhoYe,
           FnE] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        rhoYe_o(i, j, k) = nE_o(i, j, k) / Na * mwt[E_ID] * 1.0e-6;
        FrhoYe(i, j, k) = FnE(i, j, k) / Na * mwt[E_ID] * 1.0e-6;
      });
#endif

    // Do reaction only on uncovered box
    const int do_reactionBox = m_baChemFlag[lev][mfi.index()];

    if (do_reactionBox != 0) {
      // Do reaction as usual using PelePhysics chemistry integrator
      amrex::Real dt_incr = a_dt;
      amrex::Real time_chem = 0;
      /* Solve */
      m_reactor->react(
        bx, rhoY_o, extF_rhoY, temp_o, rhoH_o, extF_rhoH, fcl, mask_arr,
        dt_incr, time_chem
#ifdef AMREX_USE_GPU
        ,
        amrex::Gpu::gpuStream()
#endif
      );
    } else {
      // Just set the function call to 0.0
      amrex::ParallelFor(
        bx, [fcl] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          fcl(i, j, k) = 0.0;
        });
    }

    // Convert CGS -> MKS
    amrex::ParallelFor(
      bx, NUM_SPECIES,
      [rhoY_o] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
        rhoY_o(i, j, k, n) = c2m::Rho(rhoY_o(i, j, k, n));
      });
    amrex::ParallelFor(
      bx, [rhoH_o] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        rhoH_o(i, j, k) = c2m::RhoH(rhoH_o(i, j, k));
      });
#ifdef PELE_USE_PLASMA
    // rhoY_e -> nE and set rhoY_e to zero
    amrex::Real invmwt[NUM_SPECIES] = {0.0};
    eos.inv_molecular_weight(invmwt);
    ParallelFor(
      bx,
      [nE_o, rhoYe_o, invmwt] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
        nE_o(i, j, k) = rhoYe_o(i, j, k) * Na * invmwt[E_ID] * 1.0e3;
        rhoYe_o(i, j, k) = 0.0;
      });
#endif

#ifdef AMREX_USE_GPU
    amrex::Gpu::Device::streamSynchronize();
#endif
  }

  // ParallelCopy into newstate MFs
  // Get the entire new state
  amrex::MultiFab StateTemp(grids[lev], dmap[lev], NUM_SPECIES + 3, 0);
  StateTemp.ParallelCopy(chemState, 0, 0, NUM_SPECIES + 3);
  ldataR_p->functC.ParallelCopy(functC, 0, 0, 1);
#ifdef PELE_USE_PLASMA
  amrex::MultiFab nETemp(grids[lev], dmap[lev], 1, 0);
  nETemp.ParallelCopy(chemnE, 0, 0, 1);
  auto const& nE_tmp_ma = nETemp.const_arrays();
#endif

  // Pass from temp state MF to leveldata and set reaction term
  auto const& state_tmp_ma = StateTemp.const_arrays();
  auto const& state_o_ma = ldataOld_p->state.const_arrays();
  auto const& state_n_ma = ldataNew_p->state.arrays();
  auto const& extF_ma = a_extForcing.const_arrays();
  auto const& rhoYdot_ma = ldataR_p->I_R.arrays();
  const amrex::Real dt_inv = 1.0 / a_dt;

  amrex::ParallelFor(
    ldataNew_p->state, amrex::IntVect(0), NUM_SPECIES,
    [state_tmp_ma, state_n_ma, state_o_ma, extF_ma, rhoYdot_ma,
     dt_inv] AMREX_GPU_DEVICE(int box_no, int i, int j, int k, int n) noexcept {
      amrex::Array4<amrex::Real const> rhoY_o(state_o_ma[box_no], FIRSTSPEC);
      amrex::Array4<amrex::Real> rhoY_n(state_n_ma[box_no], FIRSTSPEC);
      rhoY_n(i, j, k, n) = state_tmp_ma[box_no](i, j, k, n);
      rhoYdot_ma[box_no](i, j, k, n) =
        -(rhoY_o(i, j, k, n) - rhoY_n(i, j, k, n)) * dt_inv -
        extF_ma[box_no](i, j, k, n);
    });
  amrex::ParallelFor(
    ldataNew_p->state, [state_tmp_ma, state_n_ma
#ifdef PELE_USE_PLASMA
                        ,
                        state_o_ma, extF_ma, rhoYdot_ma, nE_tmp_ma, dt_inv
#endif
  ] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
      amrex::Array4<amrex::Real> rhoH_n(state_n_ma[box_no], RHOH);
      amrex::Array4<amrex::Real> temp_n(state_n_ma[box_no], TEMP);
      rhoH_n(i, j, k) = state_tmp_ma[box_no](i, j, k, NUM_SPECIES);
      temp_n(i, j, k) = state_tmp_ma[box_no](i, j, k, NUM_SPECIES + 1);
#ifdef PELE_USE_PLASMA
      amrex::Array4<amrex::Real> nE_n(state_n_ma[box_no], NE);
      amrex::Array4<amrex::Real const> nE_o(state_o_ma[box_no], NE);
      amrex::Array4<amrex::Real const> FnE(extF_ma[box_no], NUM_SPECIES + 1);
      amrex::Array4<amrex::Real> nEdot(rhoYdot_ma[box_no], NUM_SPECIES);
      // Pass into leveldata_new
      nE_n(i, j, k) = nE_tmp_ma[box_no](i, j, k);
      // Compute I_R
      nEdot(i, j, k) = -(nE_o(i, j, k) - nE_n(i, j, k)) * dt_inv - FnE(i, j, k);
#endif
    });
  amrex::Gpu::streamSynchronize();
}

void
PeleLM::computeInstantaneousReactionRate(
  const amrex::Vector<amrex::MultiFab*>& I_R, const TimeStamp a_time)
{
  for (int lev = 0; lev <= finest_level; ++lev) {
#ifdef PELE_USE_PLASMA
    computeInstantaneousReactionRateEF(lev, a_time, I_R[lev]);
#else
    computeInstantaneousReactionRate(lev, a_time, I_R[lev]);
#endif
  }
}

void
PeleLM::computeInstantaneousReactionRate(
  const int lev, const TimeStamp a_time, amrex::MultiFab* a_I_R)
{
  BL_PROFILE("PeleLMeX::computeInstantaneousReactionRate()");
  auto* ldata_p = getLevelDataPtr(lev, a_time);
  auto const* leosparm = eos_parms.device_parm();

#ifdef AMREX_USE_EB
  auto const& ebfact = EBFactory(lev);
#endif

#ifdef AMREX_USE_OMP
#pragma omp parallel if (amrex::Gpu::notInLaunchRegion())
#endif
  for (amrex::MFIter mfi(ldata_p->state, amrex::TilingIfNotGPU());
       mfi.isValid(); ++mfi) {
    const amrex::Box& bx = mfi.tilebox();
    auto const& rhoY = ldata_p->state.const_array(mfi, FIRSTSPEC);
    auto const& rhoH = ldata_p->state.const_array(mfi, RHOH);
    auto const& T = ldata_p->state.const_array(mfi, TEMP);
    auto const& rhoYdot = a_I_R->array(mfi);

#ifdef AMREX_USE_EB
    auto const& flagfab = ebfact.getMultiEBCellFlagFab()[mfi];
    auto const& flag = flagfab.const_array();
    if (flagfab.getType(bx) == amrex::FabType::covered) { // Covered boxes
      amrex::ParallelFor(
        bx, NUM_SPECIES,
        [rhoYdot] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
          rhoYdot(i, j, k, n) = 0.0;
        });
    } else if (flagfab.getType(bx) != amrex::FabType::regular) { // EB
                                                                 // containing
                                                                 // boxes
      amrex::ParallelFor(
        bx, [rhoYdot, flag, rhoY, rhoH, T,
             leosparm] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          if (flag(i, j, k).isCovered()) {
            for (int n = 0; n < NUM_SPECIES; ++n) {
              rhoYdot(i, j, k, n) = 0.0;
            }
          } else {
            reactionRateRhoY(i, j, k, rhoY, rhoH, T, rhoYdot, leosparm);
          }
        });
    } else
#endif
    {
      amrex::ParallelFor(
        bx, [rhoY, rhoH, T, rhoYdot,
             leosparm] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
          reactionRateRhoY(i, j, k, rhoY, rhoH, T, rhoYdot, leosparm);
        });
    }
  }
}

void
PeleLM::getScalarReactForce(const std::unique_ptr<AdvanceAdvData>& advData)
{
  // The differentialDiffusionUpdate just provided the {np1,kp1} AD state
  // -> use it to build the external forcing for the chemistry
  for (int lev = 0; lev <= finest_level; ++lev) {

    // Get t^{n} t^{np1} data pointer
    auto* ldataOld_p = getLevelDataPtr(lev, AmrOldTime);
    auto* ldataNew_p = getLevelDataPtr(lev, AmrNewTime);
    auto* ldataR_p = getLevelDataReactPtr(lev);

    auto const& state_o_ma = ldataOld_p->state.const_arrays();
    auto const& state_n_ma = ldataNew_p->state.const_arrays();
    auto const& react_ma = ldataR_p->I_R.const_arrays();
    auto const& extF_ma = advData->Forcing[lev].arrays();
    const amrex::Real dtinv = 1.0 / m_dt;

    const int limiter = m_chemForcingLimiter;
    const amrex::Real cellVol = AMREX_D_TERM(
      geom[lev].CellSize(0), *geom[lev].CellSize(1), *geom[lev].CellSize(2));

    // Mode 1 (clip): report the species mass it creates, before applying it
    if (limiter == 1 && m_verbose > 1) {
      auto r = amrex::ParReduce(
        amrex::TypeList<
          amrex::ReduceOpSum, amrex::ReduceOpSum, amrex::ReduceOpMax>{},
        amrex::TypeList<amrex::Long, amrex::Real, amrex::Real>{},
        advData->Forcing[lev], amrex::IntVect(0),
        [state_o_ma, state_n_ma, react_ma,
         dtinv] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept
          -> amrex::GpuTuple<amrex::Long, amrex::Real, amrex::Real> {
          amrex::Array4<amrex::Real const> rhoY_n(
            state_n_ma[box_no], FIRSTSPEC);
          amrex::Array4<amrex::Real const> rhoY_o(
            state_o_ma[box_no], FIRSTSPEC);
          amrex::Long count = 0;
          amrex::Real created = 0.0;
          amrex::Real created_max = 0.0;
          for (int n = 0; n < NUM_SPECIES; ++n) {
            const amrex::Real F =
              (rhoY_n(i, j, k, n) - rhoY_o(i, j, k, n)) * dtinv -
              react_ma[box_no](i, j, k, n);
            const amrex::Real Fmin =
              -amrex::max<amrex::Real>(rhoY_o(i, j, k, n), 0.0) * dtinv;
            if (F < Fmin) {
              ++count;
              created += (Fmin - F) / dtinv;
              created_max = amrex::max(created_max, (Fmin - F) / dtinv);
            }
          }
          return {count, created, created_max};
        });
      amrex::Long count = amrex::get<0>(r);
      amrex::Real created = amrex::get<1>(r) * cellVol;
      amrex::Real created_max = amrex::get<2>(r);
      amrex::ParallelDescriptor::ReduceLongSum(count);
      amrex::ParallelDescriptor::ReduceRealSum(created);
      amrex::ParallelDescriptor::ReduceRealMax(created_max);
      amrex::Print() << "   chem_forcing_limiter=1 on level " << lev << ": "
                     << count
                     << " (cell, species) clipped, species mass created "
                     << created << " kg, max rhoY added " << created_max
                     << " kg/m3\n";
    }

    amrex::ParallelFor(
      advData->Forcing[lev], amrex::IntVect(0), NUM_SPECIES,
      [state_o_ma, state_n_ma, extF_ma, react_ma, dtinv,
       limiter] AMREX_GPU_DEVICE(int box_no, int i, int j, int k, int n) noexcept {
        amrex::Array4<amrex::Real const> rhoY_n(state_n_ma[box_no], FIRSTSPEC);
        amrex::Array4<amrex::Real const> rhoY_o(state_o_ma[box_no], FIRSTSPEC);
        amrex::Real F = (rhoY_n(i, j, k, n) - rhoY_o(i, j, k, n)) * dtinv -
                        react_ma[box_no](i, j, k, n);
        if (limiter == 1) {
          // The chemistry starts from rhoY^n: keep rhoY^n + dt F >= 0, so
          // transport alone cannot drive the species below zero within the
          // step. The removed part of the drain is not conserved.
          F = amrex::max<amrex::Real>(
            F, -amrex::max<amrex::Real>(rhoY_o(i, j, k, n), 0.0) * dtinv);
        }
        extF_ma[box_no](i, j, k, n) = F;
      });
    amrex::ParallelFor(
      advData->Forcing[lev],
      [state_o_ma, state_n_ma, extF_ma,
       dtinv] AMREX_GPU_DEVICE(int box_no, int i, int j, int k) noexcept {
        amrex::Array4<amrex::Real> extF_rhoH(extF_ma[box_no], NUM_SPECIES);
        amrex::Array4<amrex::Real const> rhoH_n(state_n_ma[box_no], RHOH);
        amrex::Array4<amrex::Real const> rhoH_o(state_o_ma[box_no], RHOH);
        extF_rhoH(i, j, k) = (rhoH_n(i, j, k) - rhoH_o(i, j, k)) * dtinv;
      });
    amrex::Gpu::streamSynchronize();

    if (limiter == 2) {
      chemForcingRedistribute(lev, advData->Forcing[lev]);
    }
  }
}

// Conservative positivity limiter of the chemistry forcing
// (peleLM.chem_forcing_limiter = 2). Where rhoY^n + dt F would be negative,
// the missing species mass is taken from the same species in the face
// neighbours on the same level, in proportion to what they hold
// (a = max(rhoY^n + dt F, 0)). A donor asked by several cells is scaled back
// so that it stays non-negative. The species enthalpy at the donor temperature
// moves with the mass, so species mass and rhoH are both conserved. Covered
// cells and cells outside the level neither give nor receive; a deficit that
// the neighbours cannot cover is left as it is (not created) and reported.
//   q_i = d_i / sum_{j in N(i)} a_j            (deficient cells)
//   s_j = min(1, 1 / sum_{i in N(j)} q_i)      (donors)
//   received_i = q_i sum_{j in N(i)} a_j s_j ,  given_j = a_j s_j sum_{i in
//   N(j)} q_i
void
PeleLM::chemForcingRedistribute(const int lev, amrex::MultiFab& a_F)
{
  BL_PROFILE("PeleLMeX::chemForcingRedistribute()");
  auto* ldataOld_p = getLevelDataPtr(lev, AmrOldTime);
  const amrex::Real dt = m_dt;
  const amrex::Real dtinv = 1.0 / m_dt;
  const auto& period = geom[lev].periodicity();
  const bool masked = (lev != finest_level);
  auto const* leosparm = eos_parms.device_parm();

  // available (a) with one ghost cell, deficit (d)
  amrex::MultiFab avail(grids[lev], dmap[lev], NUM_SPECIES, 1);
  amrex::MultiFab defic(grids[lev], dmap[lev], NUM_SPECIES, 0);
  amrex::MultiFab qfac(grids[lev], dmap[lev], NUM_SPECIES, 1);
  amrex::MultiFab sfac(grids[lev], dmap[lev], NUM_SPECIES, 1);
  amrex::MultiFab enth(grids[lev], dmap[lev], NUM_SPECIES, 1);
  avail.setVal(0.0);
  qfac.setVal(0.0);
  sfac.setVal(0.0);
  enth.setVal(0.0);

  auto const& so_ma = ldataOld_p->state.const_arrays();
  auto const& f_ma = a_F.arrays();
  auto const& a_ma = avail.arrays();
  auto const& d_ma = defic.arrays();
  auto const& q_ma = qfac.arrays();
  auto const& s_ma = sfac.arrays();
  auto const& h_ma = enth.arrays();
  auto const& m_ma = masked ? m_coveredMask[lev]->const_arrays()
                            : amrex::MultiArray4<int const>{};

  amrex::ParallelFor(
    defic, [=] AMREX_GPU_DEVICE(int b, int i, int j, int k) noexcept {
      const bool active = !masked || m_ma[b](i, j, k) != 0;
      amrex::Array4<amrex::Real const> T(so_ma[b], TEMP);
      getHGivenT(i, j, k, T, h_ma[b], leosparm);
      for (int n = 0; n < NUM_SPECIES; ++n) {
        const amrex::Real end =
          so_ma[b](i, j, k, FIRSTSPEC + n) + dt * f_ma[b](i, j, k, n);
        a_ma[b](i, j, k, n) = active ? amrex::max<amrex::Real>(end, 0.0) : 0.0;
        d_ma[b](i, j, k, n) = active ? amrex::max<amrex::Real>(-end, 0.0) : 0.0;
      }
    });
  amrex::Gpu::streamSynchronize();
  avail.FillBoundary(period);
  enth.FillBoundary(period);

  // q_i = d_i / (sum of the neighbours' a)
  amrex::ParallelFor(
    defic, amrex::IntVect(0), NUM_SPECIES,
    [=] AMREX_GPU_DEVICE(int b, int i, int j, int k, int n) noexcept {
      const auto& a = a_ma[b];
      const amrex::Real S = AMREX_D_TERM(
        a(i - 1, j, k, n) + a(i + 1, j, k, n),
        +a(i, j - 1, k, n) + a(i, j + 1, k, n),
        +a(i, j, k - 1, n) + a(i, j, k + 1, n));
      const amrex::Real d = d_ma[b](i, j, k, n);
      // safe denominator: the select is vectorised, both sides are evaluated
      const amrex::Real Ssafe = (S > 0.0) ? S : 1.0;
      q_ma[b](i, j, k, n) = (d > 0.0 && S > 0.0) ? d / Ssafe : 0.0;
    });
  amrex::Gpu::streamSynchronize();
  qfac.FillBoundary(period);

  // s_j = min(1, 1 / sum of the neighbours' q) for donors
  amrex::ParallelFor(
    defic, amrex::IntVect(0), NUM_SPECIES,
    [=] AMREX_GPU_DEVICE(int b, int i, int j, int k, int n) noexcept {
      const auto& q = q_ma[b];
      const amrex::Real Q = AMREX_D_TERM(
        q(i - 1, j, k, n) + q(i + 1, j, k, n),
        +q(i, j - 1, k, n) + q(i, j + 1, k, n),
        +q(i, j, k - 1, n) + q(i, j, k + 1, n));
      const amrex::Real Qsafe = (Q > 0.0) ? Q : 1.0;
      s_ma[b](i, j, k, n) = (a_ma[b](i, j, k, n) > 0.0 && Q > 0.0)
                              ? amrex::min(1.0, 1.0 / Qsafe)
                              : 0.0;
    });
  amrex::Gpu::streamSynchronize();
  sfac.FillBoundary(period);

  // Move the mass and its enthalpy; collect the totals for the report
  const amrex::Real cellVol = AMREX_D_TERM(
    geom[lev].CellSize(0), *geom[lev].CellSize(1), *geom[lev].CellSize(2));
  auto r = amrex::ParReduce(
    amrex::TypeList<
      amrex::ReduceOpSum, amrex::ReduceOpSum, amrex::ReduceOpSum>{},
    amrex::TypeList<amrex::Real, amrex::Real, amrex::Real>{}, defic,
    amrex::IntVect(0),
    [=] AMREX_GPU_DEVICE(int b, int i, int j, int k) noexcept
      -> amrex::GpuTuple<amrex::Real, amrex::Real, amrex::Real> {
      const auto& a = a_ma[b];
      const auto& q = q_ma[b];
      const auto& sf = s_ma[b];
      const auto& h = h_ma[b];
      amrex::Real dsum = 0.0, moved = 0.0, net = 0.0;
      amrex::Real dH = 0.0;
      for (int n = 0; n < NUM_SPECIES; ++n) {
        // received: q_i sum_j a_j s_j, with the donors' enthalpy
        amrex::Real recv = 0.0, recvH = 0.0;
        if (q(i, j, k, n) > 0.0) {
          for (int dir = 0; dir < AMREX_SPACEDIM; ++dir) {
            for (int sgn = -1; sgn <= 1; sgn += 2) {
              const amrex::IntVect nb(AMREX_D_DECL(
                i + (dir == 0 ? sgn : 0), j + (dir == 1 ? sgn : 0),
                k + (dir == 2 ? sgn : 0)));
              const amrex::Real as = a(nb, n) * sf(nb, n);
              recv += as;
              recvH += as * h(nb, n);
            }
          }
          recv *= q(i, j, k, n);
          recvH *= q(i, j, k, n);
        }
        // given: a_j s_j sum_i q_i
        amrex::Real give = 0.0;
        if (sf(i, j, k, n) > 0.0) {
          const amrex::Real Q = AMREX_D_TERM(
            q(i - 1, j, k, n) + q(i + 1, j, k, n),
            +q(i, j - 1, k, n) + q(i, j + 1, k, n),
            +q(i, j, k - 1, n) + q(i, j, k + 1, n));
          give = a(i, j, k, n) * sf(i, j, k, n) * Q;
        }
        f_ma[b](i, j, k, n) += (recv - give) * dtinv;
        dH += recvH - give * h(i, j, k, n);
        dsum += d_ma[b](i, j, k, n);
        moved += recv;
        net += recv - give;
      }
      f_ma[b](i, j, k, NUM_SPECIES) += dH * dtinv;
      return {dsum, moved, net};
    });
  if (m_verbose > 1) {
    amrex::Real dsum = amrex::get<0>(r) * cellVol;
    amrex::Real moved = amrex::get<1>(r) * cellVol;
    amrex::Real net = amrex::get<2>(r) * cellVol;
    amrex::ParallelDescriptor::ReduceRealSum(dsum);
    amrex::ParallelDescriptor::ReduceRealSum(moved);
    amrex::ParallelDescriptor::ReduceRealSum(net);
    amrex::Print() << "   chem_forcing_limiter=2 on level " << lev
                   << ": deficit " << dsum << " kg, moved " << moved
                   << " kg, left negative " << dsum - moved
                   << " kg, net species mass change " << net << " kg\n";
  }
}

void
PeleLM::getHeatRelease(const int a_lev, amrex::MultiFab* a_HR)
{
  auto* ldataNew_p = getLevelDataPtr(a_lev, AmrNewTime);

  auto const* leosparm = eos_parms.device_parm();
  auto const& state_n_ma = ldataNew_p->state.const_arrays();

#ifdef USE_MANIFOLD_EOS

  auto const& HRR_ma = a_HR->arrays();
  auto table_idx = get_var_index(
    "HRR", &eos_parms.host_only_parm().manfunc_par->host_parm(), false);
  const int hrr_idx = table_idx;

  amrex::ParallelFor(
    *a_HR, [state_n_ma, leosparm, HRR_ma, hrr_idx] AMREX_GPU_DEVICE(
             int box_no, int i, int j, int k) noexcept {
      auto eos = pele::physics::PhysicsType::eos(leosparm);
      amrex::Real rho, rhoinv,
        mani_vars_prim[NUM_SPECIES]; // not the conserved (\rho.Y) but just Y
      amrex::Array4<amrex::Real const> mani_var_cons(
        state_n_ma[box_no], FIRSTSPEC);
      eos.RY2RRinvY(
        mani_var_cons.cellData(i, j, k), rho, rhoinv, mani_vars_prim);
      amrex::Real mani_hrr = 0.0; // Get the manifold hrr
      if (hrr_idx >= 0)
        eos.Y2GenericManifoldData(mani_vars_prim, &hrr_idx, &mani_hrr, 1);
      HRR_ma[box_no](i, j, k) = mani_hrr;
    });
#else
  amrex::MultiFab Enth(grids[a_lev], dmap[a_lev], NUM_SPECIES, 0);
  auto* ldataR_p = getLevelDataReactPtr(a_lev);
  auto const& react_ma = ldataR_p->I_R.const_arrays();
  auto const& enth_ma = Enth.arrays();
  auto const& HRR_ma = a_HR->arrays();
  amrex::ParallelFor(
    *a_HR, [state_n_ma, enth_ma, leosparm, HRR_ma, react_ma] AMREX_GPU_DEVICE(
             int box_no, int i, int j, int k) noexcept {
      amrex::Array4<amrex::Real const> T(state_n_ma[box_no], TEMP);
      getHGivenT(i, j, k, T, enth_ma[box_no], leosparm);
      HRR_ma[box_no](i, j, k) = 0.0;
      for (int n = 0; n < NUM_SPECIES; ++n) {
        HRR_ma[box_no](i, j, k) -=
          enth_ma[box_no](i, j, k, n) * react_ma[box_no](i, j, k, n);
      }
    });
#endif

  amrex::Gpu::streamSynchronize();
}

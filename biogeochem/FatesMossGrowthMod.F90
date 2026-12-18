module FatesMossGrowthMod

  ! ============================================================================
  ! Pure functions for moss leaf loss under prolonged carbon stress: the count
  ! of consecutive stress days a moss cohort carries, the daily leaf turnover
  ! rate that count implies, and the count a fused cohort inherits. Also the
  ! daily leaf turnover rate from self-shading when a moss mat's LAI is high.
  ! ============================================================================

  use FatesConstantsMod, only : r8 => fates_r8

  implicit none
  private

  public :: MossStressDays
  public :: MossStressTurnoverRate
  public :: MossFusedDcum
  public :: MossSelfShadingTurnoverRate

contains

  ! ============================================================================

  pure function MossStressDays(d_cum, npp) result(d_cum_new)
    !
    ! DESCRIPTION:
    ! Update a moss cohort's count of consecutive days with NPP at or below 0.
    !
    ! ARGUMENTS:
    real(r8), intent(in) :: d_cum      ! consecutive stress days before today [days]
    real(r8), intent(in) :: npp        ! today's NPP [kgC/plant/day]
    !
    ! RESULT:
    real(r8) :: d_cum_new              ! consecutive stress days including today [days]

    ! Any positive NPP ends the run. NPP of exactly zero counts as a stress day: moss
    ! under snow has NPP of exactly zero, and a long snow season is the stress the count
    ! exists to measure.
    d_cum_new = 0._r8
    if (npp <= 0._r8) then
       d_cum_new = d_cum + 1._r8
    end if

  end function MossStressDays

  ! ============================================================================

  pure function MossStressTurnoverRate(d_cum, d0, dm, df, k_l_max) result(rate)
    !
    ! DESCRIPTION:
    ! Daily fraction of leaf a moss cohort loses to carbon stress, given its
    ! count of consecutive stress days.
    !
    ! ARGUMENTS:
    real(r8), intent(in) :: d_cum      ! consecutive stress days [days]
    real(r8), intent(in) :: d0         ! stress days before any loss begins [days]
    real(r8), intent(in) :: dm         ! stress days at which the loss rate peaks [days]
    real(r8), intent(in) :: df         ! stress days after which the loss stops [days]
    real(r8), intent(in) :: k_l_max    ! peak loss rate [1/day]
    !
    ! RESULT:
    real(r8) :: rate                   ! leaf loss rate [1/day]

    ! Zero up to and including d0, rising linearly to k_l_max at dm, falling linearly
    ! back to zero at df, and zero from then on: the fall represents resistance acquired
    ! over a long stress run. Excluding both ends from the ramps means neither divides
    ! by zero when dm equals d0 or df equals dm.
    rate = 0._r8
    if (d_cum > d0 .and. d_cum < df) then
       if (d_cum <= dm) then
          rate = k_l_max * (d_cum - d0) / (dm - d0)
       else
          rate = k_l_max * (df - d_cum) / (df - dm)
       end if
    end if

  end function MossStressTurnoverRate

  ! ============================================================================

  pure function MossFusedDcum(d_cum1, leafc1, d_cum2, leafc2) result(d_cum)
    !
    ! DESCRIPTION:
    ! Consecutive stress days for a cohort formed by fusing two moss cohorts.
    !
    ! ARGUMENTS:
    real(r8), intent(in) :: d_cum1     ! surviving cohort's consecutive stress days [days]
    real(r8), intent(in) :: leafc1     ! surviving cohort's leaf carbon, n x per-plant leaf [kgC]
    real(r8), intent(in) :: d_cum2     ! absorbed cohort's consecutive stress days [days]
    real(r8), intent(in) :: leafc2     ! absorbed cohort's leaf carbon, n x per-plant leaf [kgC]
    !
    ! RESULT:
    real(r8) :: d_cum                  ! fused cohort's consecutive stress days [days]

    ! The parent holding more leaf carbon dominates the fused cohort, so its stress
    ! history is the one kept. A tie keeps the surviving cohort's count.
    if (leafc2 > leafc1) then
       d_cum = d_cum2
    else
       d_cum = d_cum1
    end if

  end function MossFusedDcum

  ! ============================================================================

  pure function MossSelfShadingTurnoverRate(lai, lai_lim, l_coef) result(rate)
    !
    ! DESCRIPTION:
    ! Daily fraction of leaf a moss cohort loses to self-shading when its LAI
    ! exceeds a limit (Druel et al. Eq. 4): exp(l_coef * (lai - lai_lim)) - 1
    ! above lai_lim, and 0 at or below it.
    !
    ! ARGUMENTS:
    real(r8), intent(in) :: lai        ! cohort's leaf area per crown area [m2 leaf/m2 crown]
    real(r8), intent(in) :: lai_lim    ! LAI above which self-shading loss begins [m2 leaf/m2 crown]
    real(r8), intent(in) :: l_coef     ! exponential coefficient of the loss [m2 crown/m2 leaf]
    !
    ! RESULT:
    real(r8) :: rate                   ! leaf loss rate [1/day]

    ! The threshold is an explicit branch rather than a floor on the formula, so the rate
    ! is exactly 0 at and below lai_lim whatever exp returns for a non-positive argument.
    rate = 0._r8
    if (lai > lai_lim) then
       rate = exp(l_coef * (lai - lai_lim)) - 1._r8
    end if

  end function MossSelfShadingTurnoverRate

end module FatesMossGrowthMod

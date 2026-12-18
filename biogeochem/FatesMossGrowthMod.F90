module FatesMossGrowthMod

  ! ============================================================================
  ! Pure functions for moss leaf loss under prolonged carbon stress: the count
  ! of consecutive stress days a moss cohort carries, the daily leaf turnover
  ! rate that count implies, and the count a fused cohort inherits.
  ! ============================================================================

  use FatesConstantsMod, only : r8 => fates_r8

  implicit none
  private

  public :: MossStressDays
  public :: MossStressTurnoverRate
  public :: MossFusedDcum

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

    ! Placeholder: not yet implemented
    d_cum_new = 0._r8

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

    ! Placeholder: not yet implemented
    rate = 0._r8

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

    ! Placeholder: not yet implemented
    d_cum = 0._r8

  end function MossFusedDcum

end module FatesMossGrowthMod

module MossOverlayFixtureMod
  !
  ! DESCRIPTION:
  !   Global initialization shared by every suite in moss_overlay_test. The suites are
  !   built into one executable, and ReadParameters, PRTDerivedParams and
  !   InitializeGlobals all allocate module arrays without checking whether they are
  !   already allocated, so a second call of any of them aborts the whole executable.
  !   Every suite in this directory therefore initializes globals only through
  !   InitMossOverlayGlobals, which does the work on its first call and nothing on later
  !   ones.
  !
  !   Parameters are read from parameter_files/fates_params_moss.json, whose path CMake
  !   passes in as FATES_MOSS_PARAM_FILE. Because the suites share prt_params and every
  !   other parameter structure, a suite must not rely on a value another suite may have
  !   overwritten: each suite's setUp writes every in-memory parameter override it
  !   depends on, after calling InitMossOverlayGlobals.
  !
  use FatesConstantsMod,           only : r8 => fates_r8
  use FatesFactoryMod,             only : InitializeGlobals
  use FatesUnitTestParamReaderMod, only : ReadParameters
  use PRTInitParamsFatesMod,       only : PRTDerivedParams
  use PRTParametersMod,            only : prt_params
  use EDParamsMod,                 only : ED_val_history_sizeclass_bin_edges
  use EDParamsMod,                 only : ED_val_history_ageclass_bin_edges
  use FatesInterfaceTypesMod,      only : numpft
  use FatesInterfaceTypesMod,      only : nlevsclass
  use FatesInterfaceTypesMod,      only : nlevage

  implicit none
  private

  public :: InitMossOverlayGlobals

  ! Set once the work in InitMossOverlayGlobals has been done
  logical, save :: initialized = .false.

  ! Time step InitializeGlobals defines its running means with [s]. Nothing in these
  ! suites reads the running means; the value only has to be valid.
  real(r8), parameter :: step_size = 1800.0_r8

contains

  subroutine InitMossOverlayGlobals()
    !
    ! Reads the moss parameter file and initializes the FATES globals the factories,
    ! PARTEH and the parameter checks need, the first time it is called in this
    ! executable; does nothing after.
    !
    if (initialized) return

    call ReadParameters(FATES_MOSS_PARAM_FILE)

    ! Derived PARTEH parameters (the organ lookup), which the model computes right after
    ! reading parameters and before checking them
    call PRTDerivedParams()

    ! Dimensions the host-model interface sets from the parameter file: the PFT count and
    ! the history size- and age-class counts that size the site arrays
    numpft = size(prt_params%wood_density, dim=1)
    nlevsclass = size(ED_val_history_sizeclass_bin_edges, dim=1)
    nlevage = size(ED_val_history_ageclass_bin_edges, dim=1)

    call InitializeGlobals(step_size)
    initialized = .true.

  end subroutine InitMossOverlayGlobals

end module MossOverlayFixtureMod

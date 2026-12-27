module mini_haze_i_dlsode_mom_mod
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  implicit none

  ! Fortran 2008 intrinsic precisions - recommended if possible
  !integer, parameter :: sp = REAL32
  integer, parameter :: dp = REAL64
  !integer, parameter :: qp = REAL128

  !! Constants
  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  real(dp), parameter :: kb = 1.380649e-16_dp
  real(dp), parameter :: R_gas = 8.31446261815324e7_dp
  real(dp), parameter :: amu = 1.66053906892e-24_dp
  real(dp), parameter :: third = 1.0_dp/3.0_dp

  !! Global variables
  real(dp) :: T, mu, rho, p, grav

  !! Variables needed to be sent in from outside
  real(dp) :: Prod_in ! Production rate of precursor molecules [g g-1 s-1]
  real(dp) :: r_mon ! Haze monomer radius [cm]
  real(dp) :: rho_d ! bulk density of haze [g cm-3]
  real(dp) :: p_deep ! Deep removal pressure level [Pa]
  real(dp) :: tau_loss ! Deep removal timescale [s]
  real(dp) :: tau_decay, tau_act, tau_form ! Precursor timescales [s]

  real(dp) :: V_mon ! Haze monomer volume [cm3]
  real(dp) :: m_mon ! Haze monomer mass [g]

  real(dp) :: mfp, eta, nu, cT
  real(dp), dimension(4) :: y_0   ! Tracers at the start of the time step
  !$omp threadprivate(T, mu, rho, p, grav, Prod_in, r_mon, rho_d, p_deep, tau_loss, tau_decay, tau_act, tau_form, V_mon, m_mon, mfp, eta, nu, cT, y_0)

  !! Diameter, LJ potential and molecular weight for background gases
  real(dp), parameter :: d_OH = 3.06e-8_dp, LJ_OH = 100.0_dp * kb, molg_OH = 17.00734_dp  ! estimate
  real(dp), parameter :: d_H2 = 2.827e-8_dp, LJ_H2 = 59.7_dp * kb, molg_H2 = 2.01588_dp
  real(dp), parameter :: d_H2O = 2.641e-8_dp, LJ_H2O = 809.1_dp * kb, molg_H2O = 18.01528_dp
  real(dp), parameter :: d_H = 2.5e-8_dp, LJ_H = 30.0_dp * kb, molg_H = 1.00794_dp
  real(dp), parameter :: d_CO = 3.690e-8_dp, LJ_CO = 91.7_dp * kb, molg_CO = 28.0101_dp
  real(dp), parameter :: d_CO2 = 3.941e-8_dp, LJ_CO2 = 195.2_dp * kb, molg_CO2 = 44.0095_dp
  real(dp), parameter :: d_O = 2.66e-8_dp, LJ_O = 70.0_dp * kb, molg_O = 15.99940_dp
  real(dp), parameter :: d_CH4 = 3.758e-8_dp, LJ_CH4 = 148.6_dp * kb, molg_CH4 = 16.0425_dp
  real(dp), parameter :: d_C2H2 = 4.033e-8_dp, LJ_C2H2 = 231.8_dp * kb, molg_C2H2 = 26.0373_dp
  real(dp), parameter :: d_NH3 = 2.900e-8_dp, LJ_NH3 = 558.3_dp * kb, molg_NH3 = 17.03052_dp
  real(dp), parameter :: d_N2 = 3.798e-8_dp, LJ_N2 = 71.4_dp * kb, molg_N2 = 28.0134_dp
  real(dp), parameter :: d_HCN = 3.630e-8_dp, LJ_HCN = 569.1_dp * kb, molg_HCN = 27.0253_dp
  real(dp), parameter :: d_He = 2.511e-8_dp, LJ_He = 10.22_dp * kb, molg_He = 4.002602_dp

  !! Kn limits for the collision efficiency interpolation
  real(dp), parameter :: coal_Kn_lo = 0.5_dp, coal_Kn_hi = 2.0_dp
  !! Floor for tracers
  real(dp), parameter :: tracer_floor = 1.0e-30_dp
  !! Floor and absolute tolerance for q(1) [g-1]
  real(dp), parameter, public :: q0_floor = 1.0e-7_dp
  real(dp), parameter :: atol_q0 = 1.0e-7_dp

  !! .True. = exact solution for q(2:4), DLSODE for q(1), .False. = DLSODE for all tracers
  logical, public :: exact_sol = .True.

  !! DLSODE message flag, shared between threads
  logical :: dlsode_msg_set = .False.

  public :: mini_haze_i_dlsode_mom, RHS_mom, jac_dum
  private :: calc_coal, calc_coag, exact_mass, exp_int, eta_construct, coal_eff, smootherstep, slip_A

  contains

  subroutine mini_haze_i_dlsode_mom(n_eq, T_in, P_in, mu_in, grav_in, bg_VMR_in, t_end, sp_bg, q, ierr)
    implicit none

    ! Input variables
    integer, intent(in) :: n_eq
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), intent(in) :: T_in, P_in, mu_in, grav_in, t_end
    real(dp), dimension(:), intent(in) :: bg_VMR_in

    ! Input/Output tracer values
    real(dp), dimension(n_eq), intent(inout) :: q
    integer, intent(out), optional :: ierr

    integer :: ncall, nfail, solver_status
    integer, parameter :: max_restart = 3

    ! Time controls
    real(dp) :: t_now

    ! DLSODE variables
    real(dp), allocatable, dimension(:) :: y
    real(dp), allocatable, dimension(:) :: rwork
    integer, allocatable, dimension(:) :: iwork
    integer :: itol, itask, istate, iopt, mf
    integer :: rworkdim, iworkdim
    integer :: n_ode
    real(dp) :: rtol
    real(dp), allocatable, dimension(:) :: atol

    !! Work variables
    integer :: n_bg

    !! Alter input values to mini-haze units
    !! (note, some are obvious but not changed in case specific models need different conversion factors)

    !! Change temperature and pressure to cgs
    T = T_in             ! Convert temperature to K
    p = P_in * 10.0_dp   ! Convert pascal to dyne cm-2

    !! Background gas array
    n_bg = size(bg_VMR_in)

    !! Change mu_in to mu
    mu = mu_in ! Convert mean molecular weight to mu [g mol-1]

    !! Change gravity to cgs [cm s-2]
    grav = grav_in * 100.0_dp

    !! Mass density of layer
    rho = (p*mu*amu)/(kb * T) ! Mass density [g cm-3]

    !! Thermal velocity
    cT = sqrt((2.0_dp * kb * T) / (mu * amu))

    !! Dynamic viscosity of the layer
    call eta_construct(n_bg, sp_bg, bg_VMR_in, T, eta)

    !! Mixture kinematic viscosity
    nu = eta/rho

    !! Calculate mean free path for this layer
    mfp = (2.0_dp*eta/rho) * sqrt((pi * mu)/(8.0_dp*R_gas*T))

    !! Haze monomer volume
    V_mon = 4.0_dp/3.0_dp * pi * r_mon**3

    !! Haze monomer mass
    m_mon = rho_d * V_mon

    ! -----------------------------------------
    ! ***  parameters for the DLSODE solver  ***
    ! -----------------------------------------

    itask = 1
    istate = 1
    iopt = 1

    !! Number of integrated tracers and relative tolerance
    if (exact_sol) then
      n_ode = 1
      rtol = 1.0e-5_dp
    else
      n_ode = 4
      rtol = 1.0e-3_dp
    end if

    ! Problem is stiff (usual)
    ! mf = 21 - full jacobian matrix with jacobian save
    ! mf = 22 - internal calculated jacobian
    mf = 22
    rworkdim = 22 + 9*n_ode + n_ode**2
    iworkdim = 20 + n_ode
    allocate(rwork(rworkdim), iwork(iworkdim), atol(n_ode))

    itol = 2
    atol(:) = 1.0e-30_dp       ! Absolute tolerance for each tracer
    atol(1) = atol_q0

    rwork(:) = 0.0_dp
    iwork(:) = 0

    rwork(1) = 0.0_dp               ! Critical T value (don't integrate past time here)
    rwork(5) = 0.0_dp              ! Initial starting timestep (start low, will adapt in DLSODE)
    rwork(6) = 0.0_dp       ! Maximum timestep

    iwork(5) = 0               ! Max order required
    iwork(6) = 1000000               ! Max number of internal steps
    iwork(7) = 1                ! Number of error messages

    allocate(y(n_ode))

    !! Tracers at the start of the time step
    y_0(:) = max(q(1:4),tracer_floor)

    !! Give tracer values to y
    y(1) = max(q(1),q0_floor)
    if (.not. exact_sol) y(2:4) = y_0(2:4)

    t_now = 0.0_dp

    ! Set the printing flag
    ! 0 = no printing, 1 = printing
    !$omp critical (mini_haze_xsetf)
    if (.not. dlsode_msg_set) then
      call xsetf(0)
      dlsode_msg_set = .True.
    end if
    !$omp end critical (mini_haze_xsetf)

    ncall = 0
    nfail = 0
    solver_status = 0

    !! Integrate to t_end, restarting from the last good state if DLSODE fails
    do while ((t_now < t_end) .and. (ncall < 100))

      call DLSODE (RHS_mom, n_ode, y, t_now, t_end, itol, rtol, atol, itask, &
        & istate, iopt, rwork, rworkdim, iwork, iworkdim, jac_dum, mf)

      ncall = ncall + 1

      if (istate == -1) then
        istate = 2
      else if (istate < 0) then
        solver_status = istate
        nfail = nfail + 1
        if ((istate == -3) .or. (nfail > max_restart)) exit
        istate = 1
      end if

    end do

    if (t_now >= t_end) then
      solver_status = 0
    else
      if (solver_status == 0) solver_status = -999
      print*, 'dlsode: incomplete integration (status, p [Pa], t, t_end): ', solver_status, P_in, t_now, t_end
    end if

    !! Haze mass and precursors at the end of the time step
    if (exact_sol) then
      call exact_mass(t_end, q(2), q(3), q(4))
    else
      q(2:4) = y(2:4)
    end if

    !! Limit tracer values
    q(:) = max(q(:),tracer_floor)
    q(1) = max(y(1),q0_floor)
    if (present(ierr)) ierr = solver_status

    deallocate(y, rwork, iwork, atol)

  end subroutine mini_haze_i_dlsode_mom

  !! Exact solution for the haze mass and precursors at time t [s]
  subroutine exact_mass(t, q_h, q_p, q_a)
    implicit none

    real(dp), intent(in) :: t
    real(dp), intent(out) :: q_h, q_p, q_a   ! Haze, precursor, activated precursor [g g-1]

    real(dp) :: k_p, k_a, k_l, q_eq, dq, e_l, I_p

    !! Loss rates [s-1]
    k_p = 1.0_dp/tau_act + 1.0_dp/tau_decay
    k_a = 1.0_dp/tau_form + 1.0_dp/tau_decay
    k_l = 0.0_dp
    if (p > p_deep * 10.0_dp) k_l = 1.0_dp/tau_loss
    !! Ensure no div 0
    if (abs(k_a - k_l) < 1.0e-6_dp*k_a) k_l = k_a*(1.0_dp - 1.0e-6_dp)

    !! Precursor
    q_eq = Prod_in/k_p
    dq = y_0(3) - q_eq
    q_p = q_eq + dq*exp(-k_p*t)

    !! Activated precursor
    q_a = y_0(4)*exp(-k_a*t) + (q_eq*exp_int(0.0_dp,k_a,t) + dq*exp_int(k_p,k_a,t))/tau_act

    !! Haze mass
    e_l = exp(-k_l*t)
    I_p = q_eq*exp_int(0.0_dp,k_l,t) + dq*exp_int(k_p,k_l,t)
    q_h = y_0(2)*e_l + (I_p/tau_act - q_a + y_0(4)*e_l)/((k_a - k_l)*tau_form)

  end subroutine exact_mass

  pure real(dp) function exp_int(a, b, t) result(E)
    !! Integral of exp(-a*s)*exp(-b*(t - s)) from s = 0 to t
    implicit none
    real(dp), intent(in) :: a, b, t
    real(dp) :: x

    x = abs(a - b)*t
    if (x < 1.0e-5_dp) then
      !! Small x limit
      E = t*exp(-min(a,b)*t)*(1.0_dp - 0.5_dp*x)
    else
      E = t*exp(-min(a,b)*t)*(1.0_dp - exp(-x))/x
    end if

  end function exp_int

  subroutine RHS_mom(n_eq, time, y, f)
    implicit none

    integer, intent(in) :: n_eq
    real(dp), intent(inout) :: time
    real(dp), dimension(n_eq), intent(in) :: y
    real(dp), dimension(n_eq), intent(out) :: f

    real(dp) :: N_h, rho_h
    real(dp) :: f_coal, f_coag, f_loss
    real(dp) :: q_h, q_p, q_a
    real(dp) :: m_h, r_h, Kn, beta, vf

    !! In this routine, you calculate the instantaneous new fluxes (f) for each integrated tracer

    !! Haze mass and precursors at this time
    if (exact_sol) then
      call exact_mass(time, q_h, q_p, q_a)
    else
      q_h = max(y(2),tracer_floor)
      q_p = max(y(3),tracer_floor)
      q_a = max(y(4),tracer_floor)
    end if

    !! Convert y to real physical numbers to calculate f
    N_h = max(y(1),q0_floor)*rho ! Convert to real number density
    rho_h = max(q_h,tracer_floor)*rho   ! Convert to real mass density

    !! Mean mass of particle
    m_h = max(rho_h/N_h, m_mon)

    !! Mass weighted mean radius of particle
    r_h = max(((3.0_dp*m_h)/(4.0_dp*pi*rho_d))**(third), r_mon)

    !! Knudsen number
    Kn = mfp/r_h
    !! Cunningham slip factor (Jung et al. 2012)
    beta = 1.0_dp + Kn*slip_A(Kn)

    !! Settling velocity with Reynolds number correction
    vf = (2.0_dp * beta * grav * r_h**2 * (rho_d - rho))/(9.0_dp * eta) &
     & * (1.0_dp &
     & + ((0.45_dp*grav*r_h**3*rho*max(rho_d - rho, 0.0_dp))/(54.0_dp*eta**2))**(0.4_dp))**(-1.25_dp)
    vf = max(vf, 1.0e-30_dp)

    !! Calculate the coagulation rate
    call calc_coag(m_h, r_h, beta, f_coag)

    !! Calculate the coalescence rate
    call calc_coal(r_h, Kn, vf, f_coal)

    !! Thermal decomposition at p > p_deep [Pa]
    f_loss = 0.0_dp
    if (p > p_deep * 10.0_dp) f_loss = N_h/tau_loss

    !! Calculate final net flux rate, production is from the activated precursor
    f(1) = (q_a/tau_form)*(rho/m_mon) + (f_coal + f_coag)*N_h**2 - f_loss

    !! Haze mass and precursors
    if (.not. exact_sol) then
      f(2) = (q_a/tau_form)*rho
      if (p > p_deep * 10.0_dp) f(2) = f(2) - rho_h/tau_loss
      f(3) = Prod_in - q_p/tau_act - q_p/tau_decay
      f(4) = q_p/tau_act - q_a/tau_form - q_a/tau_decay
      f(2) = f(2)/rho
    end if

    !! Convert f to ratio
    f(1) = f(1)/rho

  end subroutine RHS_mom

  !! Particle-particle Brownian coagulation
  subroutine calc_coag(m_h, r_h, beta, f_coag)
    implicit none

    real(dp), intent(in) :: m_h, r_h, beta

    real(dp), intent(out) :: f_coag

    real(dp) :: phi, D_r, V_r, Knd

    !! Particle diffusion rate
    D_r = (kb*T*beta)/(6.0_dp*pi*eta*r_h)

    !! Thermal velocity limit rate
    V_r = sqrt((8.0_dp*kb*T)/(pi*m_h))

    !! Moran (2022) method using diffusive Knudsen number
    Knd = (8.0_dp*D_r)/(pi*V_r*r_h)
    phi = 1.0_dp/sqrt(1.0_dp + pi**2/8.0_dp * Knd**2)
    f_coag = (-4.0_dp*kb*T*beta)/(3.0_dp*eta) * phi

  end subroutine calc_coag

  !! Particle-particle gravitational coalescence
  subroutine calc_coal(r_h, Kn, vf, f_coal)
    implicit none

    real(dp), intent(in) :: r_h, Kn, vf

    real(dp), intent(out) :: f_coal

    real(dp) :: d_vf,  Stk, Re, E
    real(dp), parameter :: eps = 0.5_dp

    !! Estimate differential velocity
    d_vf = eps * vf

    !! Calculate E
    Stk = (vf * d_vf)/(grav * r_h)
    Re = 2.0_dp*r_h*vf*rho/eta
    E = coal_eff(Kn, Stk, Re)

    !! Coalescence flux (zeroth moment) [cm3 s-1]
    f_coal = -2.0_dp*pi*r_h**2*d_vf*E

  end subroutine calc_coal

  !! Gravitational collision efficiency (Vallee et al. 2018)
  pure elemental real(dp) function coal_eff(Kn, Stk, Re) result(E)
    !! Re = Reynolds number of the collector (diameter)
    implicit none
    real(dp), intent(in) :: Kn, Stk, Re
    real(dp) :: w, lRe, Stk_c

    !! Critical Stokes number (Slinn 1983)
    lRe = log(1.0_dp + 0.5_dp*Re)
    Stk_c = (1.2_dp + lRe/12.0_dp)/(1.0_dp + lRe)

    w = smootherstep(log(Kn/coal_Kn_lo)/log(coal_Kn_hi/coal_Kn_lo))
    E = w + (1.0_dp - w)*max(0.0_dp, (Stk - Stk_c)/(Stk + 2.0_dp*Stk_c))

  end function coal_eff

  pure elemental real(dp) function smootherstep(x) result(w)
    !! Smooth step from 0 to 1
    implicit none
    real(dp), intent(in) :: x
    real(dp) :: t
    t = min(1.0_dp, max(0.0_dp, x))
    w = t**3 * (10.0_dp - 15.0_dp*t + 6.0_dp*t**2)
  end function smootherstep

  !! Cunningham slip coefficient (Jung et al. 2012), beta = 1 + A*Kn
  elemental real(dp) function slip_A(Kn)
    implicit none
    real(dp), intent(in) :: Kn
    slip_A = 1.165_dp + 0.480_dp*exp(-1.001_dp/max(Kn, 1.0e-30_dp))
  end function slip_A

  !! Dummy jacobian subroutine required for dlsode
  subroutine jac_dum (NEQ, X, Y, ML, MU, PD, NROWPD)
    integer, intent(in) :: NEQ, ML, MU, NROWPD
    real(dp), intent(in) :: X
    real(dp), dimension(NEQ), intent(in) :: Y
    real(dp), dimension(NROWPD, NEQ), intent(inout) :: PD
  end subroutine jac_dum

  !! Dynamic viscosity of the background gas
  subroutine eta_construct(n_bg, sp_bg, VMR_bg, T, eta_out)
    implicit none

    integer, intent(in) :: n_bg
    character(len=20), dimension(:), intent(in) :: sp_bg
    real(dp), dimension(n_bg), intent(in) :: VMR_bg
    real(dp), intent(in) :: T

    real(dp), intent(out) :: eta_out

    integer :: i, j
    real(dp) :: bot, Eij, part
    real(dp), dimension(n_bg) :: y
    real(dp), allocatable, dimension(:) :: d_g, LJ_g, molg_g, eta_g

    allocate(d_g(n_bg), LJ_g(n_bg), molg_g(n_bg), eta_g(n_bg))

    do i = 1, n_bg
      select case(trim(sp_bg(i)))

      case('OH')
        d_g(i) = d_OH
        LJ_g(i) = LJ_OH
        molg_g(i) = molg_OH
      case('H2')
        d_g(i) = d_H2
        LJ_g(i) = LJ_H2
        molg_g(i) = molg_H2
      case('H2O')
        d_g(i) = d_H2O
        LJ_g(i) = LJ_H2O
        molg_g(i) = molg_H2O
      case('H')
        d_g(i) = d_H
        LJ_g(i) = LJ_H
        molg_g(i) = molg_H
      case('CO')
        d_g(i) = d_CO
        LJ_g(i) = LJ_CO
        molg_g(i) = molg_CO
      case('CO2')
        d_g(i) = d_CO2
        LJ_g(i) = LJ_CO2
        molg_g(i) = molg_CO2
      case('O')
        d_g(i) = d_O
        LJ_g(i) = LJ_O
        molg_g(i) = molg_O
      case('CH4')
        d_g(i) = d_CH4
        LJ_g(i) = LJ_CH4
        molg_g(i) = molg_CH4
      case('C2H2')
        d_g(i) = d_C2H2
        LJ_g(i) = LJ_C2H2
        molg_g(i) = molg_C2H2
      case('NH3')
        d_g(i) = d_NH3
        LJ_g(i) = LJ_NH3
        molg_g(i) = molg_NH3
      case('N2')
        d_g(i) = d_N2
        LJ_g(i) = LJ_N2
        molg_g(i) = molg_N2
      case('HCN')
        d_g(i) = d_HCN
        LJ_g(i) = LJ_HCN
        molg_g(i) = molg_HCN
      case('He')
        d_g(i) = d_He
        LJ_g(i) = LJ_He
        molg_g(i) = molg_He
      case default
        print*, 'Background gas species data not found: ', trim(sp_bg(i)), 'STOP'
        stop
      end select

    end do

    !! Davidson (1993) mixing rule

    !! First calculate each species eta
    do i = 1, n_bg
      eta_g(i) = (5.0_dp/16.0_dp) * (sqrt(pi*(molg_g(i)*amu)*kb*T)/(pi*d_g(i)**2)) &
        & * ((((kb*T)/LJ_g(i))**(0.16_dp))/1.22_dp)
    end do

    !! Calculate y values
    bot = 0.0_dp
    do i = 1, n_bg
      bot = bot + VMR_bg(i) * sqrt(molg_g(i))
    end do
    y(:) = (VMR_bg(:) * sqrt(molg_g(:)))/bot

    !! Calculate fluidity following Davidson equation
    eta_out = 0.0_dp
    do i = 1, n_bg
      do j = 1, n_bg
        Eij = ((2.0_dp*sqrt(molg_g(i)*molg_g(j)))/(molg_g(i) + molg_g(j)))**0.375_dp
        part = (y(i)*y(j))/(sqrt(eta_g(i)*eta_g(j))) * Eij
        eta_out = eta_out + part
      end do
    end do

    !! Viscosity is inverse fluidity
    eta_out = 1.0_dp/eta_out

    deallocate(d_g, LJ_g, molg_g, eta_g)

  end subroutine eta_construct

end module mini_haze_i_dlsode_mom_mod

program mini_haze_main
  use, intrinsic :: iso_fortran_env ! Requires fortran 2008
  use mini_haze_i_dlsode_mom_mod, only : mini_haze_i_dlsode_mom,  &
    & Prod_in, r_mon, rho_d, p_deep, tau_loss, tau_act, tau_decay, tau_form
  use mini_haze_vf_mod, only : mini_haze_vf
  use mini_haze_opac_mie_mod, only : opac_mie
  use vert_diff_imp_mod, only : vert_diff_imp
  use vert_adv_csl_mass_mod, only : vert_adv_csl_mass
  use cli_progress, only : progress_begin, progress_update
  implicit none

  integer, parameter :: dp = REAL64

  real(dp), parameter :: pi = 4.0_dp * atan(1.0_dp)
  real(dp), parameter :: kb = 1.380649e-16_dp
  real(dp), parameter :: amu = 1.66053906892e-24_dp

  integer :: example
  integer :: n_eq, n_it, n, i, nlay, nlev, u, u_opac, ierr, nfail
  real(dp) :: t_step, time, grav, p_top, p_bot
  real(dp) :: F0, mu_z, sig, m0, del
  real(dp), allocatable, dimension(:) :: Tl, pl, pe, mu, Kzz, nd_atm, rho, Prod
  real(dp), allocatable, dimension(:) :: m_h, r_h, r_h_old, q0
  real(dp), allocatable, dimension(:,:) :: q, vf, VMR

  character(len=20) :: sp(1)
  character(len=20) :: sp_bg(3)

  integer :: n_wl
  real(dp), allocatable, dimension(:) :: wl_e, wl
  real(dp), allocatable, dimension(:,:) :: k_ext, ssa, g

  !! Test case: 1 = single layer in time, 2 = 1D column with settling and diffusion
  example = 1

  !! Timestep [s] and number of time steps
  t_step = 100.0_dp
  n_it = 100000

  !! Tracers
  !! q(1) = haze number density / gas number density
  !! q(2) = haze mass mixing ratio [g g-1]
  !! q(3) = precursor mass mixing ratio [g g-1]
  !! q(4) = activated precursor mass mixing ratio [g g-1]
  n_eq = 4

  !! Species of haze (for opacity calculation)
  sp(1) = 'Tholin'

  !! Haze parameters for the integration module
  r_mon = 1e-7_dp ! [cm]
  rho_d = 1.0_dp ! [g cm-3]
  p_deep = 1e5_dp ! [Pa]
  tau_loss = 1e3_dp ! [s]
  tau_act = 100.0_dp ! [s]
  tau_decay = 1.0_dp ! [s]
  tau_form = 100.0_dp ! [s]

  !! Mock production rate using Steinrueck et al. (2023)
  mu_z = 1.0_dp
  F0 = 1.0e-9_dp
  sig = 0.25_dp*log(10.0_dp)
  m0 = 2.0e-6_dp * 1e5_dp

  !! Gravity [m s-2]
  grav = 10.0_dp

  select case(example)
  case(1)
    nlay = 1
  case(2)
    nlay = 128
  case default
    print*, 'Invalid test case example: ', example
    stop
  end select
  nlev = nlay + 1

  allocate(Tl(nlay), pl(nlay), pe(nlev), mu(nlay), Kzz(nlay), nd_atm(nlay), rho(nlay), Prod(nlay))
  allocate(m_h(nlay), r_h(nlay), r_h_old(nlay), q0(n_eq), q(nlay,n_eq), vf(nlay,2), VMR(nlay,3))

  !! Pressure grid [Pa]
  if (example == 1) then
    pl(1) = 2e-1_dp
    pe(:) = pl(1)
  else
    p_top = log10(1e-8_dp * 1e5_dp)
    p_bot = log10(100.0_dp * 1e5_dp)
    do i = 1, nlev
      pe(i) = 10.0_dp**((p_bot-p_top) * real(i-1,dp) / real(nlev-1,dp) + p_top)
    end do
    do i = 1, nlay
      pl(i) = (pe(i+1) - pe(i)) / log(pe(i+1)/pe(i))
    end do
  end if

  !! Mock atmosphere conditions - isothermal
  Tl(:) = 950.0_dp ! Temperature [K]
  mu(:) = 2.33_dp ! Mean molecular weight [g mol-1]
  Kzz(:) = 1e8_dp ! Eddy diffusion coefficient [cm2 s-1]

  rho(:) = (pl(:)*10.0_dp*mu(:)*amu)/(kb * Tl(:)) ! Mass density [g cm-3]
  nd_atm(:) = (pl(:)*10.0_dp)/(kb*Tl(:)) ! Number density [cm-3]

  !! Constant H2, He and H background VMR, approximately solar
  sp_bg = (/'H2','He','H '/)
  VMR(:,1) = 0.85_dp
  VMR(:,2) = 0.15_dp
  VMR(:,3) = 1e-6_dp

  !! Production rate of precursors [g g-1 s-1]
  Prod(:) = F0 * grav * mu_z * (1.0_dp/(sqrt(2.0_dp*pi) * pl(:) * sig)) &
    & * exp(-(log(pl(:)/m0)**2)/(2.0_dp*sig**2))

  !! Wavelength grid for the opacity [um]
  n_wl = 11
  allocate(wl_e(n_wl+1), wl(n_wl), k_ext(nlay,n_wl), ssa(nlay,n_wl), g(nlay,n_wl))
  wl_e = (/0.260_dp, 0.420_dp, 0.610_dp, 0.850_dp, 1.320_dp, 2.020_dp,2.500_dp,3.500_dp,4.400_dp,8.70_dp,20.00_dp,324.68_dp /)
  wl(:) = (wl_e(2:n_wl+1) +  wl_e(1:n_wl))/ 2.0_dp

  !! Initial and lower boundary conditions
  q(:,:) = 1.0e-30_dp
  q0(:) = 1.0e-30_dp
  q0(1) = 1.0e-30_dp*nd_atm(nlay)/rho(nlay)   ! q(1) lower boundary, N/rho [g-1]

  time = 0.0_dp
  nfail = 0
  r_h_old(:) = r_mon * 1e4_dp

  call progress_begin()

  select case(example)

  case(1)

    open(newunit=u,file='mom_test.txt',status='replace',action='write')
    open(newunit=u_opac,file='mom_opac_test.txt',status='replace',action='write')

    write(u,*) q(1,:)
    write(u_opac,'(a)') '# columns: k_ext(1:n_wl), ssa(1:n_wl), g(1:n_wl)'

    Prod_in = Prod(1)

    do n = 1, n_it

      !! Microphysics over one time step
      call mini_haze_i_dlsode_mom(n_eq, Tl(1), pl(1), mu(1), grav, VMR(1,:), t_step, sp_bg, q(1,:), ierr)
      if (ierr /= 0) nfail = nfail + 1

      !! Settling velocity [cm s-1]
      call mini_haze_vf(Tl(1), pl(1), grav, mu(1), VMR(1,:), rho_d, sp_bg, q(1,1), q(1,2), vf(1,1))

      !! Opacity on the wavelength grid
      call opac_mie(1, sp, Tl(1), mu(1), pl(1), q(1,1), q(1,2), rho_d, n_wl, wl, k_ext(1,:), ssa(1,:), g(1,:))

      call mean_size()
      del = maxval(abs(r_h_old(:) - r_h(:))/r_h_old(:))/t_step
      r_h_old(:) = r_h(:)

      time = time + t_step
      call progress_update(n, n_it, time, del, width=100)

      write(u,*) q(1,:)
      write(u_opac,*) k_ext(1,:), ssa(1,:), g(1,:)

    end do

    close(u)
    close(u_opac)

  case(2)

    do n = 1, n_it

      !! Half step of settling and diffusion
      call settle(t_step/2.0_dp)
      q(:,1) = q(:,1)*nd_atm(:)/rho(:)   ! N/rho [g-1]
      call vert_diff_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, Kzz, n_eq, q, q0)
      q(:,1) = max(q(:,1)*rho(:)/nd_atm(:), 1.0e-30_dp)

      !! The haze parameters are threadprivate, so copy them to each thread
      !$omp parallel do default(shared), private(i, ierr), schedule(dynamic), reduction(+:nfail), &
      !$omp& copyin(r_mon, rho_d, p_deep, tau_loss, tau_act, tau_decay, tau_form)
      do i = 1, nlay
        Prod_in = Prod(i)
        call mini_haze_i_dlsode_mom(n_eq, Tl(i), pl(i), mu(i), grav, VMR(i,:), t_step, sp_bg, q(i,:), ierr)
        if (ierr /= 0) nfail = nfail + 1
      end do
      !$omp end parallel do

      !! Half step of diffusion and settling
      q(:,1) = q(:,1)*nd_atm(:)/rho(:)   ! N/rho [g-1]
      call vert_diff_imp(nlay, nlev, t_step/2.0_dp, mu, grav, Tl, pl, pe, Kzz, n_eq, q, q0)
      q(:,1) = max(q(:,1)*rho(:)/nd_atm(:), 1.0e-30_dp)
      call settle(t_step/2.0_dp)

      q(:,:) = max(q(:,:), 1.0e-30_dp)

      call mean_size()
      del = maxval(abs(r_h_old(:) - r_h(:))/r_h_old(:))/t_step
      r_h_old(:) = r_h(:)

      time = time + t_step
      call progress_update(n, n_it, time, del, width=100)

    end do

    !! Opacity of the final state
    do i = 1, nlay
      call opac_mie(1, sp, Tl(i), mu(i), pl(i), q(i,1), q(i,2), rho_d, n_wl, wl, k_ext(i,:), ssa(i,:), g(i,:))
    end do

    open(newunit=u,file='mom_column.txt',status='replace',action='write')
    open(newunit=u_opac,file='mom_column_opac.txt',status='replace',action='write')
    write(u,'(a)') '# columns: time [s], T [K], p [Pa], mu [g mol-1], q(1:4), N_h [cm-3], r_h [um], v_f [cm s-1]'
    write(u_opac,*) wl(:)
    do i = 1, nlay
      write(u,*) time, Tl(i), pl(i), mu(i), q(i,:), q(i,1)*nd_atm(i), r_h(i), vf(i,1)
      write(u_opac,*) pl(i), k_ext(i,:), ssa(i,:), g(i,:)
    end do
    close(u)
    close(u_opac)

  end select

  print*, ''
  print*, 'Incomplete integrations: ', nfail

contains

  !! Settling of the two moments, the precursors are gas
  subroutine settle(dt)
    implicit none

    real(dp), intent(in) :: dt

    integer :: j

    !$omp parallel do default(shared), private(j), schedule(dynamic), copyin(rho_d)
    do j = 1, nlay
      call mini_haze_vf(Tl(j), pl(j), grav, mu(j), VMR(j,:), rho_d, sp_bg, q(j,1), q(j,2), vf(j,1))
      vf(j,2) = vf(j,1)
    end do
    !$omp end parallel do

    q(:,1) = q(:,1)*nd_atm(:)/rho(:)   ! N/rho [g-1]
    call vert_adv_csl_mass(nlay, nlev, dt, mu, grav, Tl, pl, pe, vf, 2, q(:,1:2))
    q(:,1) = q(:,1)*rho(:)/nd_atm(:)

  end subroutine settle

  !! Mean mass [g] and radius [um]
  subroutine mean_size()
    implicit none

    m_h(:) = max((q(:,2)*rho(:))/(q(:,1)*nd_atm(:)), 4.0_dp/3.0_dp*pi*r_mon**3*rho_d)
    r_h(:) = ((3.0_dp*m_h(:))/(4.0_dp*pi*rho_d))**(1.0_dp/3.0_dp) * 1e4_dp

  end subroutine mean_size

end program mini_haze_main

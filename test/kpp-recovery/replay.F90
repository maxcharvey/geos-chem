! Exercise the Classic retry code with the generated fullchem solver and
! prescribed rates. The test runner inserts the actual driver fragment.
program replay
  use gckpp_parameters, only: dp, nvar, nspec, nreact
  use gckpp_global, only: c, atol, rtol, rconst, dt
  use gckpp_initialize, only: initialize
  use gckpp_integrator, only: solve => integrate
  use ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  implicit none
  type options
     logical :: Use_AutoReduce = .false., ITS_A_FULLCHEM_SIM = .true.
  end type
  type diagnostics
     logical :: Archive_KppDiags = .true., Archive_KppIntCounts = .true., &
          Archive_KppJacCounts = .true., Archive_KppTotSteps = .true., &
          Archive_KppAccSteps = .true., Archive_KppRejSteps = .true., &
          Archive_KppLuDecomps = .true., Archive_KppSubsts = .true.
     integer, dimension(1,1,1) :: KppIntCounts=0, KppJacCounts=0, KppTotSteps=0, &
          KppAccSteps=0, KppRejSteps=0, KppLuDecomps=0, KppSubsts=0
  end type
  type(options) :: Input_Opt
  type(diagnostics) :: State_Diag
  integer, parameter :: i=1, j=1, l=1, Nhnew=3
  integer :: icntrl(20), istatus(20), ierr, n, count, calls, steps, mode
  real(dp) :: rcntrl(20), rstate(20), c_before_integrate(nspec), rates(nreact), h
  character(96) :: label
  character(32) :: arg
  call get_command_argument(1,arg)
  read(arg,*) mode
  open(10,file='result.bin',access='stream',form='unformatted',status='replace')
  read(*,*) count
  do n=1,count
     read(*,*) label,h
     read(*,*) icntrl
     read(*,*) c_before_integrate
     read(*,*) atol
     read(*,*) rates
     call initialize(1.0e25_dp)
     rtol=0.005_dp
     dt=1200.0_dp
     rcntrl=0.0_dp
     rcntrl(3)=h
     calls=0
     steps=0
     State_Diag=diagnostics()
     if (mode==7) icntrl(12)=1
     if (mode==8) c_before_integrate(1)=-1.0_dp
     if (mode==9) rcntrl(2)=30.0_dp
     if (mode==10) icntrl(3)=4
     if (mode==13) Input_Opt%ITS_A_FULLCHEM_SIM=.false.
     if (mode==14) Input_Opt%Use_AutoReduce=.true.
     if (mode==15) dt=10.0_dp
     if (mode==17) then
        ! Direct reference for the capped solve after two discarded states.
        rcntrl(2)=10.0_dp
        rcntrl(3)=0.0_dp
     end if
     c=c_before_integrate
     rconst=rates
     call integrate(0.0_dp,dt,icntrl,rcntrl,istatus,rstate,ierr)
#include "retry.inc"
     if (State_Diag%KppTotSteps(1,1,1)/=steps) error stop 'retry accounting'
     print *, 'OUT ',trim(label),' ',calls,ierr,rcntrl(2),rstate(1)
     write(10) c,rstate,rcntrl,istatus,ierr,calls,steps
  end do
  close(10)
contains
  subroutine update_rconst()
    if (any(c/=c_before_integrate)) error stop 'state not restored'
    rconst=rates
  end subroutine
  subroutine integrate(t0,t1,ic,rc,ist,rst,err)
    real(dp), intent(in) :: t0,t1,rc(20)
    integer, intent(in) :: ic(20)
    integer, intent(out) :: ist(20),err
    real(dp), intent(out) :: rst(20)
    calls=calls+1
    if (calls>3) error stop 'unbounded recovery'
    if (calls>1.and.rc(3)/=0) error stop 'Hstart was not reset'
    if (calls==3.and.rc(2)/=10) error stop 'Hmax was not capped'
    if (any(c/=c_before_integrate).or.any(rconst/=rates)) error stop 'wrong inputs'
    if (mode>0.and.mode<17.and.n==1.and.calls<=2) then
       ! Fault injection tests control flow. Poison the discarded state.
       c=-1.e18_dp
       rconst=-1.0_dp
       ist=0
       ist(3)=4
       rst=0.0_dp
       err=-7
       if ((mode==2.and.calls==1).or.(mode==3.and.calls==2)) err=-8
    else
       call solve(t0,t1,ic,rc,ist,rst,err)
       if (calls==3) then
          select case(mode)
          case(4)
             err=-7
          case(5)
             c(1)=ieee_value(0.0_dp,ieee_quiet_nan)
          case(6)
             rst(1)=t1/2
          case(11)
             c(1)=-2*atol(1)
          case(16)
             rst(3)=ieee_value(0.0_dp,ieee_quiet_nan)
          case(12)
             rst(3)=0
          end select
       end if
    end if
    if (calls>1) steps=steps+ist(3)
  end subroutine
end program

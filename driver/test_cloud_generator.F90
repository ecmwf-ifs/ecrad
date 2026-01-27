! (C) Copyright 2017- ECMWF.
!
! This software is licensed under the terms of the Apache Licence Version 2.0
! which can be obtained at http://www.apache.org/licenses/LICENSE-2.0.
!
! In applying this licence, ECMWF does not waive the privileges and immunities
! granted to it by virtue of its status as an intergovernmental organisation
! nor does it submit to any jurisdiction.

program test_cloud_generator

  use parkind1,                  only : jprb
  use radiation_cloud_generator, only : cloud_generator
  use radiation_pdf_sampler,     only : pdf_sampler_type
  use radiation_cloud_cover,     only : &
       & IOverlapMaximumRandom, IOverlapExponentialRandom, IOverlapExponential
  use radiation_optimal_columns, only : optimal_columns
  
  implicit none

  integer,    parameter :: nlev = 137
  integer,    parameter :: nspec = 1 ! number of spectral intervals
  integer,    parameter :: i_overlap_scheme = IOverlapExponentialRandom
  real(jprb), parameter :: scale_height = 8000.0_jprb
  real(jprb), parameter :: cloud_inhom_decorr_scaling = 0.5_jprb
  real(jprb), parameter :: frac_threshold = 1.0e-6_jprb

  real(jprb) :: cloud_fraction(nlev), overlap_param(nlev-1), fractional_std(nlev)
  real(jprb) :: od_in(nspec,nlev)
!  real(jprb) :: pressure_hl(nlev+1)

!  real(jprb) :: decorrelation_length

  real(jprb), allocatable :: od_scaling(:,:)
  real(jprb), allocatable :: od_out(:,:,:)
  real(jprb), allocatable :: weight(:,:)
  real(jprb) :: total_cloud_cover

  real(jprb) :: fsd
  
  character(len=512) :: argument
  
  integer :: iseed, istatus

  integer :: ncol
  
  integer :: jcol, jlev

  logical :: is_optimal_columns

  type(pdf_sampler_type) :: pdf_sampler

  if (command_argument_count() < 2) then
    write(*,*) 'Usage: test_cloud_generator <ncol> <fsd>'
    write(*,*) '  where <ncol> is the number of columns and if positive uses the stochastic cloud generator'
    write(*,*) '               and if negative is the number of optimal columns'
    write(*,*) '        <fsd>  is the fractional standard deviation of in-cloud water content'
    stop
  end if

  call get_command_argument(1, argument, status=istatus)
  if (istatus /= 0) then
    error stop 'Failed to read argument 1 as string of length < 512'
  end if
  read(argument,*) ncol
  call get_command_argument(2, argument, status=istatus)
  if (istatus /= 0) then
    error stop 'Failed to read argument 2 as string of length < 512'
  end if
  read(argument,*) fsd

  if (ncol < 0) then
    ncol = -ncol
    is_optimal_columns = .true.
    allocate(od_out(nspec,nlev,ncol))
    allocate(weight(nspec,ncol))
  else
    is_optimal_columns = .false.
    allocate(od_scaling(ncol,nlev))
  end if

  iseed = 1
  cloud_fraction = 0.0_jprb
  overlap_param  = 0.95_jprb
  fractional_std = fsd ! = 1.0_jprb ! Value up to 45R1
  od_in = 1.0_jprb
  
  ! Insert cloud layers
  cloud_fraction(115:125) = 0.5_jprb !0.5_jprb
  cloud_fraction(20:100) = 0.4_jprb !0.75_jprb
  cloud_fraction(30:90) = 0.2_jprb !0.5_jprb

  if (.not. is_optimal_columns) then
    call pdf_sampler%setup('data/mcica_gamma.nc', iverbose=0)

    call cloud_generator(ncol, nlev, i_overlap_scheme, &
         &  iseed, frac_threshold, &
         &  cloud_fraction, overlap_param, &
         &  cloud_inhom_decorr_scaling, &
         &  fractional_std, pdf_sampler, &
         &  od_scaling, total_cloud_cover)
    write(*,*) '% Optical depth scaling factors from ecRad stochastic cloud generator'
  else
    call optimal_columns(nspec, ncol, nlev, frac_threshold, cloud_fraction, overlap_param, &
         &  fractional_std, od_in, weight, od_out, total_cloud_cover)
    write(*,*) '% Optical depths from ecRad optimal columns algorithm'
  end if

  write(*,*) '% total_cloud_cover = ', total_cloud_cover
  write(*,*) '% fractional_std    = ', fractional_std(1)

  if (is_optimal_columns) then
    write(*,*) '% Weights:'
    write(*,*) weight(1,:)/total_cloud_cover
  end if
  
  do jlev = 1,nlev
    do jcol = 1,ncol
      if (is_optimal_columns) then
        write(*,'(f7.4,a)',advance='no') od_out(1,jlev,jcol), ' '
      else
        write(*,'(f7.4,a)',advance='no') od_scaling(jcol,jlev), ' '
      end if
    end do
    write(*,*)
  end do


end program test_cloud_generator

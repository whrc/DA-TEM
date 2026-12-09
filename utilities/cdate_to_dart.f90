program cdate_to_dart
!=====================================================================
! This program converts calendar date (no leap year) YYYYMMDD 
! into DART day-number/seconds format 
!
! Compilation (gfortran as example): 
! gfortran -c cdate_to_dart.f90
! gfortran -o cdate_to_dart cdate_to_dart.f90
!
! Usage:
! ./cdate_to_dart YYYYMMDD
!
! Output:
! print*, 'DART day number: ', dart_day_number
! print*, 'DART seconds: ', seconds_in_day  --> this is assumed to be 0
!
!
! Author: Chu-Chun Chang   Oct 2024
!========================================================================

implicit none
! Declare variables
integer :: yyyymmdd, year, month, day
integer :: dart_day_number, dart_seconds
integer :: ref_year, ref_month, ref_day
integer :: total_days, days_in_months(12)
integer :: i, day_of_year
integer :: seconds_in_day
character(len=20) :: input_date_str

! Check if an argument was provided
  if (command_argument_count() /= 1) then
    print*, 'Usage: ./cdate_to_dart YYYYMMDD'
    stop
  endif

! Read the input date from the command line argument
  call get_command_argument(1, input_date_str)
  read(input_date_str, '(I8)') yyyymmdd

! Extract year, month, and day
  year = yyyymmdd / 10000
  month = mod(yyyymmdd / 100, 100)
  day = mod(yyyymmdd, 100)

!-------------------------------------------------------------------------
! WARNING: In DART time_manager_mod : function set_date_no_leap
! The day number/second calculation for "no leap year" doesn't have
! based year, which is different than Georgian calendar. 
! To be consistent with DART system, I assume the same day/sec calculation  
! as DART here. 
!-------------------------------------------------------------------------
! Reference date for DART: 1601-01-01 
!  ref_year = 1601
!  ref_month = 1
!  ref_day = 1

! Number of days in each month (assuming no leap years)
  days_in_months = (/31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31/)

! Calculate days from reference date to the input date (no leap year)
  ref_year = 1
  total_days = (year - ref_year) * 365

! Calculate days within the year
  day_of_year = 0
  do i = 1, month - 1
     day_of_year = day_of_year + days_in_months(i)
  end do
  day_of_year = day_of_year + day-1

! Add the days in the current year to the total days
  total_days = total_days + day_of_year

! Calculate the DART day number (number of whole days since 1601-01-01)
  dart_day_number = total_days

! Calculate seconds within the day (assuming no time input, so midnight)
  seconds_in_day = 0

! Output the DART day number and seconds
  print*, 'DART day number: ', dart_day_number
  print*, 'DART seconds: ', seconds_in_day

end program cdate_to_dart

program dart_to_tem

!-------------------------------------------------------------------------------
! purpose: Convert dvmdostem parameter file into suitable netcdf input for DART
!
! USAGE:  Edit namelist: dart.nml 
!         ./dart_to_tem
!
! author: Chu-Chun Chang May 2024
!         
!-------------------------------------------------------------------------------

! This program is built with DART module for best consistency, needed to be compiled together with DART


use        types_mod, only : r8       

use    utilities_mod, only : initialize_utilities, finalize_utilities, &
                             find_namelist_in_file, check_namelist_read, &
                             error_handler, E_MSG, E_ERR

use netcdf_utilities_mod
!use netcdf_utilities_mod, only : nc_check, nc_define_dimension, &
!                                 nc_define_real_scalar, & 
!                                 nc_add_attribute_to_variable, &
!                                 nc_put_variable, & 
!                                 nc_create_file, &
!                                 nc_close_file


use netcdf
 
    
implicit none
 
character(len=*), parameter :: source = 'dart_to_tem.f90'

!--------------------------------------------------------------------------
! Default Dimensions of dvmdostem restart file
integer :: ngrid     = -1  ! number of grid cells
integer :: nx        = -1  ! X
integer :: ny        = -1  ! Y
integer :: npft      = 10  ! number of pfts
integer :: nlevsoi   = -1  ! Number of 'soil' layers

integer :: pftpart   =  3
integer :: snowlayer =  6  ! snow layer
integer :: rootlayer = 10  ! root layer
integer :: rocklayer =  5
integer ::    fronts = 10
integer ::   prevten = 10
integer :: prevtwelve = 12

real(r8):: FillValue = -9999.

!--------------------------------------------------------------
! Global variables
!---------------------------------------------------------------
 real(r8), allocatable,dimension(:,:,:)    :: leaf_C, stem_C, root_C
 real(r8), allocatable,dimension(:,:,:)    :: leaf_N, stem_N, root_N
 real(r8), allocatable,dimension(:,:,:)    :: lai
 real(r8), allocatable,dimension(:,:,:)    :: mean_leaf_C, mean_stem_C, mean_root_C
 real(r8), allocatable,dimension(:,:,:)    :: mean_leaf_N, mean_stem_N, mean_root_N
 real(r8), allocatable,dimension(:,:,:)    :: mean_lai
 real(r8), allocatable,dimension(:,:,:)    :: sd_leaf_C, sd_stem_C, sd_root_C
 real(r8), allocatable,dimension(:,:,:)    :: sd_leaf_N, sd_stem_N, sd_root_N
 real(r8), allocatable,dimension(:,:,:)    :: sd_lai

 real(r8), allocatable,dimension(:,:,:,:)  :: vegc
 real(r8), allocatable,dimension(:,:,:,:)  :: vegn
 real(r8), allocatable,dimension(:,:,:)    :: sla
 
 !real(r8), allocatable,dimension(:)        :: ref_sla             ! reference for sla bound
 real(r8), allocatable,dimension(:)        :: upper_sla, lower_sla ! upper/lower bound fo sla estimation 
 

 character(len=6) :: str
 integer :: n, i, j, k, iunit, io
 logical :: exists
 

 !-------------------------------------------
 ! parameters that can move to namelist later
 !-------------------------------------------
 logical :: debug = .true.
 logical :: update_sla = .false.   
 logical :: check_outlier = .false. 
 logical :: update_npool = .false.
 character(len=256)  :: dart_posterior = 'dart_posterior.nc'      ! input netcdf file name
 character(len=256)  :: tem_restart    = 'DA_statefile.nc'        ! output netcdf file name
 real(r8), dimension(10) :: ref_sla

 namelist /dart_to_tem_nml/ dart_posterior, tem_restart, update_sla, debug, &
                            ref_sla, update_npool, check_outlier 


!==================================================================
! Main program
!==================================================================

 call initialize_utilities(progname='dart_to_tem')

 call find_namelist_in_file("model_to_dart.nml","dart_to_tem_nml", iunit)
 read(iunit, nml = dart_to_tem_nml, iostat = io)
 call check_namelist_read(iunit, io, "model_to_dart.nml")

 if(debug)then
   print*,'dart_posterior = ',dart_posterior
   print*,'tem_restart = ',tem_restart
 endif

!-----------------------------------------------------
! Initialization
!----------------------------------------------------
 ! define dimension
 call define_dimension(trim(dart_posterior)) 
 write(*,*) "Data Dimension (nx, ny, npft) = ",nx, ny, npft

!----------------------------------------------------
! allocate arrays
!---------------------------------------------------

 allocate(vegc(nx, ny, npft, pftpart))
 allocate(leaf_C(nx, ny, npft))
 allocate(stem_C(nx, ny, npft))
 allocate(root_C(nx, ny, npft))

 allocate(vegn(nx, ny, npft, pftpart))
 allocate(leaf_N(nx, ny, npft))
 allocate(stem_N(nx, ny, npft))
 allocate(root_N(nx, ny, npft))

 if(check_outlier)then
     allocate(mean_leaf_C(nx, ny, npft))
     allocate(mean_stem_C(nx, ny, npft))
     allocate(mean_root_C(nx, ny, npft))
     allocate(mean_lai(nx, ny, npft))
     allocate(mean_leaf_N(nx, ny, npft))
     allocate(mean_stem_N(nx, ny, npft))
     allocate(mean_root_N(nx, ny, npft))

     allocate(sd_leaf_C(nx, ny, npft))
     allocate(sd_stem_C(nx, ny, npft))
     allocate(sd_root_C(nx, ny, npft))
     allocate(sd_lai(nx, ny, npft))
     allocate(sd_leaf_N(nx, ny, npft))
     allocate(sd_stem_N(nx, ny, npft))
     allocate(sd_root_N(nx, ny, npft))

 endif


!----------------------------------------------------
! Read analysis data
!---------------------------------------------------
 ! read ensemble mean if check_outlier is set TRUE
 if(check_outlier)then
  call read_mean_sd('output_mean.nc', 'output_sd.nc')
 endif

 ! read analysis leafc, stemc, rootc and convert into VEGC
 call read_anal_vegc(trim(dart_posterior), leaf_C, stem_C, root_C,'C',vegc, check_outlier)
 
 if(update_npool)then
   call read_anal_vegc(trim(dart_posterior), leaf_N, stem_N, root_N,'N',vegn, check_outlier)
 endif

 ! read and update LAI
 call read_update_lai(lai, check_outlier)

 ! Update SLA parameter based on LAI and leafc
 if(update_sla)then
   
   write(*,*) "SLA will be updated!!"
   allocate(sla(nx, ny, npft))  
   allocate(upper_sla(npft))
   allocate(lower_sla(npft))

   ! define sla upper and lower bound
   call calculate_sla_bound(ref_sla, upper_sla, lower_sla)

   ! estimate sla based on LAI and leafc
   call update_sla_from_anal(leaf_C, lai, sla, upper_sla, lower_sla)   

 endif


!---------------------------------------------------
! output as netcdf file
!---------------------------------------------------
 call add_vegc_to_nc(trim(tem_restart),'DA_VEGC', vegc)
 call add_3dvar_to_nc(trim(tem_restart),'DA_LAI', lai)

 if(update_npool)then
    call add_vegc_to_nc(trim(tem_restart),'DA_STRN', vegn)
 endif

 if(update_sla)then
    call add_3dvar_to_nc(trim(tem_restart),'DA_SLA', sla)
 endif

 write(*,*) "Output netcdf file : ",trim(tem_restart)


!----------------------------------------------------
! release memory space
!---------------------------------------------------
 call deallocate_everything
 
 call finalize_utilities('dart_to_tem')

 write(*,*) " [dart_to_tem] Complete!! You nailed it!" 


contains


subroutine define_dimension(ncfile)
!===========================================================
! Define dimension (nx, ny, npft, npftpart) for variables
!===========================================================
character(len=*), intent(in)       :: ncfile        ! model transition var file name

logical, parameter :: debug = .true.
integer :: ncid
character(len=*), parameter :: routine = 'define_dimension'

! open model nc file
 ncid = nc_open_file_readonly(trim(ncfile), routine)

! get dimension names & lengths
 nx = nc_get_dimension_size(ncid,'x',routine)
 ny = nc_get_dimension_size(ncid,'y',routine)
 npft = nc_get_dimension_size(ncid,'pft',routine)
 

 if(debug)then
    write(*,*)"Debugging from define_dimension"
    write(*,*)"Dimension (nx, ny, npft) = ",nx, ny, npft
 endif 


call nc_close_file(ncid)

end subroutine define_dimension 

subroutine read_mean_sd(mean_file, std_file)
!=======================================================================
! read DART mean and std as reference for check_outlier
!
!======================================================================
 character(len=*), intent(in)  :: mean_file
 character(len=*), intent(in)  :: std_file
 character(len=*), parameter   :: routine = 'read_mean_sd'
 logical, parameter :: debug = .true.


 if(debug)then
    write(*,*)"Hello from read_mean_sd ========================>"
    write(*,*)".......Reading DART mean file: ",trim(mean_file)
    write(*,*)".......Reading DART std file: ",trim(std_file)
 endif

!! read mean
 call read_3d_var(trim(mean_file),'leaf_C', mean_leaf_C)
 call read_3d_var(trim(mean_file),'stem_C', mean_stem_C)
 call read_3d_var(trim(mean_file),'root_C', mean_root_C)

 call read_3d_var(trim(mean_file),'TEM_LAI', mean_lai)
 
 if(update_npool)then
 call read_3d_var(trim(mean_file),'leaf_N', mean_leaf_N)
 call read_3d_var(trim(mean_file),'stem_N', mean_stem_N)
 call read_3d_var(trim(mean_file),'root_N', mean_root_N)
 endif

!! read std
 call read_3d_var(trim(std_file),'leaf_C', sd_leaf_C)
 call read_3d_var(trim(std_file),'stem_C', sd_stem_C)
 call read_3d_var(trim(std_file),'root_C', sd_root_C)

 call read_3d_var(trim(std_file),'TEM_LAI', sd_lai)
 
 if(update_npool)then
 call read_3d_var(trim(std_file),'leaf_N', sd_leaf_N)
 call read_3d_var(trim(std_file),'stem_N', sd_stem_N)
 call read_3d_var(trim(std_file),'root_N', sd_root_N)
 endif

end subroutine read_mean_sd


subroutine read_anal_vegc(ncfile, leaf, stem, root, mode, veg, check_outlier)
!============================================================================
! read leaf_C, stem_C, root_C and organize to vegc
! vegc(Y, X, pftpart, pft)
! pftpart: leaf, stem, root
! leaf_C, stem_C, and root_C --> (Y, X, pft)
!===========================================================================
 character(len=*), intent(in)  :: ncfile        ! model transition var file name
 real(r8), intent(inout)       :: leaf(nx, ny, npft)
 real(r8), intent(inout)       :: stem(nx, ny, npft)
 real(r8), intent(inout)       :: root(nx, ny, npft)
 character(len=1), intent(in)  :: mode
 logical, intent(in)           :: check_outlier 
 real(r8), intent(out)         :: veg(nx, ny, npft, pftpart)

 integer                       :: ncid, i, j, k, num_outlier
 character(len=8)              :: leaf_varname, stem_varname, root_varname
 real(r8)                      :: mean_leaf(nx, ny, npft)
 real(r8)                      :: mean_stem(nx, ny, npft)
 real(r8)                      :: mean_root(nx, ny, npft)
 real(r8)                      :: std_leaf(nx, ny, npft)
 real(r8)                      :: std_stem(nx, ny, npft)
 real(r8)                      :: std_root(nx, ny, npft)
 real(r8)                      :: refleaf_min, refstem_min, refroot_min
 real(r8)                      :: refleaf_max, refstem_max, refroot_max
 real(r8)                      :: alpha, d, sigma


 character(len=*), parameter   :: routine = 'read_anal_vegc'
 logical, parameter :: debug = .true.

 sigma = 1.0

  select case (mode)
  case ('C')
     print *, "Reading carbon variables..."
     ! Call carbon-related routines or read carbon data
 
     leaf_varname='leaf_C'
     stem_varname='stem_C'
     root_varname='root_C'
     
     if(check_outlier)then
        mean_leaf=mean_leaf_C
        mean_stem=mean_stem_C
        mean_root=mean_root_C
        std_leaf=sd_leaf_C
        std_stem=sd_stem_C
        std_root=sd_root_C
     endif
    
  case ('N')
     print *, "Reading nitrogen variables..."
     ! Call nitrogen-related routines or read nitrogen data
     leaf_varname='leaf_N'
     stem_varname='stem_N'
     root_varname='root_N'

     if(check_outlier)then
        mean_leaf=mean_leaf_N
        mean_stem=mean_stem_N
        mean_root=mean_root_N
        std_leaf=sd_leaf_N
        std_stem=sd_stem_N
        std_root=sd_root_N
     endif

  case default
     print *, "Error: mode must be 'C' or 'N'"
  end select

 ! read root, leaf, stem
 call read_3d_var(trim(ncfile),trim(leaf_varname), leaf)
 call read_3d_var(trim(ncfile),trim(stem_varname), stem)
 call read_3d_var(trim(ncfile),trim(root_varname), root)

 ! check whether it is an outlier
 if(check_outlier)then
     ! loop over each grid
     num_outlier=0
     do i=1,nx
       do j=1,ny
         do k=1,npft
           
           ! leaf
           refleaf_max=mean_leaf(i,j,k)+3*(std_leaf(i,j,k))
           refleaf_min=mean_leaf(i,j,k)-3*(std_leaf(i,j,k))
           if(leaf(i,j,k) > FillValue)then            
              if(leaf(i,j,k) > refleaf_max .or. leaf(i,j,k) < refleaf_min)then 
                 d=leaf(i,j,k)-mean_leaf(i,j,k)
                 alpha=(sigma*std_leaf(i,j,k))/abs(d) 
                 print*," Outlier in ", leaf_varname
                 print*," Dimension(x,y,pft) = ",i,j,k
                 print*," Original outlier value = ",leaf(i,j,k)
                 print*," New value = ",mean_leaf(i,j,k)

                 leaf(i,j,k)=mean_leaf(i,j,k)+alpha*d 
                 num_outlier=num_outlier+1
              endif
           endif 
           ! stem
           refstem_max=mean_stem(i,j,k)+3*(std_stem(i,j,k))
           refstem_min=mean_stem(i,j,k)-3*(std_stem(i,j,k))
           
           if(stem(i,j,k) > FillValue)then
              if(stem(i,j,k) > refstem_max .or. stem(i,j,k) < refstem_min)then
                 print*," Outlier in ", stem_varname
                 print*," Dimension(x,y,pft) = ",i,j,k
                 print*," Original outlier value = ",stem(i,j,k)
                 print*," New value = ",mean_stem(i,j,k)
     
                 d=stem(i,j,k)-mean_stem(i,j,k)
                 alpha=(sigma*std_stem(i,j,k))/abs(d)
                 stem(i,j,k)=mean_stem(i,j,k)+alpha*d
                 num_outlier=num_outlier+1
              endif
           endif
           ! root
           refroot_max=mean_root(i,j,k)+3*(std_root(i,j,k))
           refroot_min=mean_root(i,j,k)-3*(std_root(i,j,k))
           if(root(i,j,k) > FillValue)then
              if(root(i,j,k) > refroot_max .or. root(i,j,k) < refroot_min)then
                 print*," Outlier in ", root_varname
                 print*," Dimension(x,y,pft) = ",i,j,k
                 print*," Original outlier value = ",root(i,j,k)
                 print*," New value = ",mean_root(i,j,k)

                 d=root(i,j,k)-mean_root(i,j,k)
                 alpha=(sigma*std_root(i,j,k))/abs(d)
                 root(i,j,k)=mean_root(i,j,k)+alpha*d
                 num_outlier=num_outlier+1
              endif
           endif
         enddo
       enddo
     enddo
     
     print *, "Find Number of Outliers = ",num_outlier
      
 endif



 ! calculate the VEGC/STRN based on leaf, stem, and root
 do i = 1, nx
   do j = 1, ny
      do k = 1, npft
        veg(i,j,k,1)=leaf(i,j,k)
        veg(i,j,k,2)=stem(i,j,k)
        veg(i,j,k,3)=root(i,j,k)
      enddo
   enddo
 enddo

 if(debug)then
   write(*,*)"Debugging from ",routine  
   write(*,*)"veg for leaf = ",veg(1,2,1,1)
   write(*,*)"leaf  = ",leaf(1,2,1)
   write(*,*)"veg for stem = ",veg(1,2,1,2)
   write(*,*)"stem  =",stem(1,2,1)    
 endif


end subroutine read_anal_vegc        


subroutine update_sla_from_anal(leafc, post_lai, post_sla, upper_sla, lower_sla)
!===============================================================
! This subroutine updates sla by LAI and leafc
!==============================================================
 real(r8),  intent(in)                 :: leafc(nx,ny,npft) ! posterior leafc
 real(r8),  intent(in)                 :: post_lai(nx,ny,npft)   ! posterior lai
 real(r8),  allocatable, intent(out)   :: post_sla(:,:,:)   ! posterior sla
 real(r8),  intent(in)                 :: upper_sla(npft), lower_sla(npft) ! upper/lower bound for SLA

 integer   :: ncid, varid, retval
 real(r8), allocatable         :: prior_sla(:,:,:) ! prior sla

 character(len=*), parameter :: routine = 'update_sla'
 logical, parameter :: debug = .true.



 ! read prior sla
 allocate(prior_sla(nx,ny,npft))
 allocate(post_sla(nx,ny,npft))
 call read_3d_var(trim(tem_restart),'TEM_SLA', prior_sla)

 
 ! Estimate SLA by leafc and LAI
 
 post_sla = 0 ! initialization

 do i = 1, nx
   do j = 1, ny
      do k = 1, npft

         if(leafc(i,j,k) <= 0.0 .or. post_lai(i,j,k) <= 0.0)then
             !post_sla(i,j,k)=0     
             post_sla(i,j,k)= prior_sla(i,j,k) ! keep SLA the same
             cycle ! skip to next k
         endif
         
         ! compute updated SLA
         post_sla(i,j,k)=post_lai(i,j,k)/leafc(i,j,k)    
         

         if(debug)then
            write(*,*) "(i,j,k) = ",i, j, k
            write(*,*) "post_lai(i,j,k) = ",post_lai(i,j,k)
            write(*,*) "leafc(i,j,k) = ",leafc(i,j,k)
            write(*,*) "post_sla(i,j,k)=post_lai(i,j,k)/leafc(i,j,k) => ",post_sla(i,j,k)
            write(*,*) "prior_sla(i,j,k) = ",prior_sla(i,j,k)
         endif


        ! check bounds
        if(post_sla(i,j,k) > upper_sla(k))then
               write(*,*) "post_sla > upper bound : ",post_sla(i,j,k)
               post_sla(i,j,k)=upper_sla(k)

         elseif(post_sla(i,j,k) < lower_sla(k))then
               write(*,*) "post_sla < lower bound ",post_sla(i,j,k) 
               post_sla(i,j,k)=lower_sla(k)
         endif

      enddo
   enddo
 enddo

 if(debug)then
   write(*,*)"Debugging from ",routine
   write(*,*)"prior sla      = ",prior_sla(1,1,1)
   write(*,*)"posterior sla  = ",post_sla(1,1,1)
 endif 

 deallocate(prior_sla)

end subroutine update_sla_from_anal

subroutine calculate_sla_bound(ref_sla, upper_sla, lower_sla)
!=============================================================
! Calculate the upper bound and lower bound of estimated SLA
! based on a given reference SLA
!=============================================================
 real(r8), intent(in)  :: ref_sla(npft)
 real(r8), intent(out) :: upper_sla(npft)
 real(r8), intent(out) :: lower_sla(npft)

 integer :: available_npft      ! available PFTs 
 real(r8):: error_percent = 0.1 ! percentage of error upper/lower bound,
                                ! 10% = 0.1

 !! initialization
 !ref_sla=0.0
 upper_sla=0.0
 lower_sla=0.0

 !! assign reference SLA
 !ref_sla(1)=0.003876
 !ref_sla(2)=0.014739
 !ref_sla(3)=0.015911
 !ref_sla(4)=0.023920

 ! calculate upper/lower bound based on reference SLA
 do i=1,npft
    upper_sla(i)=ref_sla(i)*(1+error_percent)  !upper bound = +10%
    lower_sla(i)=ref_sla(i)*(1-error_percent)  !lower bound = -10%       
 enddo

 write(*,*)"========== debugging from calculate_sla_bound ============"
 write(*,*)" ref_sla = ", ref_sla(:)
 write(*,*)" upper_sla = ",upper_sla(:)
 write(*,*)" lower_sla = ",lower_sla(:)
 write(*,*)"=========================================================="



end subroutine calculate_sla_bound


subroutine read_update_lai(lai,check_outlier)
!============================================================
! Update LAI in DA_statefile
!============================================================
 real(r8), allocatable, intent(out)    :: lai(:,:,:) ! posterior LAI
 logical, intent(in)                   :: check_outlier
 
 integer   :: ncid, varid, retval 
 integer   :: i, j, k, num_outlier
 real(r8)  :: reflai_min, reflai_max
 character(len=*), parameter :: routine = 'read_update_lai'
 logical, parameter :: debug = .true.

allocate(lai(nx,ny,npft))

 retval = nf90_open(trim(dart_posterior), nf90_nowrite, ncid)
 if (retval /= nf90_noerr) then
    print *, "Error: Cannot open NetCDF file"
    stop
 endif

 ! Check if the variable LAI exists
 retval = nf90_inq_varid(ncid, "TEM_LAI", varid)

 if (retval == nf90_noerr) then
     write(*,*) "LAI variable found in the DART posterior NetCDF file."
     call read_3d_var(trim(dart_posterior),'TEM_LAI', lai)

 else
     write(*,*) "LAI variable NOT found in posterior, read LAI in prior NetCDF file"
     call nc_close_file(ncid) ! close posterior nc file
     ! read LAI in prior
     call read_3d_var(trim(tem_restart),'TEM_LAI', lai)
 endif


  ! check whether it is an outlier
 if(check_outlier)then
     ! loop over each grid
     num_outlier=0
     do i=1,nx
       do j=1,ny
         do k=1,npft
           ! leaf
           reflai_max=mean_lai(i,j,k)+3*(sd_lai(i,j,k))
           reflai_min=mean_lai(i,j,k)-3*(sd_lai(i,j,k))
           if(lai(i,j,k )> FillValue)then
              if(lai(i,j,k) > reflai_max .or. lai(i,j,k) < reflai_min)then
                 print*," Outlier in lai(x,y,pft) : ",i ,j ,k
                 print*," Original outlier value = ",lai(i,j,k)
                 print*," New value = ",mean_lai(i,j,k)

                 lai(i,j,k)=mean_lai(i,j,k)
                 num_outlier=num_outlier+1
              endif
           endif
         enddo
       enddo
     enddo

 endif



 if(debug)then
   write(*,*)"Debugging from ",routine
   write(*,*)"LAI      = ",lai(1,2,1)
 endif

end subroutine read_update_lai


subroutine read_3d_var(ncfile, varname, var3d)
!================================================================
! read 3d variable (X, Y, pft) from DA_statefile or DART output
! output: 3dvar(nx, ny, npft)
!================================================================
 character(len=*), intent(in) :: ncfile        ! model transition var file name
 character(len=*), intent(in) :: varname       ! variable name
 real(r8), intent(out)        :: var3d(nx, ny, npft) 

 integer :: ncid
 character(len=*), parameter  :: routine = 'read_3d_var'
 logical, parameter :: debug = .true.

! open model nc file
 ncid = nc_open_file_readonly(trim(ncfile), routine)

! get dimension names & lengths
 !nx = nc_get_dimension_size(ncid,'x',routine)
 !ny = nc_get_dimension_size(ncid,'y',routine)
 !npft = nc_get_dimension_size(ncid,'pft',routine)

 ! read leafc stemc and rootc
 call nc_get_variable(ncid, trim(varname), var3d, routine)

 ! close netcdf file
 call nc_close_file(ncid)

end subroutine read_3d_var



subroutine add_vegc_to_nc(ncfile,varname, var)
!====================================================
! Add new variable to existing netcdf file 
! design for leafc, stemc, rootc
! variable dimension = (npft, nx, ny)

character(len=*), intent(in) :: ncfile
character(len=*), intent(in) :: varname
real(r8), intent(in)         :: var(nx, ny, npft, pftpart)

! local variables
integer   :: dimid_x, dimid_y, dimid_pft, dimid_pftpart
integer   :: ncid, varid, retval
integer   :: dimids(4)



! Open the existing NetCDF file
retval = nf90_open(trim(ncfile), NF90_WRITE, ncid)
if (retval /= NF90_NOERR) then
    write(*,*) 'Error opening file : ',trim(ncfile)
    stop
endif

! Get the existing dimensions
retval = nf90_inq_dimid(ncid, 'x', dimid_x)
if (retval /= NF90_NOERR) call handle_error(retval)


retval = nf90_inq_dimid(ncid, 'y', dimid_y)
if (retval /= NF90_NOERR) call handle_error(retval)

retval = nf90_inq_dimid(ncid, 'pft', dimid_pft)
if (retval /= NF90_NOERR) call handle_error(retval)

retval = nf90_inq_dimid(ncid, 'pftpart', dimid_pftpart)
if (retval /= NF90_NOERR) call handle_error(retval)

!call nc_get_attribute_from_variable(ncid,'vegc','_FillValue',FillValue)

! Define the new variable
dimids = (/dimid_x, dimid_y, dimid_pft, dimid_pftpart/)


retval = nf90_inq_varid(ncid, trim(varname), varid)
if (retval /= NF90_NOERR) call handle_error(retval)

! Write data to the new variable
retval = nf90_put_var(ncid, varid, var)
  if (retval /= nf90_noerr) then
    print *, "Error writing variable:", trim(nf90_strerror(retval))
    call nc_close_file(ncid)
    stop
  endif

!call nc_put_variable(ncid, trim(varname), var)

! Close the NetCDF file
call nc_close_file(ncid)

end subroutine add_vegc_to_nc        


subroutine add_3dvar_to_nc(ncfile,varname, var)
!====================================================
! Add new variable to existing netcdf file
! variable dimension with ncdump = (npft, ny, nx)
! variable dimension in fortran = (nx, ny, npft)

character(len=*), intent(in) :: ncfile
character(len=*), intent(in) :: varname
real(r8), intent(in)         :: var(nx, ny, npft)

! local variables
integer   :: dimid_x, dimid_y, dimid_pft
integer   :: ncid, varid, retval
integer   :: dimids(3)


! Open the existing NetCDF file
retval = nf90_open(trim(ncfile), NF90_WRITE, ncid)
if (retval /= NF90_NOERR) then
    write(*,*) 'Error opening file : ',trim(ncfile)
    stop
endif

! Get the existing dimensions
retval = nf90_inq_dimid(ncid, 'x', dimid_x)
if (retval /= NF90_NOERR) call handle_error(retval)

retval = nf90_inq_dimid(ncid, 'y', dimid_y)
if (retval /= NF90_NOERR) call handle_error(retval)

retval = nf90_inq_dimid(ncid, 'pft', dimid_pft)
if (retval /= NF90_NOERR) call handle_error(retval)


! Define the new variable
dimids = (/dimid_x, dimid_y, dimid_pft/)

retval = nf90_inq_varid(ncid, trim(varname), varid)
if (retval /= NF90_NOERR) call handle_error(retval)

! Write data to the new variable
retval = nf90_put_var(ncid, varid, var)
  if (retval /= nf90_noerr) then
    print *, "Error writing variable:", trim(nf90_strerror(retval))
    call nc_close_file(ncid)
    stop
  endif

! Close the NetCDF file
call nc_close_file(ncid)

end subroutine add_3dvar_to_nc



subroutine deallocate_everything

deallocate(leaf_C)
deallocate(root_C)
deallocate(stem_C)
deallocate(lai)
deallocate(vegc)

deallocate(leaf_N)
deallocate(root_N)
deallocate(stem_N)
deallocate(vegn)

if(update_sla)then
   deallocate(sla)     
endif
        
end subroutine deallocate_everything



subroutine handle_error(retval)
   integer, intent(in) :: retval
   print *, nf90_strerror(retval)
   stop
end subroutine handle_error



end program dart_to_tem








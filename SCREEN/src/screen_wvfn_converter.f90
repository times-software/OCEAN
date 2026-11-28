! Copyright (C) 2017 - 2022, 2026 OCEAN collaboration
!
! This file is part of the OCEAN project and distributed under the terms 
! of the University of Illinois/NCSA Open Source License. See the file 
! `License' in the root directory of the present distribution.
!
!
! by John Vinson 01-2017
!
!
module screen_wvfn_converter
  use AI_kinds, only : DP, I8
  use FFT_wrapper, only : fft_buffer, FFT_wrapper_allocate, FFT_wrapper_free, FFT_wrapper_alignment

  implicit none
  private

  type xHolder
    complex(dp), pointer, contiguous :: cUofX(:,:,:,:) => null()
    type( fft_buffer ) :: cBuffer
    real(dp), allocatable :: rUofX(:,:,:,:)

    complex(dp), allocatable :: cPgrid(:,:,:,:,:)
    real(dp), allocatable :: rPgrid(:,:,:,:,:)

    logical, allocatable :: isInitGrid(:,:,:,:)

    integer :: dims(3)
    logical :: isReal ! not sure about this guy
  end type xHolder
  
  public :: screen_wvfn_converter_driver

  contains

  subroutine screen_wvfn_converter_driver( nsites, all_sites, natoms, all_atoms, ierr )
    use screen_paral, only : site_parallel_info, & 
                             screen_paral_NumLocalSites, screen_paral_isMySite
    use screen_system, only : system_parameters, params
    use screen_sites, only : site, pinfo
    use ocean_dft_files, only : odf_nprocPerPool, odf_npool
    use ocean_mpi
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop
    
!    type( site_parallel_info ), intent( in ) :: pinfo
    integer, intent( in ) :: nsites, natoms
    type( site ), intent( inout ) :: all_sites( nsites ), all_atoms( natoms )
    integer, intent( inout ) :: ierr

#ifdef MPI_F08
    type( MPI_REQUEST ), allocatable :: recvArray(:,:)
#else
    integer, allocatable :: recvArray(:,:)
#endif

    integer :: isite, i
    integer :: recvSize, siteSize
#ifdef MPI
    integer :: nPools
    integer( MPI_ADDRESS_KIND ) :: tagLimit
    integer( I8 ) :: maxTag
    logical :: hasTagLimit
#endif

    ! Step 1 is figuring out wave funtion storage
    ! if we are splitting the wvfns and we don't have real-only/gamma-point routines
    i = 1
    if( params%isSplit .and. .not. params%isGamma ) i = 2
#ifdef MPI
    nPools = odf_npool()
    if( params%nkpts .le. 0 .or. params%nspin .le. 0 .or. nPools .le. 0 ) then
      if( myid .eq. root ) write(6,*) 'Invalid k-point, spin, or reader-pool count in wavefunction converter'
      ierr = -1
      return
    endif

    ! Predefined attributes are guaranteed on MPI_COMM_WORLD, not the Cartesian comm.
    call MPI_COMM_GET_ATTR( MPI_COMM_WORLD, MPI_TAG_UB, tagLimit, hasTagLimit, ierr )
    if( ierr .ne. 0 ) return
    if( .not. hasTagLimit ) then
      if( myid .eq. root ) then
        write(6,*) 'MPI_TAG_UB unavailable in wavefunction converter.'
        write(6,*) 'Error is programming bug, failed MPI_INIT, or non-funcitoning MPI'
      endif
      ierr = -1
      return
    endif

    maxTag = ( ( int( params%nkpts, I8 ) * int( params%nspin, I8 ) - 1_I8 ) &
             / int( nPools, I8 ) ) * int( i, I8 ) + int( i - 1, I8 )
    if( maxTag .gt. int( tagLimit, I8 ) .or. maxTag .gt. int( huge(0), I8 ) ) then
      if( myid .eq. root ) write(6,*) 'Wavefunction converter tag exceeds integer or MPI limit:', maxTag, tagLimit
      ierr = -1
      return
    endif
#endif
    ! This is currently larger than it needs to be
    recvSize = params%nspin * params%nkpts * odf_nprocPerPool() * i

    siteSize = screen_paral_NumLocalSites( pinfo, nsites )

#ifdef PRINTLOG
    write(1000+myid,*) 'recvSize, siteSize:', recvSize, siteSize
#endif

    allocate( recvArray( recvSize, siteSize ), STAT=ierr )
    if( ierr .ne. 0 ) return
    recvArray(:,:) = MPI_REQUEST_NULL
    i = 0

    call screen_tk_start( "wc_driver_postSiteRecvs" )
    do isite = 1 , nsites 

      if( screen_paral_isMySite( pinfo, isite ) ) then
        i = i + 1
        call swl_postSiteRecvs( isite, all_sites( isite ), recvArray(:,i), ierr )
        if( ierr .ne. 0 ) return
      endif
    enddo
    call screen_tk_stop( "wc_driver_postSiteRecvs" )

    call screen_wvfn_converter_loader( pinfo, nsites, all_sites, natoms, all_atoms, ierr )
    if( ierr .ne. 0 ) return

#ifdef DEBUG
    call MPI_BARRIER( comm, ierr )
    if( ierr .ne. 0 ) return
    write(6,*) 'Wait on RECVs'
#endif

    call screen_tk_start( "wc_driver_waitSiteRecvs" )
    do i = 1, siteSize
      call MPI_WAITALL( recvSize, recvArray(:,i), MPI_STATUSES_IGNORE, ierr )
      if( ierr .ne. 0 ) return
    enddo
    call screen_tk_stop( "wc_driver_waitSiteRecvs" )

!    do i = 1, size(all_sites(1)%wvfn%wvfn, 2 )
!      write(1050+myid,'(2E20.11)') real(all_sites(1)%wvfn%wvfn(1,i,1),DP), aimag( all_sites(1)%wvfn%wvfn(1,i,1) )
!    enddo

    deallocate( recvArray )
    call MPI_BARRIER( comm, ierr )
#ifdef DEBUG
    write(6,*) 'converter_driver done'
#else
    if( myid .eq. 0 ) write(6,*) 'converter_driver done'
#endif


  end subroutine screen_wvfn_converter_driver

  subroutine screen_wvfn_converter_loader( pinfo, nsites, all_sites, natoms, all_atoms, ierr )
    use screen_system, only : system_parameters, params
    use screen_sites, only : site
    use screen_paral, only : site_parallel_info
    use ocean_dft_files, only : odf_return_my_bands, odf_is_my_kpt, odf_get_ngvecs_at_kpt, &
                                odf_read_at_kpt
    use ocean_mpi, only : myid, root
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop

    type( site_parallel_info ), intent( in ) :: pinfo
    integer, intent( in ) :: nsites, natoms
    type( site ), intent( in ) :: all_sites( nsites ), all_atoms( natoms )
    integer, intent( inout ) :: ierr

    complex(DP), allocatable :: input_uofg(:,:)
    integer, allocatable :: input_gvecs(:,:)


    integer :: ikpt, ispin
    integer :: nbands, ngvecs
    logical :: is_kpt
    

    call odf_return_my_bands( nbands, ierr )
    if( ierr .ne. 0 ) return


    do ispin = 1, params%nspin
      do ikpt = 1, params%nkpts

        if( myid .eq. root ) write(6,*) ikpt, ispin

        call odf_is_my_kpt( ikpt, ispin, is_kpt, ierr )
        if( ierr .ne. 0 ) return

        if( is_kpt ) then
!          write(6,*) 'ngvec', ispin, ikpt
          call odf_get_ngvecs_at_kpt( ikpt, ispin, ngvecs, ierr )
          if( ierr .ne. 0 ) return

!          write(6,*) 'nband', nbands, ngvecs

          allocate( input_gvecs(3,ngvecs), &
                    input_uofg(ngvecs,nbands), STAT=ierr )
          if( ierr .ne. 0 ) then
            write(6,*) 'Error allocating gevcs/uofg', ierr
            return
          endif

!          write(6,*) 'read ', ispin, ikpt
          call screen_tk_start( "odf_read_at_kpt" )
          call odf_read_at_kpt( ikpt, ispin, ngvecs, nbands, input_gvecs, input_uofg, ierr )
          if( ierr .ne. 0 ) return
          call screen_tk_stop( "odf_read_at_kpt" )
          
          call swl_convertAndSend( pinfo, ikpt, ispin, ngvecs, nbands, input_gvecs, input_uofg, &
                                   nsites, all_sites, natoms, all_atoms, ierr )
          if( ierr .ne. 0 ) return

          deallocate( input_gvecs, input_uofg )

        endif
      enddo
    enddo


  end subroutine screen_wvfn_converter_loader
  

  subroutine swl_postSiteRecvs( isite, current_site, recv_list, ierr )
    use ocean_mpi, only : &
#ifdef MPI_F08
                          MPI_REQUEST, &
#endif
                          MPI_DOUBLE_COMPLEX, MPI_DOUBLE_PRECISION, MPI_REQUEST_NULL, comm
    use screen_system, only : system_parameters, params
    use screen_sites, only : site
    use screen_wavefunction, only : screen_wvfn, screen_wvfn_returnWavefunctionDims
    use ocean_dft_files, only : odf_nprocPerPool, odf_npool, odf_getPoolIndex, odf_getBandsForPoolID, odf_returnGlobalID
    integer, intent( in ) :: isite
    type( site ) :: current_site
#ifdef MPI_F08
    type( MPI_REQUEST ), intent( out ) :: recv_list(:)
#else
    integer, intent( out ) :: recv_list(:)
#endif
    integer, intent( inout ) :: ierr


    integer :: ikpt, ispin, npts, i, j, itag, iwvfn, dims(2)
    integer :: nprocPerKpt, poolIndex, targetID, num_bands, start_band, poolID, nPools

#ifndef MPI
    recv_list(:) = 0
#else

    recv_list(:) = MPI_REQUEST_NULL
    dims(:) = screen_wvfn_returnWavefunctionDims( current_site%wvfn )

!    write(1000+myid,*) 'Running swl_postSiteRecvs'
!    write(1000+myid,'(A3,2(1x,I8))') '   ', dims(:) !size(current_site%wvfn%wvfn,1), size(current_site%wvfn%wvfn,2)
!    write(1000+myid,'(A3,8A9)') '   ', 'Npts', 'Start', 'Nbands', 'Sender', 'iKpts', 'iSpin', 'Tag', 'Site'
!    flush(1000+myid)
    
    nprocPerKpt = odf_nprocPerPool()
    nPools = odf_npool()
!    npts = size( current_site%wvfn%wvfn, 1 )
    npts = dims(1)
    ! Match the sender's skipped messages without referencing empty arrays.
    if( npts .eq. 0 ) return

    ! if we are splitting the wvfns and we don't have real-only/gamma-point routines
    iwvfn = 1
    if( params%isSplit .and. .not. params%isGamma ) iwvfn = 2

    i = 0
    j = 0
    do ispin = 1, params%nspin
      do ikpt = 1, params%nkpts
        i = i + 1

        ! Source ranks identify pools; sites reuse tags in posting order.
        itag = int( ( ( int( ispin - 1, I8 ) * int( params%nkpts, I8 ) + int( ikpt - 1, I8 ) ) &
                    / int( nPools, I8 ) ) * int( iwvfn, I8 ) )

        poolIndex = odf_getPoolIndex( ispin, ikpt )
        start_band = 1
        do poolID = 0, nprocPerKpt - 1
          j = j + 1
          num_bands = odf_getBandsForPoolID( poolID )
          targetID = odf_returnGlobalID( poolIndex, poolID )
      
!          write(1000+myid,'(A,8(1X,I8))') '   ', npts, start_band, num_bands, targetID, ikpt, ispin, itag, isite

          if( params%isSplit ) then
            call MPI_IRECV( current_site%wvfn%real_wvfn( 1, start_band, i ), npts*num_bands, &
                            MPI_DOUBLE_PRECISION, targetID, itag, comm, recv_list( j ), ierr )
            if( ierr .ne. 0 ) return

            ! only have imaginary components if NOT gamma-point/real-only
            if( .not. params%isGamma ) then
!              write(1000+myid,'(A,8(1X,I8))') '   ', npts, start_band, num_bands, targetID, ikpt, ispin, itag+1, isite
              j = j + 1
              call MPI_IRECV( current_site%wvfn%imag_wvfn( 1, start_band, i ), npts*num_bands, &
                              MPI_DOUBLE_PRECISION, targetID, itag+1, comm, recv_list( j ), ierr )
              if( ierr .ne. 0 ) return
            endif
          else
            call MPI_IRECV( current_site%wvfn%wvfn( 1, start_band, i ), npts*num_bands, & 
                            MPI_DOUBLE_COMPLEX, targetID, itag, comm, recv_list( j ), ierr )
            if( ierr .ne. 0 ) return
          endif
          start_band = start_band + num_bands

        enddo
      enddo
    enddo
!    flush(1000+myid)



#endif
  end subroutine swl_postSiteRecvs


  subroutine swl_convertAndSend( pinfo, ikpt, ispin, ngvecs, nbands, input_gvecs, input_uofg, &
                                 nsites, all_sites, natoms, all_atoms, ierr )
    use ocean_mpi, only : myid, comm, MPI_DOUBLE_COMPLEX, MPI_REQUEST_NULL, MPI_STATUSES_IGNORE, &
                          MPI_DOUBLE_PRECISION
    use screen_system, only : system_parameters, params, screen_system_returnKvec, &
                              physical_system, psys, screen_system_convertInterpolateOrder, &
                              screen_system_allAug
    use screen_sites, only : site
    use screen_grid, only : sgrid
    use screen_wavefunction, only : screen_wvfn, screen_wvfn_map_procID, screen_wvfn_singleKInit, &
                                    screen_wvfn_kill, screen_wvfn_returnWavefunctionDims
    use screen_paral, only : site_parallel_info, screen_paral_siteIndexID2procID
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop
    use screen_opf
    use ocean_dft_files, only : odf_npool

    type( site_parallel_info ), intent( in ) :: pinfo
    integer, intent( in ) :: ikpt, ispin, ngvecs, nbands, nsites, natoms
    integer, intent( in ) :: input_gvecs( 3, ngvecs )
    complex(DP), intent( in ) :: input_uofg( ngvecs, nbands )
    type( site ), intent( in ) :: all_sites( nsites ), all_atoms( natoms )
    integer, intent( inout ) :: ierr


!   I think it makes sense to just have two uofx here
!   we can pass around both the complex and the real, or even better
!   create a type here to pass around with the dimensions and an allocatable for both real and complex
    type(xHolder) :: uofx
!     complex(DP), allocatable :: uofx( :, :, :, : )
    type( screen_wvfn ), allocatable :: temp_wavefunctions(:)
    type( screen_wvfn ), allocatable :: atom_wavefunctions(:)
    complex(DP), allocatable :: BetaMatrix(:,:,:)
    real(DP) :: kpoints(3), qcart(3), fakeq(3)
!    integer :: uofxDims(3), boundaries(3,2)
    integer :: isite, j, isend, itag, destID, iwvfn, nthreads
    integer :: npts, nProcsPerPool, iproc, nbandChunk, iband, nbandUse, nPools
    integer :: pts_start, num_pts, band_start, num_band, kpts_start, num_kpts
    integer :: lmin, lmax, nproj, l, nprojSite, nprojMax, itarg
    integer, allocatable :: atomLookup(:,:,:)
    real(DP), allocatable :: atomVec(:,:,:,:), umklapp(:,:,:,:)
#ifdef MPI_F08
    type( MPI_DATATYPE ) :: newType
!    type( MPI_DATATYPE ), allocatable :: typeList(:,:)
    type( MPI_REQUEST ), allocatable :: send_list(:)
#else
    integer :: newType
!    integer, allocatable :: typeList(:,:)
    integer, allocatable :: send_list(:)
#endif
!$  integer, external :: omp_get_max_threads

    call screen_tk_start( "swl_convertAndSend" )

    call screen_tk_start( "swl_convertAndSend_Init" )
    kpoints = screen_system_returnKvec( params, ikpt )

    iwvfn = 1
    if( params%isSplit .and. .not. params%isGamma ) iwvfn = 2
    nPools = odf_npool()

    qcart(:) = 0.0_DP
    do j = 1, 3
      qcart( : ) = qcart( : ) + psys%bvecs( :, j ) * kpoints( j )
    enddo


    ! Should be array of screen_wvfn objects
    allocate( temp_wavefunctions( nsites ), STAT=ierr )
    if( ierr .ne. 0 ) return
    allocate( atom_wavefunctions( natoms ), STAT=ierr )
    if( ierr .ne. 0 ) return


    nprocsPerPool = pinfo%nprocs
    allocate( send_list( nsites * nprocsPerPool * iwvfn ), STAT=ierr ) !, typeList( 0:nprocsPerPool, nsites ) )
    if( ierr .ne. 0 ) return
    send_list(:) = MPI_REQUEST_NULL
    isend = 0


    call swl_checkConvert( input_gvecs, uofx%dims, ierr )
    if( ierr .ne. 0 ) return

    nbandChunk = 1
    if( uofx%dims(1) .gt. 0 ) then
      j = screen_system_convertInterpolateOrder() 
      ! First testing, force 1 so it chunks
!      nbandChunk = floor( 134217728_DP / & !This should be 2GB
      nbandChunk = floor( 74217728_DP / & !This should be 2GB
                      ( real( uofx%dims(1), DP ) * real( uofx%dims(2), DP ) & 
                       * real( uofx%dims(3), DP ) * real( j, DP )  ) ) 
      nbandChunk = max( nbandChunk, 1 )
      nthreads = 1
!$    nthreads = omp_get_max_threads()
      nbandChunk = nbandChunk * nthreads
      nbandChunk = min( nbandChunk, nbands )
      nbandChunk = max( nbandChunk, 1 )
    endif
#ifdef PRINTLOG
    write(1000+myid,'(A,4(1X,I0),L2)') '*** Convert and Send ***', ikpt, ispin, nbands, nbandChunk, params%isGamma
    flush(1000+myid)
#endif
!    flush(1000+myid)

!    call swl_allocateUofX( params%isGamma, nbands, uofx, ierr )
    call swl_allocateUofX( params%isGamma, nbandChunk, uofx, ierr )
    if( ierr .ne. 0 ) return

    call screen_tk_stop( "swl_convertAndSend_Init" )

    do isite = 1, nsites
      call screen_tk_start( "singleKInit" )
      call screen_wvfn_singleKInit( all_sites( isite )%grid, temp_wavefunctions( isite ), ierr, nbands )
      if( ierr .ne. 0 ) return
      call screen_tk_stop( "singleKInit" )
    enddo
    

    ! For valence augmentation or every-site augmentation, make phased projectors here
    ! call ocean_opf_fullGridInitAtK( uofx%dims, psys%avecs, qcart, ierr )

    
    if( screen_system_allAug() ) then
      nprojMax = 0
      do isite = 1, natoms
        call screen_tk_start( "singleKInit" )
        ! FIX THIS MEMORY HOG?
        call screen_wvfn_singleKInit( all_atoms( isite )%grid, atom_wavefunctions( isite ), ierr, nbands )
        if( ierr .ne. 0 ) return
        call screen_tk_stop( "singleKInit" )
        if( all_atoms( isite )%grid%npt .eq. 0 ) cycle

        itarg = 0
        nprojSite = 0
        call screen_opf_lbounds( all_atoms( isite )%info%z, lmin, lmax, ierr, itarg )
        if( ierr .ne. 0 ) then  ! If element isn't in zeelist, ignore and keep on going
          ierr = 0
          cycle
        endif
        do l = lmin, lmax
          call screen_opf_nprojForChannel( all_atoms(isite)%info%z, l, nproj, ierr, itarg )
          if( ierr .ne. 0 ) return
          nprojSite = nprojSite + nproj * ( 2*l + 1 )
        enddo
        if( nprojSite .gt. nprojMax ) nprojMax = nprojSite

      enddo
      allocate( betaMatrix( nprojMax, nbandChunk, natoms ), STAT=ierr )
      if( ierr .ne. 0 ) return
      allocate( atomLookup( uofx%dims(1), uofx%dims(2), uofx%dims(3) ), &
                atomVec( 3, uofx%dims(1), uofx%dims(2), uofx%dims(3) ), &
                umklapp( 3, uofx%dims(1), uofx%dims(2), uofx%dims(3) ), STAT=ierr )
      if( ierr .ne. 0 ) return
      atomLookup(:,:,:) = 0
      call swl_atomMap( uofx%dims, natoms, all_atoms, psys%avecs, atomLookup, atomVec, umklapp )
    else
      allocate( betaMatrix(0,0,0), atomLookup(0,0,0), atomVec(0,0,0,0), umklapp(0,0,0,0), STAT=ierr )
      if( ierr .ne. 0 ) return
    endif

    ! 1. preliminary OPF stuff
    ! 2. secondary temp_wavefunctions, only need single band for now
    ! 3. Need Inverse A matrixes per site (or assume diagonal for starts), do later regarless??
    ! 4. Need Beta for each atom, see notes

    do iband = 1, nbands, nbandChunk
      betaMatrix(:,:,:) = 0.0_DP

      nbandUse = min( nbandChunk, nbands - iband + 1 )
      uofx%isInitGrid = .false.

      call screen_tk_start( "swl_DoConvert" )
!      call swl_doConvert( nbands, ngvecs, input_gvecs, input_uofg, uofx, ierr )
      call swl_doConvert( nbandUse, ngvecs, input_gvecs, input_uofg(:,iband:), uofx, ierr )
      if( ierr .ne. 0 ) return
      call screen_tk_stop( "swl_DoConvert" )

      ! For valence augmentation or every-site augmentation, make augmentation here
      ! Alternate approaches
      ! 1. use FFT grid
      ! 2. use a second set of sites, one per atom, custom made to match the OPFs
      !   a. but would still need to project onto the FFT grid

      ! 1. do_project, but with atom sites and temp wave functions
      ! 2. do modified aug, saving
      if( screen_system_allAug() ) then
!        do iiband = iband, iband + nbandUse - 1
          do isite = 1, natoms

            npts = all_atoms( isite )%grid%Npt
            if( npts .eq. 0 ) cycle

            fakeq(:) = qcart(:)
            call screen_tk_start( "swl_DoProject" )
            call swl_DoProject( ngvecs, npts, nbandUse, 1, input_uofg(:,iband:), input_gvecs, &
                                psys%bvecs, psys%avecs, fakeq, &
                                all_atoms( isite )%grid%posn, uofx, atom_wavefunctions( isite ), ierr )
            if( ierr .ne. 0 ) return
            call screen_tk_stop( "swl_DoProject" )

            call swl_DoAugOverlap( all_atoms( isite ), npts, nbandUse, atom_wavefunctions( isite ), & 
                                   betaMatrix(:,:,isite), ierr, ikpt )
            if( ierr .ne. 0 ) return
          enddo
!        enddo
    
            fakeq(:) = qcart(:)
        call swl_AugUofX( nbandUse, natoms, all_atoms, betaMatrix, atomLookup, atomVec, umklapp, uofx, &
                          psys%avecs, fakeq, ierr )
        if( ierr .ne. 0 ) return
      endif
      uofx%isInitGrid = .false.
      
    
      do isite = 1, nsites
  !      call screen_tk_start( "singleKInit" )
  !      call screen_wvfn_singleKInit( all_sites( isite )%grid, temp_wavefunctions( isite ), ierr )
  !      if( ierr .ne. 0 ) return
  !      call screen_tk_stop( "singleKInit" )

!        write(1000+myid,'(A,4(1X,I8))') '   Site:', isite, & 
!                                        screen_wvfn_returnWavefunctionDims( temp_wavefunctions( isite )), nbands
!        flush(1000+myid)

        npts = all_sites( isite )%grid%Npt

        call screen_tk_start( "swl_DoProject" )
        ! For this site project from u(G)/u(x) to u( r ), the atom-centered basis we use for screening
  !      call swl_DoProject( ngvecs, npts, nbands, input_uofg, input_gvecs, psys%bvecs, qcart, & 
        call swl_DoProject( ngvecs, npts, nbandUse, iband, input_uofg(:,iband:), input_gvecs, & 
                            psys%bvecs, psys%avecs, qcart, & 
                            all_sites( isite )%grid%posn, uofx, temp_wavefunctions( isite ), ierr )
        if( ierr .ne. 0 ) return
        call screen_tk_stop( "swl_DoProject" )


        ! augment atoms here, requires exp[ i k r ] phase
        ! have beta matrix(:,site, bands) 
          ! 1. Flip sites, bands for beta
          ! 2. use integer math to segment the cell by the largest augmentation radius
          ! 3. Loop over all r in site
          !   4. 
!        call swl_DoAugAll( nbandUse, iband, psys%avecs, qcart, betaMatrix, &
!                           natoms, all_atoms, all_sites( isite )%grid, temp_wavefunctions( isite ), ierr )
      enddo
    enddo

    deallocate( betaMatrix, atomLookup, atomVec, umklapp )

    call swl_cleanUofX( uofx )

    do isite = 1, nsites
!      write(1000+myid,'(A,4(1X,I8))') '   Site:', isite, &
!                                      screen_wvfn_returnWavefunctionDims( temp_wavefunctions( isite )), nbands
!      flush(1000+myid)

      call screen_tk_start( "swl_DoAugment" )
      ! Augment using the OPFs to give the all-electron character
      call swl_DoAugment_2( all_sites( isite ), npts, nbands, ikpt, temp_wavefunctions( isite ), ierr )
      if( ierr .ne. 0 ) return
      call screen_tk_stop( "swl_DoAugment" )
  
      call screen_tk_start( "swl_convertAndSend_Send" )
      ! Source ranks identify pools; sites reuse tags in posting order.
      itag = int( ( ( int( ispin - 1, I8 ) * int( params%nkpts, I8 ) + int( ikpt - 1, I8 ) ) &
                  / int( nPools, I8 ) ) * int( iwvfn, I8 ) )
      do iproc = 0, nprocsPerPool - 1
        isend = isend + 1
        destID = screen_paral_siteIndexID2procID( pinfo, isite, iproc )

        call screen_wvfn_map_procID( destID, isite, pinfo, all_sites( isite )%grid, &
                                     pts_start, num_pts, band_start, num_band, kpts_start, num_kpts )

        if( params%isSplit ) then
          call MPI_TYPE_VECTOR( nbands, num_pts, npts, MPI_DOUBLE_PRECISION, newType, ierr )
        else
          call MPI_TYPE_VECTOR( nbands, num_pts, npts, MPI_DOUBLE_COMPLEX, newType, ierr )
        endif
        if( ierr .ne. 0 ) return
        call MPI_TYPE_COMMIT( newType, ierr )
        if( ierr .ne. 0 ) return

!          write(1000+myid,'(A,7(A9))') '   Send converted:', 'DestID', 'Tag', 'P-start', 'P-num', &
!                                       'B-start', 'B-num', 'Site'
!          write(1000+myid,'(A,7(1X,I8))') '   Send converted:', destID, itag, pts_start, num_pts,  &
!                                          band_start, nbands, isite
!        flush(1000+myid)
        if( num_pts .gt. 0 ) then
          if( params%isSplit ) then
            call MPI_ISEND( temp_wavefunctions(isite)%real_wvfn( pts_start, band_start, 1 ), 1, &
                            newType, destID, itag, comm, send_list( isend ), ierr )
            if( ierr .ne. 0 ) return
            ! only have imaginary components if NOT gamma-point/real-only
            if( .not. params%isGamma ) then
!              write(1000+myid,'(A,7(1X,I8))') '   Send converted:', destID, itag+1, pts_start, num_pts,  &
!                                              band_start, nbands, isite
!              flush(1000+myid)
              isend = isend + 1
              call MPI_ISEND( temp_wavefunctions(isite)%imag_wvfn( pts_start, band_start, 1 ), 1, &
                              newType, destID, itag+1, comm, send_list( isend ), ierr )
              if( ierr .ne. 0 ) return
            endif
          else
!          call MPI_ISEND( temp_wavefunctions(isite)%wvfn( pts_start, band_start, 1 ), num_pts * num_band, &
!                          MPI_DOUBLE_COMPLEX, destID, itag, comm, send_list( isend ), ierr )
            call MPI_ISEND( temp_wavefunctions(isite)%wvfn( pts_start, band_start, 1 ), 1, &
                            newType, destID, itag, comm, send_list( isend ), ierr )
            if( ierr .ne. 0 ) return
          endif
        else
!          write(6,*) 'Empty!', ikpt, ispin, iproc
          send_list( isend ) = MPI_REQUEST_NULL
!          ierr = -1
!          return
        endif
        call MPI_TYPE_FREE( newType, ierr )
        if( ierr .ne. 0 ) return

        if( mod( iproc + 1, 16 ) .eq. 0 ) then
#ifdef PRINTLOG
          write(1000+myid, '(A,2(1X,I8))' ) 'Triggered intermediate send', iproc, isite
#endif
          call MPI_WAITALL( 16, send_list( isend-15 ), MPI_STATUSES_IGNORE, ierr )
          if( ierr .ne. 0 ) return
        endif

      enddo
    enddo
    call screen_tk_stop( "swl_convertAndSend_Send" )

    call screen_tk_start( "swl_convertAndSend_Wait" )
    call MPI_WAITALL( nsites * nprocsPerPool * iwvfn, send_list, MPI_STATUSES_IGNORE, ierr )
    if( ierr .ne. 0 ) return
    call screen_tk_stop( "swl_convertAndSend_Wait" )


!    call swl_cleanUofX( uofx )

    call screen_tk_start( "screen_wvfn_kill" )
    do isite = 1, nsites
      call screen_wvfn_kill( temp_wavefunctions( isite ) )
    enddo
    call screen_tk_stop( "screen_wvfn_kill" )

    deallocate( temp_wavefunctions, send_list )


    call screen_tk_stop( "swl_convertAndSend" )
  end subroutine swl_convertAndSend

  subroutine swl_DoAugment( isite, npts, nbands, iq, wavefunctions, ierr )
    use screen_system, only : screen_system_doAugment
    use screen_sites, only : site
    use screen_opf

    type( site ), intent( in ) :: isite
    integer, intent( in ) :: npts, nbands, iq
    complex(DP), intent( inout ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr

    complex(DP), allocatable :: Ylm( :, : ), chg( : ), phi( : ), fit( : ), s( : )
    real(DP), allocatable, dimension(:,:) :: psproj, aeproj, amat
    real(DP), allocatable :: prefs(:)

    complex(DP) :: c

    integer :: l, m, lmin, lmax, itarg, nproj, maxNproj, ncutoff
    integer :: i, j, k, il, totLM, ib

#ifdef DEBUG
    character(len=64) :: formatting, fnam
#endif

    if( .not. screen_system_doAugment() ) return

    ! gather projector information
    call screen_opf_lbounds( isite%info%z, lmin, lmax, ierr, itarg )
    if( ierr .ne. 0 ) return

    ! Currently only will attempt to do projection using the first radial grid!!
    !TODO fix this to allow multi grids augmentation
    call screen_opf_getNCutoff( isite%info%z, ncutoff, isite%grid%rgrid(1)%rad, ierr, itarg )
    if( ierr .ne. 0 ) return

    call screen_opf_maxNproj( isite%info%z, maxNproj, ierr, itarg )
    if( ierr .ne. 0 ) return

    totLM = ( lmax + 1 ) ** 2

    !TODO, same as above, only works for 1 grid subset
    allocate( Ylm( isite%grid%agrid(1)%nang, totLM ), phi( ncutoff ), chg( ncutoff ), fit( ncutoff ) )

    allocate( prefs(0:1000) )
    call getprefs( prefs )
    il = 0
    do l = lmin, lmax
      do m = -l, l
        il = il + 1
        do j = 1, isite%grid%agrid(1)%nang

          call ylmeval( l, m, isite%grid%agrid(1)%angles(1,j), isite%grid%agrid(1)%angles(2,j), &
                        isite%grid%agrid(1)%angles(3,j), ylm(j,il), prefs )
        enddo
      enddo
    enddo
    deallocate( prefs )


    do ib = 1, nbands
      il = 0
      do l = lmin, lmax
        ! grab projectors and amat for this l

        call screen_opf_nprojForChannel( isite%info%z, l, nproj, ierr, itarg )
        if( ierr .ne. 0 ) return

        allocate( psproj( ncutoff, nproj ), aeproj( ncutoff, nproj ), amat( nproj, nproj ), s( nproj ) )

        call screen_opf_AltInterpProjs( isite%info%z, l, isite%grid%rgrid(1)%rad, psproj, aeproj, ierr, itarg )
        if( ierr .ne. 0 ) return

        call screen_opf_makeAMat( nproj, ncutoff, isite%grid%rgrid(1)%rad, isite%grid%rgrid(1)%drad, & 
                                  psproj, amat, ierr )
        if( ierr .ne. 0 ) return

        do m = -l, l
          il = il + 1
          
          phi( : ) = 0.0_DP
          k = 0
          do i = 1, ncutoff
            do j = 1, isite%grid%agrid(1)%nang
              k = k + 1
              !TODO This should be hoisted up above to make a new matrix of Weights*Conjg(Ylm)
              phi( i ) = phi( i )+ isite%grid%agrid(1)%weights( j ) * conjg( Ylm( j, il ) ) * wavefunctions( k, ib )
            enddo
          enddo

          s(:) = 0.0_DP
          do j = 1, nproj
            do k = 1, ncutoff
              s(j) = s(j) + isite%grid%rgrid(1)%drad( k ) * isite%grid%rgrid(1)%rad( k ) ** 2 &
                          * psproj( k, j ) * phi( k )
            enddo
          enddo

          fit( : ) = 0.0_dp
          chg( : ) = 0.0_dp

          do j = 1, nproj
            c = 0.0_DP
            do k = 1, nproj
              c = c + amat( j, k ) * s( k )
            enddo
            
            fit( : ) = fit( : ) + c * psproj( :, j )
            chg( : ) = chg( : ) + c * ( aeproj( :, j ) - psproj( :, j ) )
          enddo

          k = 0
          do i = 1, ncutoff
            do j = 1, isite%grid%agrid(1)%nang
              k = k + 1
              wavefunctions( k, ib ) = wavefunctions( k, ib ) + chg( i ) * ylm( j, il )
            enddo
          enddo

#ifdef DEBUGFULL          
          write ( fnam, '(1a4,2i5.5,1i2.2)' ) '.aug', iq, ib, 10 * l + ( m + l )
          open( unit=99, file=fnam, form='formatted', status='unknown' )
          rewind 99
          write(formatting, '("(A,"I0"(F20.10))")' ) nproj
          write( 99, formatting ) '#', real(s( : ), DP)
          write( 99, formatting ) '#', aimag(s( : ))
          do k = 1, nproj
            write( 99, formatting ) '#', amat( :, k )
          enddo
          do k = 1, ncutoff
            write ( 99, '(7(E20.12))' ) isite%grid%rgrid(1)%rad( k ), fit( k ) , phi(k ), chg( k )
          enddo
          close( 99 )
          if( iq .eq. 1 .and. ib .eq. 100 .and. l .eq. 0 ) then
            write(6,*) '!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!'
          endif
#endif


        enddo ! m
        deallocate( psproj, aeproj, amat, s )
      enddo ! l
    enddo

    deallocate( ylm, phi, chg, fit )

  end subroutine swl_DoAugment

  subroutine swl_DoAugment_2( isite, npts, nbands, iq, wavefunctions, ierr )
    use screen_system, only : screen_system_doAugment
    use screen_sites, only : site
    use screen_opf
    use screen_wavefunction, only : screen_wvfn
#ifdef DEBUG
    use ocean_mpi, only : myid, root
#endif

    type( site ), intent( in ) :: isite
    integer, intent( in ) :: npts, nbands, iq
!    complex(DP), intent( inout ) :: wavefunctions( npts, nbands )
    type( screen_wvfn ), intent( inout ) :: wavefunctions
    integer, intent( inout ) :: ierr

!    complex(DP), allocatable, dimension( :, : ) :: waveByLM, Delta, Ylm, Smat, Cmat, TCmat, weightedYlmStar, fit
!    complex(DP), allocatable :: su(:)
    real(DP), allocatable, dimension( :, :, : ) :: psproj, diffproj, amat, psproj_hold
!    real(DP), allocatable :: prefs(:)

    complex(DP), parameter :: zone = 1.0_DP
    complex(DP), parameter :: zero = 0.0_DP
    
    integer :: l, lmin, lmax, itarg, nproj, maxNproj, ncutoff
    integer :: i, j, totLM

#ifdef DEBUG
    character(len=64) :: formatting, filnam
#endif

    if( .not. screen_system_doAugment() ) return
!    write(6,*) 'Start Augment'

    ! gather projector information
    call screen_opf_lbounds( isite%info%z, lmin, lmax, ierr, itarg )
    if( ierr .ne. 0 ) return

    !TODO fix so we can run with more than the first grid
    ! right now requires that the first set of radial/angular points have a radius that covers 
    ! the augmentation radius
    call screen_opf_getNCutoff( isite%info%z, ncutoff, isite%grid%rgrid(1)%rad, ierr, itarg )
    if( ierr .ne. 0 ) return

    call screen_opf_maxNproj( isite%info%z, maxNproj, ierr, itarg )
    if( ierr .ne. 0 ) return

    totLM = ( lmax + 1 ) ** 2
    
    ! allocate space and carry out preliminary projector prep
!    allocate( ylm( isite%grid%nang, totLM ), waveByLM( ncutoff, totLM ), Delta( totLM, ncutoff ), &
!              weightedYlmStar( isite%grid%nang, totLM ), fit( ncutoff, totLM ), su( totLM ) )
    
    allocate( psproj( ncutoff, maxnproj, lmin:lmax ), diffproj( ncutoff, maxnproj, lmin:lmax ), &
              amat( maxnproj, maxnproj, lmin:lmax ), psproj_hold( ncutoff, maxnproj, lmin:lmax ), stat=ierr )
    if( ierr .ne. 0 ) return
    psproj = 0.0_DP
    psproj_hold = 0.0_DP

    do l = lmin, lmax
      call screen_opf_nprojForChannel( isite%info%z, l, nproj, ierr, itarg )
      if( ierr .ne. 0 ) return

      call screen_opf_interpProjs( isite%info%z, l, isite%grid%rgrid(1)%rad, psproj(:,:,l), &
                                   diffproj(:,:,l), ierr, itarg )
      if( ierr .ne. 0 ) return

      call screen_opf_makeAMat( nproj, ncutoff, isite%grid%rgrid(1)%rad, isite%grid%rgrid(1)%drad, &
                                psproj(:,:,l), amat(:,:,l), ierr )
      if( ierr .ne. 0 ) return

      ! precompute r^2 dr on the ps projector
      do i = 1, nproj
        do j = 1, ncutoff
          psproj_hold( j, i, l ) = psproj( j, i, l )
          psproj( j, i, l ) = psproj( j, i, l ) * isite%grid%rgrid(1)%rad( j ) ** 2 * isite%grid%rgrid(1)%drad( j )
        enddo
      enddo

#ifdef DEBUGFULL
      if( myid .eq. root ) then
        write(filnam, '(A,I2.2,I1.1)' ) 'amat.', isite%info%z, l
        write(formatting, '("("I0"(F20.10))")' ) nproj
        open(unit=99,file=filnam) 
        rewind( 99 )
        do i = 1, nproj
          write( 99, formatting ) amat( 1 : nproj, i, l )
        enddo
        close( 99 )
      endif
#endif

    enddo  

    if( wavefunctions%isSplit ) then
      if( wavefunctions%isGamma ) then
        call FinishAugment_Split( isite, npts, nbands, iq, ncutoff, maxnproj, lmin, lmax, &
                                  psproj, diffProj, psProj_hold, aMat, & 
                                  wavefunctions%real_wvfn(:,:,1), ierr )
      else
        call FinishAugment_Split( isite, npts, nbands, iq, ncutoff, maxnproj, lmin, lmax, &
                                  psproj, diffProj, psProj_hold, aMat, & 
                                  wavefunctions%real_wvfn(:,:,1), ierr, wavefunctions%imag_wvfn(:,:,1) )
      endif
    else
      call FinishAugment( isite, npts, nbands, iq, ncutoff, maxnproj, lmin, lmax, &
                          psproj, diffProj, psProj_hold, aMat, wavefunctions%wvfn(:,:,1), ierr )
    endif

    deallocate( psproj, diffproj, amat, psProj_hold )

  end subroutine swl_DoAugment_2

#if 0
  subroutine swl_DoAugment_offSite( isite, npts, nbands, iq, wavefunctions, natoms, all_atoms, avecs, ierr )
    use screen_system, only : screen_system_allaug
    use screen_sites, only : site
    use screen_opf
    use screen_wavefunction, only : screen_wvfn
    use ocean_mpi, only : myid, root

    type( site ), intent( in ) :: isite, all_atoms( natoms )  ! using this for the atom list is a hack
    ! should be replaced
    integer, intent( in ) :: npts, nbands, iq, natoms
    type( screen_wvfn ), intent( inout ) :: wavefunctions
    real( DP ), intent( in ) :: avecs(3,3)
    integer, intent( inout ) :: ierr


    real(DP), allocatable :: psproj, diffproj

    real(DP) :: maxDist, dist, temp_atom(3)
    integer :: iatom, iz, iy, ix, ipt
    integer :: itarg, lmin, lmax, nproj

    if( not. screen_system_allaug() ) return

    itarg = 0
    
    do iatom = 1, natoms
      ! This tests if we do augmentation for this atom type
      if( all_atoms( iatom )%grid%npt .eq. 0 ) cycle

      ! Only include atoms that are fully contained within grid
      maxDist = isite%grid%rmax - 2.0_DP * all_atoms( iatom )%grid%rmax


      call screen_opf_lbounds( isite%info%z, lmin, lmax, ierr, itarg )
      if( ierr .ne. 0 ) return


      !JTV make more robust at some point
      do iz = -2, 2
        do iy = -2, 2
          do ix = -2, 2
      
            temp_atom(:) = all_atoms( iatom )%grid%center + avecs(:,1)*real(ix,DP) &
                         + avecs(:,2)*real(iy,DP) + avecs(:,3)*real(iz,DP)

            dist = sqrt( (temp_atom(1)-isite%grid%center(1))**2 + (temp_atom(2)-isite%grid%center(2))**2 
                        + (temp_atom(3)-isite%grid%center(3))**2 )

            if( dist .lt. maxDist ) then

              do l = lmin, lmax
                call screen_opf_nprojForChannel( isite%info%z, l, nproj, ierr, itarg )
                if( ierr .ne. 0 ) return

                allocate( psproj( isite%grid%npts, nproj*( 2*l + 1 ) ), &
                        diffproj( isite%grid%npts, nproj*( 2*l + 1 ) ), &
                            amat( nproj*( 2*l + 1 ), nproj*( 2*l + 1 ) ), &
                            delta( nproj ), psout( nproj ) )

                psproj( :, : ) = 0.0_DP
                diffproj( :, : ) = 0.0_DP

                ipt = 0
                do inter = 1, isite%grid%ninter
                  if( isite%grid%rgrid( inter )%rmax .lt. ( dist - all_atoms( iatom )%grid%rmax ) ) then
                    ipt = ipt + isite%grid%rgrid( inter )%nr*isite%grid%agrid( inter )%nang 
                    cycle
                  endif
                  if( isite%grid%rgrid( inter )%rmin .gt. ( dist + all_atoms( iatom )%grid%rmax ) ) exit

                  allocate( theta( isite%grid%agrid( inter )%nang ), &
                              phi( isite%grid%agrid( inter )%nang ) )
                  do iang = 1, isite%grid%agrid( inter )%nang
                    theta( iang ) = acos( isite%grid%agrid( inter )%angles(3,iang) )
                    phi( iang ) = atan2( isite%grid%agrid( inter )%angles(2,iang), &
                                         isite%grid%agrid( inter )%angles(1,iang) )
                  enddo
                  deltaAng = 2.0_DP / real( isite%grid%agrid( inter )%nang, DP )

                  do ir = 1, isite%grid%rgrid( inter )%nr
                    if( isite%grid%rgrid( inter )%rad(ir) + isite%grid%rgrid( inter )%dr & 
                        .lt. ( dist - all_atoms( iatom )%grid%rmax ) ) then
                      ipt = ipt + isite%grid%agrid( inter )%nang
                      cycle
                    endif
                    if( if( isite%grid%rgrid( inter )%rad(ir) - isite%grid%rgrid( inter )%dr & 
                        .gt. ( dist + all_atoms( iatom )%grid%rmax ) ) exit
                    do iang = 1, isite%grid%agrid( inter )%nang
                      ipt = ipt + 1
                      tempPosn(:) = isite%grid%posn(:,ipt)
                      vec(:) = temp_atom(:) - tempPosn(:)
                      vecLength = sqrt( vec(1)**2 + vec(2)**2 + vec(3)**3 )
                      call screen_opf_interpSingleDelta( all_atoms( iatom )%info%z, l, vecLength, &
                                                         delta, ierr, itarg, psout )
                      do m = -l, l
                        call ylmeval( l, m, vec(1), vec(2), vec(3), ylm, pr
                    enddo
              

          enddo
        enddo
      enddo
    enddo
#endif


  subroutine FinishAugment( isite, npts, nbands, iq, ncutoff, maxnproj, lmin, lmax, &
                            psproj, diffProj, psProj_hold, aMat, wavefunctions, ierr, beta, doAug_ )
    use screen_sites, only : site
    use screen_opf

    type( site ), intent( in ) :: isite
    integer, intent( in ) :: npts, nbands, iq, ncutoff, maxnproj, lmin, lmax
    real(DP), intent( in ), dimension( ncutoff, maxnproj, lmin:lmax ) :: psproj, diffproj, psProj_hold
    real(DP), intent( in ), dimension( maxnproj, maxnproj, lmin:lmax ) :: aMat
    complex(DP), intent( inout ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr
    complex(DP), intent( inout ), optional :: beta(:,:)
    logical, intent( in ), optional :: doAug_

    complex(DP), allocatable, dimension( :, : ) :: waveByLM, Delta, Ylm, Smat, Cmat, TCmat, weightedYlmStar, fit
    complex(DP), allocatable :: su(:)
    real(DP), allocatable :: prefs(:)

    complex(DP), parameter :: zone = 1.0_DP
    complex(DP), parameter :: zero = 0.0_DP

    integer :: l, m, itarg, nproj, totLM
    integer :: i, j, k, il, nl, ib, ibeta

    logical :: saveBeta
    logical :: doAug

#ifdef DEBUG
    real(DP), allocatable :: tmpForWrite(:)
    character(len=64) :: fnam, formatting
#endif

    saveBeta = .false.
    doAug = .true.
    if( present( beta ) ) saveBeta = .true.
    if( present(doAug_ ) ) doAug = doAug_

    totLM = ( lmax + 1 ) ** 2
    
    ! allocate space and carry out preliminary projector prep
    allocate( ylm( isite%grid%agrid(1)%nang, totLM ), waveByLM( ncutoff, totLM ), Delta( totLM, ncutoff ), &
              weightedYlmStar( isite%grid%agrid(1)%nang, totLM ), fit( ncutoff, totLM ), su( totLM ), STAT=ierr )
    if( ierr .ne. 0 ) return

    ! prep Ylm's
!    write(6,*) 'YLM'
    allocate( prefs(0:1000), STAT=ierr )
    if( ierr .ne. 0 ) return
    call getprefs( prefs )
    il = 0
    do l = lmin, lmax
      do m = -l, l
        il = il + 1
        do j = 1, isite%grid%agrid(1)%nang
          
          call ylmeval( l, m, isite%grid%agrid(1)%angles(1,j), isite%grid%agrid(1)%angles(2,j), & 
                        isite%grid%agrid(1)%angles(3,j), ylm(j,il), prefs )
          weightedYlmStar( j, il ) = isite%grid%agrid(1)%weights(j) * conjg( ylm(j,il) )
        enddo
      enddo
    enddo
    deallocate( prefs )
    

    ! loop over bands
    do ib = 1, nbands
      ibeta = 0
!      write( 6, * ) ib
!      call ZGEMM( 'T', 'N', ncutoff, totLM, isite%grid%nang, zone, wavefunctions( :, ib ), &
!                  isite%grid%nang, weightedYlmStar, isite%grid%nang, zero, waveByLM, ncutoff )
      waveByLM = 0.0_DP
      il = 0
      do l = lmin, lmax
        do m = -l, l
          il = il + 1
          k = 0
          do i = 1, ncutoff
            do j = 1, isite%grid%agrid(1)%nang
              k = k + 1
              waveByLM( i, il ) = waveByLM( i, il ) & 
                                + wavefunctions( k, ib ) * conjg( ylm( j, il ) ) * isite%grid%agrid(1)%weights(j)
            enddo
          enddo
        enddo
      enddo


      su = 0.0_DP
      Delta = 0.0_DP
      fit = 0.0_DP
      il = 1
      do l = lmin, lmax
        call screen_opf_nprojForChannel( isite%info%z, l, nproj, ierr, itarg )
        if( ierr .ne. 0 ) return

!       ! Have mixed real/complex which isn't compatible with BLAS
!        nl = 2*l + 1
!        call ZGEMM( 'T', 'N', nproj, nl, ncutoff, zone, psproj(:,:,l), ncutoff, & 
!                    waveByLM(:,il), ncutoff, zero, Smat, nproj )


        nl = il + 2*l ! no plus 1 because we are adding, ie l=0 we go from 1 to 1, l=1 we go from 2 to 4 (inclusive)
!        write(6,*) l, il, nl
        allocate( Smat( nproj, il:nl ), Cmat( nproj, il:nl ), TCmat( il:nl, nproj ), STAT=ierr )
        if( ierr .ne. 0 ) return
        do i = il, nl
          do j = 1, nproj
!            Smat( j, i ) = dot_product( psproj(1:ncutoff,j,l), waveByLM(1:ncutoff,i) )
            Smat( j, i ) = sum( psproj(1:ncutoff,j,l) * waveByLM(1:ncutoff,i) )
          enddo
        enddo
    
        ! still have mixed real/complex
        Cmat(:,:) = 0.0d0
        do i = il, nl
          do j = 1, nproj
            do k = 1, nproj
              Cmat( k, i ) = Cmat( k, i ) + aMat( k, j, l ) * Smat( j, i )
            enddo
          enddo
        enddo

        if( saveBeta ) then
          do i = il, nl
            do k = 1, nproj
              ibeta = ibeta + 1
              beta( ibeta, ib ) = Cmat( k, i )
              Smat( k, i ) = beta( ibeta, ib )
            enddo
          enddo
        endif

!        ! The conjg is becuase we originially took the star of the wavefunctions and not Ylm
!        TCmat(:,:) = conjg( transpose( Cmat ) )
!        TCmat(:,:) = transpose( Cmat )

        if( doAug ) then
          ! last time for mixed real/complex
          do j = 1, nproj
            do k = 1, ncutoff
              do i = il, nl
  !              Delta( i, k ) = Delta( i, k ) + TCmat( i, j ) * diffProj( k, j, l )
                Delta( i, k ) = Delta( i, k ) + Cmat( j, i ) * diffProj( k, j, l )
                fit( k, i ) = fit( k, i ) + Cmat( j, i ) * psProj_hold( k, j, l )
              enddo
            enddo
          enddo
        endif

#if 0
        do i = il, nl
          do k = 1, nproj
            do j = 1, nproj
              su( i ) = su( i ) + conjg(Cmat( j, i )) * amat( j, k, l ) * Cmat( k, i )
            enddo
          enddo
        enddo
#endif
            
#ifdef DEBUGFULL
        write(formatting, '("(I5,X,I3,"I0"(F20.10))")' ) 2*nproj
        do i = il, nl
        write(5000+iq, formatting ) ib, i, Cmat( :, i )
        write(5000+iq, formatting ) ib, i, Smat( :, i )
        enddo
#endif

        deallocate( Smat, Cmat, TCmat )


        ! Here we add back on the 1 for (2l+1)
        il = nl + 1
      enddo ! l

#ifdef DEBUGFULL
      i = 0
      allocate(tmpForWrite(nproj), STAT=ierr )
      if( ierr .ne. 0 ) return
      do l = lmin, lmax
        do m = -l, l
          i = i + 1
          write ( fnam, '(1a4,2i5.5,1i2.2)' ) '.aug', iq, ib, 10 * l + ( m + l )
          open( unit=99, file=fnam, form='formatted', status='unknown' )
          rewind 99
!          write ( 99, '(A1,X,16(E20.12))' ) '#', su(:)
          write(formatting, '("("I0"(F20.10))")' ) 5+nproj
          do k = 1, ncutoff
            tmpForWrite(:) = psProj_hold( k, :, l )
            write ( 99, formatting ) isite%grid%rgrid(1)%rad( k ), fit( k, i ) , waveByLM(k,i), tmpForWrite(:)
!            write ( 99, formatting ) isite%grid%rgrid(1)%rad( k ), fit( k, i ) , waveByLM(k,i), psProj_hold( k, :, l )
!            write ( 99, '(5(E20.12))' ) isite%grid%rad( k ), fit( k, i ) , waveByLM(k,i)
          enddo
          close( 99 )
        enddo
      enddo
      deallocate(tmpForWrite)
#endif

      ! now augment
!      call ZGEMM( 'N', 'N', isite%grid%nang, ncutoff, totLM, zone, ylm, isite%grid%nang, &
!                  Delta, totLM, zone, wavefunctions(:,ib), isite%grid%nang )
      if( doAug ) then
        il = 0
        do l = lmin, lmax
          do m = -l, l
            il = il + 1
            k = 0
            do i = 1, ncutoff
              do j = 1, isite%grid%agrid(1)%nang
                k = k + 1
                wavefunctions( k, ib ) = wavefunctions( k, ib ) + Delta( il, i ) * ylm( j, il )
              enddo
            enddo
          enddo
        enddo
      endif
    enddo

!    deallocate( psproj, diffproj, amat, su )
    deallocate( Delta, waveByLM, ylm, weightedYlmStar, su )

!    write(6,*) 'Augment done'

  end subroutine FinishAugment


  subroutine FinishAugment_Split( isite, npts, nbands, iq, ncutoff, maxnproj, lmin, lmax, &
                            psproj, diffProj, psProj_hold, aMat, wavefunctions, ierr, imag_wvfn, &
                            beta, doAug_ )
    use screen_sites, only : site
    use screen_opf

    type( site ), intent( in ) :: isite
    integer, intent( in ) :: npts, nbands, iq, ncutoff, maxnproj, lmin, lmax
    real(DP), intent( in ), dimension( ncutoff, maxnproj, lmin:lmax ) :: psproj, diffproj, psProj_hold
    real(DP), intent( in ), dimension( maxnproj, maxnproj, lmin:lmax ) :: aMat
    real(DP), intent( inout ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr
    real(DP), intent( inout ), optional :: imag_wvfn( npts, nbands )
    complex(DP), intent( inout ), optional :: beta(:,:)
    logical, intent( in ), optional :: doAug_

    real(DP), allocatable, dimension( :, : ) :: waveByLM, Delta, Ylm, imag_waveByLM, imag_Delta
    real(DP), allocatable, dimension( :, : ) :: Smat, Cmat, imag_Smat, imag_Cmat, weightedYlmStar
!    real(DP), allocatable :: prefs(:)

    real(DP), parameter :: zone = 1.0_DP
    real(DP), parameter :: zero = 0.0_DP

    integer :: l, m, itarg, nproj, totLM
    integer :: i, j, k, il, nl, ib, ibeta

    logical :: saveBeta
    logical :: doAug

    saveBeta = .false.
    doAug = .true.
    if( present( beta ) ) saveBeta = .true.
    if( present(doAug_ ) ) doAug = doAug_

    ibeta = 0
    totLM = ( lmax + 1 ) ** 2

    ! allocate space and carry out preliminary projector prep
    allocate( ylm( isite%grid%agrid(1)%nang, totLM ), waveByLM( ncutoff, totLM ), Delta( totLM, ncutoff ), &
              weightedYlmStar( isite%grid%agrid(1)%nang, totLM ), STAT=ierr ) !fit( ncutoff, totLM ), STAT=ierr )
    if( ierr .ne. 0 ) return

    if( present( imag_wvfn ) ) then
      allocate( imag_waveByLM( ncutoff, totLM ), imag_Delta( totLM, ncutoff ), STAT=ierr )
      if( ierr .ne. 0 ) return
    endif

    ! prep Ylm's
!    write(6,*) 'YLM'
!    allocate( prefs(0:1000) )
!    call getprefs( prefs )
    il = 0
    do l = lmin, lmax
      do m = -l, l
        il = il + 1
        do j = 1, isite%grid%agrid(1)%nang

          call real_ylmeval( l, m, isite%grid%agrid(1)%angles(1,j), isite%grid%agrid(1)%angles(2,j), &
                             isite%grid%agrid(1)%angles(3,j), ylm(j,il) )
          weightedYlmStar( j, il ) = isite%grid%agrid(1)%weights(j) * ylm(j,il)
          if( ylm(j, il ) .ne. ylm( j, il ) ) then
            write(6,*) 'YLM gives NAN'
            ierr = 1
            return
          endif
        enddo
      enddo
    enddo
!    deallocate( prefs )



    ! loop over bands
    do ib = 1, nbands
!      write( 6, * ) ib
!      call ZGEMM( 'T', 'N', ncutoff, totLM, isite%grid%nang, zone, wavefunctions( :, ib ), &
!                  isite%grid%nang, weightedYlmStar, isite%grid%nang, zero, waveByLM, ncutoff )
      waveByLM = 0.0_DP
      il = 0
      do l = lmin, lmax
        do m = -l, l
          il = il + 1
          k = 0
          do i = 1, ncutoff
            do j = 1, isite%grid%agrid(1)%nang
              k = k + 1
              waveByLM( i, il ) = waveByLM( i, il ) &
                                + wavefunctions( k, ib ) * ylm( j, il ) * isite%grid%agrid(1)%weights(j)
            enddo
          enddo
        enddo
      enddo

      if( present( imag_wvfn ) ) then
        imag_waveByLM = 0.0_DP
        il = 0
        do l = lmin, lmax
          do m = -l, l
            il = il + 1
            k = 0
            do i = 1, ncutoff
              do j = 1, isite%grid%agrid(1)%nang
                k = k + 1
                imag_waveByLM( i, il ) = imag_waveByLM( i, il ) &
                                       + imag_wvfn( k, ib ) * ylm( j, il ) * isite%grid%agrid(1)%weights(j)
              enddo
            enddo
          enddo
        enddo

      endif


      Delta = 0.0_DP
      if( present( imag_wvfn ) ) imag_Delta = 0.0_DP
!      fit = 0.0_DP
      il = 1
      do l = lmin, lmax
        call screen_opf_nprojForChannel( isite%info%z, l, nproj, ierr, itarg )
        if( ierr .ne. 0 ) return

!       ! Have mixed real/complex which isn't compatible with BLAS
!        nl = 2*l + 1
!        call ZGEMM( 'T', 'N', nproj, nl, ncutoff, zone, psproj(:,:,l), ncutoff, & 
!                    waveByLM(:,il), ncutoff, zero, Smat, nproj )


        nl = il + 2*l ! no plus 1 because we are adding, ie l=0 we go from 1 to 1, l=1 we go from 2 to 4 (inclusive)
!        write(6,*) l, il, nl
        allocate( Smat( nproj, il:nl ), Cmat( nproj, il:nl ), STAT=ierr )
        if( ierr .ne. 0 ) return
        if( present( imag_wvfn ) ) then
          allocate( imag_Smat( nproj, il:nl ), imag_Cmat( nproj, il:nl ), STAT=ierr )
          if( ierr .ne. 0 ) return
        endif

        do i = il, nl
          do j = 1, nproj
!            Smat( j, i ) = dot_product( psproj(1:ncutoff,j,l), waveByLM(1:ncutoff,i) )
            Smat( j, i ) = sum( psproj(1:ncutoff,j,l) * waveByLM(1:ncutoff,i) )
          enddo
        enddo
    
        if( present( imag_wvfn ) ) then
          do i = il, nl
            do j = 1, nproj
              imag_Smat( j, i ) = sum( psproj(1:ncutoff,j,l) * imag_waveByLM(1:ncutoff,i) )
            enddo
          enddo
        endif

        ! still have mixed real/complex
        Cmat(:,:) = 0.0d0
        do i = il, nl
          do j = 1, nproj
            do k = 1, nproj
              Cmat( k, i ) = Cmat( k, i ) + aMat( k, j, l ) * Smat( j, i )
            enddo
          enddo
        enddo

        if( present( imag_wvfn ) ) then
          imag_Cmat(:,:) = 0.0d0
          do i = il, nl
            do j = 1, nproj
              do k = 1, nproj
                imag_Cmat( k, i ) = imag_Cmat( k, i ) + aMat( k, j, l ) * imag_Smat( j, i )
              enddo
            enddo
          enddo
        endif

        if( saveBeta ) then
          do i = il, nl
            do k = 1, nproj
              ibeta = ibeta + 1
              if( present( imag_wvfn ) ) then
                beta( ibeta, ib ) = cmplx( Cmat( k, i ), imag_Cmat( k, i ) )
              else
                beta( ibeta, ib ) = Cmat( k, i ) 
              endif
            enddo 
          enddo
        endif


        if( doAug ) then

          ! last time for mixed real/complex
          do j = 1, nproj
            do k = 1, ncutoff
              do i = il, nl
                Delta( i, k ) = Delta( i, k ) + Cmat( j, i ) * diffProj( k, j, l )
  !              fit( k, i ) = fit( k, i ) + Cmat( j, i ) * psProj_hold( k, j, l )
              enddo
            enddo
          enddo

          if( present( imag_wvfn ) ) then
            do j = 1, nproj
              do k = 1, ncutoff
                do i = il, nl
                  imag_Delta( i, k ) = imag_Delta( i, k ) + imag_Cmat( j, i ) * diffProj( k, j, l )
  !                imag_fit( k, i ) = imag_fit( k, i ) + imag_Cmat( j, i ) * psProj_hold( k, j, l )
                enddo
              enddo
            enddo
          endif

        endif


        if( present( imag_wvfn ) ) deallocate( imag_Smat, imag_Cmat )

        deallocate( Smat, Cmat )


        ! Here we add back on the 1 for (2l+1)
        il = nl + 1
      enddo ! l

      ! now augment
!      call ZGEMM( 'N', 'N', isite%grid%nang, ncutoff, totLM, zone, ylm, isite%grid%nang, &
!                  Delta, totLM, zone, wavefunctions(:,ib), isite%grid%nang )

      if( doAug ) then
        il = 0
        do l = lmin, lmax
          do m = -l, l
            il = il + 1
            k = 0
            do i = 1, ncutoff
              do j = 1, isite%grid%agrid(1)%nang
                k = k + 1
                wavefunctions( k, ib ) = wavefunctions( k, ib ) + Delta( il, i ) * ylm( j, il )
              enddo
            enddo
          enddo
        enddo

        if( present( imag_wvfn ) ) then
          il = 0
          do l = lmin, lmax
            do m = -l, l
              il = il + 1
              k = 0
              do i = 1, ncutoff
                do j = 1, isite%grid%agrid(1)%nang
                  k = k + 1
                  imag_wvfn( k, ib ) = imag_wvfn( k, ib ) + imag_Delta( il, i ) * ylm( j, il )
                enddo
              enddo
            enddo
          enddo
        endif

      endif !doAug
    enddo

    if( present( imag_wvfn ) ) deallocate( imag_Delta, imag_waveByLM )
!    deallocate( psproj, diffproj, amat, su )
    deallocate( Delta, waveByLM, ylm, weightedYlmStar )

!    write(6,*) 'Augment done'

  end subroutine FinishAugment_split


  subroutine swl_DoProject( ngvecs, npts, nbands, iband, uofg, gvecs, bvecs, avecs, qcart, &
                            posn, uofx, wvfn, ierr )
    use screen_system, only : screen_system_convertStyle, params
    use screen_wavefunction, only : screen_wvfn
    integer, intent( in ) :: ngvecs, npts, nbands, iband
    integer, intent( in ) :: gvecs( 3, ngvecs )
    real(DP), intent( in ) :: bvecs(3,3), avecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofg( :, : )
    real(DP), intent( in ) :: posn( 3, npts )
!    complex(DP), intent( in ) :: uofx(:,:,:,:)
    type( xHolder ), intent( inout ) :: uofx
    type( screen_wvfn ), intent( inout ) :: wvfn
!    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr
    !

    select case( screen_system_convertStyle() )
    
      case('real')

        if( params%isSplit ) then
          if( params%isGamma ) then
            ! if gamma, don't pass in imag_wvfn
            call realu2_split( ngvecs, npts, nbands, uofg, gvecs, bvecs, qcart, &
                               posn, wvfn%real_wvfn(:,iband,1), ierr )
          else
            call realu2_split( ngvecs, npts, nbands, uofg, gvecs, bvecs, qcart, &
                               posn, wvfn%real_wvfn(:,iband,1), ierr, wvfn%imag_wvfn(:,iband,1) )
          endif
        else
          call realu2( ngvecs, npts, nbands, uofg, gvecs, bvecs, qcart, &
                       posn, wvfn%wvfn(:,iband,1), ierr )
        endif

      case('fft2')
        call swl_recpConvert( npts, nbands, uofx%cUofX, bvecs, avecs, qcart, posn, wvfn%wvfn(:,iband,1), ierr )

!        call realu2( ngvecs, npts, nbands, uofg, gvecs, bvecs, qcart, &
!                     posn, wavefunctions, ierr )
      case('fft3')
        ! fix the avecs/bvecs to properly convert posn to fractions of lattice vecs
        ierr = 1
        return
        call swl_Lagrange3rd( npts, nbands, uofx%cUofX, bvecs, qcart, posn, wvfn%wvfn(:,:,1), ierr )
      case('fft4')
        ! fix the avecs/bvecs to properly convert posn to fractions of lattice vecs
        ierr = 1
        return
        call swl_Lagrange4th( npts, nbands, uofx%cUofX, bvecs, qcart, posn, wvfn%wvfn(:,:,1), ierr )
      case('fft5')
        ! fix the avecs/bvecs to properly convert posn to fractions of lattice vecs
        ierr = 1
        return
        call swl_Lagrange5th( npts, nbands, uofx%cUofX, bvecs, qcart, posn, wvfn%wvfn(:,:,1), ierr )

      case('fft6')
        ! fix the avecs/bvecs to properly convert posn to fractions of lattice vecs
        ierr = 1
        return
        call swl_Lagrange6th( npts, nbands, uofx%cUofX, bvecs, qcart, posn, wvfn%wvfn(:,:,1), ierr )

      case('intp')
        call swl_DoInterpolate( npts, nbands, iband, uofx, avecs, qcart, posn, wvfn, ierr )

      case default
        write(6,*) 'unrecognized conversion style'
        ierr = -1
    end select

  end subroutine swl_DoProject

  subroutine swl_DoInterpolate( npts, nbands, iband, uofx, avecs, qcart, posn, wvfn, ierr )
    use screen_system, only : screen_system_convertInterpolateStyle, &
                              screen_system_convertInterpolateOrder
    use screen_wavefunction, only : screen_wvfn
    integer, intent( in ) :: npts, nbands, iband
    real(DP), intent( in ) :: avecs(3,3), qcart(3)
    real(DP), intent( in ) :: posn( 3, npts )
    type( xHolder ), intent( inout ) :: uofx
    type( screen_wvfn ), intent( inout ) :: wvfn
!    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr

    select case ( screen_system_convertInterpolateStyle() )

      case( 'lagrange' )
        if( uofx%isReal ) then
          call swl_RealDoLagrange( screen_system_convertInterpolateOrder(), npts, nbands, iband, &
                               uofx%rUofX, uofx%rPgrid, uofx%isInitGrid, avecs, qcart, posn, wvfn, ierr )
        else
          call swl_ComplexDoLagrange( screen_system_convertInterpolateOrder(), npts, nbands, iband, & 
                               uofx%cUofX, uofx%cPgrid, uofx%isInitGrid, avecs, qcart, posn, wvfn, ierr )
        endif
      case default
        ierr = 1
    end select 
  end subroutine swl_DoInterpolate


  subroutine swl_doConvert( nbands, ngvecs, gvecs, uofg, uofx, ierr )
    integer, intent( inout ) :: ierr
    integer, intent( in ) :: ngvecs, nbands
    integer, intent( in ) :: gvecs( :,: )
    complex(DP), intent( in ) :: uofg( :, : )
    type( xHolder ), intent( inout ) :: uofx

    if( uofx%dims(1) .lt. 1 ) return

    if( uofx%isReal ) then
      call swl_doConvertGamma( nbands, ngvecs, gvecs, uofg, uofx%rUofX, ierr )
    else 
      call swl_doConvertComplex( nbands, ngvecs, gvecs, uofg, uofx%cUofX, ierr )
    endif
  end subroutine swl_doConvert

  subroutine swl_doConvertComplex( nbands, ngvecs, gvecs, uofg, uofx, ierr )
    use ocean_dft_files, only : odf_isFullStorage
    use FFT_wrapper, only : fft_wrapper_init, fft_obj, FFT_wrapper_single, OCEAN_BACKWARD, &
                            FFT_wrapper_delete
    use ocean_mpi, only : myid
!#ifdef __FFTW3
!    use iso_c_binding
!    include 'fftw3.f03'
!#endif
    integer, intent( inout ) :: ierr
    integer, intent( in ) :: ngvecs, nbands
    integer, intent( in ) :: gvecs( :,: )
    complex(DP), intent( in ) :: uofg( :, : )
    complex(DP), contiguous, intent( out ) :: uofx( :, :, :, : )
!#ifdef __FFTW3
!    type(C_PTR) :: bplan
    type( fft_obj ), allocatable :: bplan( : )
    integer :: dims(3)
    integer :: i, j, k, ig, ib, nplans, ialign

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )
    if( dims(1) .lt. 1 ) return
    if( nbands .eq. 0 ) return

    ! A shared plan requires equivalent alignment at every band start.
    ! This is overkill as by construction alignment is preserved to 1024 bytes in excess of the 64 FFTW uses
    nplans = 1
    ialign = FFT_wrapper_alignment( uofx(1,1,1,1) )
    do ib = 2, nbands
      if( FFT_wrapper_alignment( uofx(1,1,1,ib) ) .ne. ialign ) then
        nplans = nbands
        exit
      endif
    enddo
!    bplan = fftw_plan_many_dft( 3, dims, nbands, uofx, 
    allocate( bplan( nplans ), STAT=ierr )
    if( ierr .ne. 0 ) return
    ib = 1
    call FFT_wrapper_init( dims, bplan( ib ), uofx(:,:,:,ib), 1000+myid )
    do ib = 2, nplans
      call FFT_wrapper_init( dims, bplan( ib ), uofx(:,:,:,ib) )
    enddo
    
#ifdef __FFTW3
!$OMP PARALLEL DO DEFAULT( NONE ) SCHEDULE( STATIC ) &
!$OMP SHARED( nbands, dims, ngvecs, gvecs, uofx, uofg, bplan, nplans ) &
!$OMP PRIVATE( ib, ig, i, j, k )
#endif
    do ib = 1, nbands
!      bplan = fftw_plan_dft_3d( dims(3), dims(2), dims(1), uofx(:,:,:,ib), uofx(:,:,:,ib), FFTW_BACKWARD, FFTW_PATIENT )
      uofx(:,:,:,ib) = 0.0_DP
      do ig = 1, ngvecs
        i = 1 + gvecs(1,ig)
        j = 1 + gvecs(2,ig)
        k = 1 + gvecs(3,ig)
        if( i .le. 0 ) i = i + dims(1)
        if( j .le. 0 ) j = j + dims(2)
        if( k .le. 0 ) k = k + dims(3)

        uofx( i, j, k, ib ) = uofg( ig, ib )
      enddo
      if( .not. odf_isFullStorage() ) then
        do ig = 1, ngvecs
          i = 1 - gvecs(1,ig)
          j = 1 - gvecs(2,ig)
          k = 1 - gvecs(3,ig)
          if( i .le. 0 ) i = i + dims(1)
          if( j .le. 0 ) j = j + dims(2)
          if( k .le. 0 ) k = k + dims(3)

          uofx( i, j, k, ib ) = conjg( uofg( ig, ib ) )
        enddo
      endif
      

      call  FFT_wrapper_single( uofx(:,:,:,ib), OCEAN_BACKWARD, bplan(min(ib,nplans)), .false. )
!    enddo

!    do j = 1, nbands
!      call fftw_execute_dft( bplan, uofx(:,:,:,ib), uofx(:,:,:,ib) )
!    enddo
    
!      call fftw_destroy_plan( bplan )
    enddo
#ifdef __FFTW3
!$OMP END PARALLEL DO
#endif
    
    do ib = 1, nplans
      call FFT_wrapper_delete( bplan( ib ) )
    enddo
    deallocate( bplan )

!#else
!    ! To keep the compiler happy
!    uofx = 0.0_DP
!#endif
  end subroutine swl_doConvertComplex

  subroutine swl_doConvertGamma( nbands, ngvecs, gvecs, uofg, uofx, ierr )
    use ocean_dft_files, only : odf_isFullStorage
    use FFT_wrapper, only : fft_wrapper_init, fft_obj, FFT_wrapper_single, OCEAN_BACKWARD, &
                            FFT_wrapper_delete
    use ocean_mpi, only : myid
!#ifdef __FFTW3
!    use iso_c_binding
!    include 'fftw3.f03'
!#endif
    integer, intent( inout ) :: ierr
    integer, intent( in ) :: ngvecs, nbands
    integer, intent( in ) :: gvecs( :,: )
    complex(DP), intent( in ) :: uofg( :, : )
    real(DP), intent( out ) :: uofx( :, :, :, : )
!#ifdef __FFTW3
    complex(DP), pointer, contiguous :: tempC(:,:,:)
    type( fft_buffer ) :: tempBuffer
!    type(C_PTR) :: bplan
    type(fft_obj) :: bplan

    integer :: allocErr, threadErr
    integer :: dims(3)
    integer :: i, j, k, ig, ib

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )
    if( dims(1) .lt. 1 ) return
!    bplan = fftw_plan_many_dft( 3, dims, nbands, uofx, 

    call FFT_wrapper_allocate( dims, tempBuffer, ierr )
    if( ierr .ne. 0 ) return
    tempC(1:dims(1),1:dims(2),1:dims(3)) => tempBuffer%data
#if 0

    do ib = 1, nbands
      bplan = fftw_plan_dft_c2r_3d( dims(3), dims(2), dims(1), tempC(:,:,:), uofx(:,:,:,ib), FFTW_PATIENT )
      tempC(:,:,:) = 0.0_DP
      do ig = 1, ngvecs
        i = 1 + gvecs(1,ig)
        j = 1 + gvecs(2,ig)
        k = 1 + gvecs(3,ig)
        if( i .le. 0 ) i = i + dims(1)
        if( j .le. 0 ) j = j + dims(2)
        if( k .le. 0 ) k = k + dims(3)

       tempC( i, j, k ) = uofg( ig, ib )
      enddo
!    enddo

!    do j = 1, nbands
      call fftw_execute_dft_c2r( bplan, tempC, uofx(:,:,:,ib) )
!    enddo

      call fftw_destroy_plan( bplan )
    enddo
    deallocate( tempC )
#else
!    bplan = fftw_plan_dft_3d( dims(3), dims(2), dims(1), tempC, tempC, FFTW_BACKWARD, FFTW_ESTIMATE )

    call FFT_wrapper_init( dims, bplan, tempC, 1000+myid )


#ifdef __FFTW3
    allocErr = 0
!$    call FFT_wrapper_free( tempBuffer )
!$    nullify( tempC )
!$OMP PARALLEL DEFAULT( NONE ) &
!$OMP SHARED( bplan, nbands, ngvecs, dims, uofg, uofx, gvecs, allocErr ) &
!$OMP PRIVATE( ib, ig, i, j, k, tempC, tempBuffer, threadErr )
!$    call FFT_wrapper_allocate( dims, tempBuffer, threadErr )
!$    if( threadErr .eq. 0 ) tempC(1:dims(1),1:dims(2),1:dims(3)) => tempBuffer%data
!$    if( threadErr .ne. 0 ) then
!$OMP CRITICAL
!$      allocErr = max( allocErr, abs( threadErr ) )
!$OMP END CRITICAL
!$    endif
!$OMP BARRIER
!$    if( allocErr .eq. 0 ) then
!$OMP DO SCHEDULE( STATIC )
#endif
    do ib = 1, nbands
      tempC(:,:,:) = 0.0_DP
!      uofx(:,:,:,ib) = 0.0_DP
      do ig = 1, ngvecs
        i = 1 + gvecs(1,ig)
        j = 1 + gvecs(2,ig)
        k = 1 + gvecs(3,ig)
        if( i .le. 0 ) i = i + dims(1)
        if( j .le. 0 ) j = j + dims(2)
        if( k .le. 0 ) k = k + dims(3)

!        uofx( i, j, k, ib ) = uofg( ig, ib )
        tempC( i, j, k ) = uofg( ig, ib )
      enddo
      if( .not. odf_isFullStorage() ) then
        do ig = 1, ngvecs
          i = 1 - gvecs(1,ig)
          j = 1 - gvecs(2,ig)
          k = 1 - gvecs(3,ig)
          if( i .le. 0 ) i = i + dims(1)
          if( j .le. 0 ) j = j + dims(2)
          if( k .le. 0 ) k = k + dims(3)

!          uofx( i, j, k, ib ) = conjg( uofg( ig, ib ) )
          tempC( i, j, k ) = conjg( uofg( ig, ib ) )
        enddo

      endif

!      call  FFT_wrapper_single( uofx(:,:,:,ib), OCEAN_BACKWARD, bplan(ib), .false. )
      call  FFT_wrapper_single( tempC, OCEAN_BACKWARD, bplan, .false. )
!      call fftw_execute_dft( bplan, tempC, tempC )

      uofx(:,:,:,ib) = tempC(:,:,:)
    enddo
#ifdef __FFTW3
!$OMP END DO
!$    endif
    call FFT_wrapper_free( tempBuffer )
    nullify( tempC )
!$OMP END PARALLEL
    ierr = allocErr
#else
    call FFT_wrapper_free( tempBuffer )
    nullify( tempC )
#endif

!    call fftw_destroy_plan( bplan )
    call FFT_wrapper_delete( bplan )

#endif


!#else
!    ! To keep the compiler happy
!    uofx = 0.0_DP
!#endif
  end subroutine swl_doConvertGamma


  subroutine swl_allocateUofX( isGamma, nbands, uofx, ierr )
    use screen_system, only : screen_system_convertInterpolateOrder
    !
    logical, intent( in ) :: isGamma
    integer, intent( in ) :: nbands
    type( xHolder ), intent( inout ) :: uofx
    integer, intent( inout ) :: ierr

    integer :: i

    i = screen_system_convertInterpolateOrder()
    ! For now, force complex version
    if( isGamma ) then
!    if( .false. ) then
      uofx%isReal = .true.
      allocate( uofx%rUofX( uofx%dims(1), uofx%dims(2), uofx%dims(3), nbands ), & 
                uofx%rPgrid( i, uofx%dims(1), uofx%dims(2), uofx%dims(3), nbands ), &
                uofx%isInitGrid( uofx%dims(1), uofx%dims(2), uofx%dims(3), nbands ), STAT=ierr )
    else
      uofx%isReal = .false.
      call FFT_wrapper_allocate( [uofx%dims,nbands], uofx%cBuffer, ierr )
      if( ierr .ne. 0 ) return
      uofx%cUofX(1:uofx%dims(1),1:uofx%dims(2),1:uofx%dims(3),1:nbands) => uofx%cBuffer%data
      allocate( uofx%cPgrid( i, uofx%dims(1), uofx%dims(2), uofx%dims(3), nbands ), &
                uofx%isInitGrid( uofx%dims(1), uofx%dims(2), uofx%dims(3), nbands ), STAT=ierr )
    endif

  end subroutine swl_allocateUofX

  subroutine swl_cleanUofX( uofx )  
    type( xHolder ), intent( inout ) :: uofx

    call FFT_wrapper_free( uofx%cBuffer )
    nullify( uofx%cUofX )
    if( allocated( uofx%rUofX ) ) deallocate ( uofx%rUofX )
    if( allocated( uofx%cPgrid ) ) deallocate ( uofx%cPgrid )
    if( allocated( uofx%rPgrid ) ) deallocate ( uofx%rPgrid )
    if( allocated( uofx%isinitGrid ) ) deallocate ( uofx%isInitGrid )
  end subroutine swl_cleanUofX

  subroutine swl_checkConvert( gvecs, uofxDims, ierr )
    use screen_system, only : screen_system_convertStyle
    use ocean_mpi, only : myid
    use screen_system, only : screen_system_allaug
    integer, intent( in ) :: gvecs( :, : )
    integer, intent( out ) :: uofxDims(3)
    integer, intent( inout ) :: ierr

    integer :: boundaries( 3, 2 )
    integer :: i, j, k ,test

    logical :: fftgrid 

    select case( screen_system_convertStyle() )

      case('real')
        uofxDims(:) = 0
        boundaries(:,:) = 0
      case('fft2', 'fft3', 'fft4', 'fft5', 'fft6', 'intp' )
!#ifndef __FFTW3
!        ierr = -1
!        write(6,*) 'FFT-based conversion requires FFTW3 support'
!#endif
        boundaries(:,1) = minval( gvecs, 2 )
        boundaries(:,2) = maxval( gvecs, 2 )
        do i = 1, 3
          if( (-boundaries(i,2)) .lt. boundaries(i,1) ) boundaries(i,1) = -boundaries(i,2)
          if( (-boundaries(i,1)) .gt. boundaries(i,2) ) boundaries(i,2) = -boundaries(i,1)
        enddo
        uofxDims(:) = boundaries(:,2) - boundaries(:,1) + 1 

#ifdef PRINTLOG
        write(1000+myid,'(A,3(X,I0))') 'Initial: ', uofxDims(:)
#endif
!        uofxDims(:) = (uofxDims(:) -1)*2
        if( screen_system_allaug() ) then
          uofxDims(:) = (uofxDims(:))*3
        else 
          uofxDims(:) = (uofxDims(:))*2
        endif
#ifdef PRINTLOG
        write(1000+myid,'(A,3(X,I0))') 'Final  : ', uofxDims(:)
#endif

        ! This changes the FFT grid to factor to reasonably small primes
        do i = 1, 3
          fftgrid = .false.
#ifdef __FFTW3
          do k = 0, 10
#else
          do k = 0, 64
#endif
            test = uofxDims(i) + k
#ifdef PRINTLOG
            write(1000+myid,*) 'TESTING: ', test
#endif
            if( mod( test, 4 ) .ne. 0 ) cycle
            do 
              if( mod( test, 2 ) .ne. 0 ) exit
              test = test / 2
#ifdef PRINTLOG
              write(1000+myid,*) '   ', 2
#endif
            enddo
            do j = 5, 3, -2
              do
                if( mod( test, j ) .ne. 0 ) exit
                test = test / j
#ifdef PRINTLOG
                write(1000+myid,*) '   ', j
#endif
              enddo
            enddo
#ifdef __FFTW3
            do 
              if( mod( test, 7 ) .ne. 0 ) exit
              test = test / 7
#ifdef PRINTLOG
              write(1000+myid,*) '   ', 7
#endif
            enddo
!            if( mod( test, 11 ) .eq. 0 ) then
!              test = test / 11
!#ifdef PRINTLOG
!              write(1000+myid,*) '   ', 11
!#endif
!            endif
!            if( mod( test, 13 ) .eq. 0 ) then
!              test = test / 13
!#ifdef PRINTLOG
!              write(1000+myid,*) '   ', 13
!#endif
!            endif
#endif
            if( test .eq. 1 ) then
              uofxDims(i) = uofxDims(i) + k
#ifdef PRINTLOG
              write(1000+myid,*) 'FINAL:    ', uofxDims(i)
#endif
              fftgrid = .true.
              exit
            endif
            
          enddo

! Final check
          if( .not. fftgrid ) then
#ifdef __FFTW3
            do k = 0, 3
              test = uofxDims(i) + k
              if( mod( test, 4 ) .eq. 0 ) then
                uofxDims(i) = uofxDims(i) + k
#ifdef PRINTLOG
                write(1000+myid,*) 'FINAL:    ', uofxDims(i)
#endif
                exit
              endif
            enddo
#else
            ! legacy fft can't take arbitrary size
            ierr = 20
            return
#endif
          endif
                   
            
        enddo

          
        case default
        write(6,*) 'unrecognized conversion style'
        ierr = -1
    end select

#ifdef PRINTLOG
    write(1000+myid,'(A,3(1X,I10))') '   ', uofxDims(:)
    write(1000+myid,'(A,3(1X,I10))') '   ', boundaries(:,1)
    write(1000+myid,'(A,3(1X,I10))') '   ', boundaries(:,2)
#endif

  end subroutine swl_checkConvert

#if 0
  subroutine swl_fftpProject( npts, nbands, uofx, bvecs, qcart, posn, wavefunctions, ierr )
!    use screen_system, only : physical_system, psys
    use ocean_constants, only : pi_dp
    use ocean_mpi, only : myid
    use bspline
    integer, intent( in ) :: npts, nbands
    real(DP), intent( in ) :: bvecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofx( :, :, :, : )
    real(DP), intent( in ) :: posn( 3, npts )
    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr

    complex(DP) :: c00, c01, c10, c11, c0, c1, c
    real(DP) :: i2pi, phse, dxtemp, dytemp
    integer :: dims(3), ib, ip, i, j, splineDims( 3 ), order( 3 )

    real(DP), allocatable :: distanceMap( :, : ), rvec(:,:), splineInput(:,:,:), bcoef(:,:,:)
    real(DP), allocatable,dimension(:) :: xvec, yvec, zvec, xknot, yknot, zknot
    complex(DP), allocatable :: phase( : )
    integer, allocatable :: pointMap( :, :, : )
!    logical , allocatable :: phaseMap( : )

    allocate( pointMap( 3, 2, npts ), distanceMap( 3, npts ), phase( npts ), stat=ierr )
    if( ierr .ne. 0 ) return
    allocate( rvec( 3, npts ) )

    i2pi = 1.0_DP / ( 2.0_DP * PI_DP )

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )

#ifdef PRINTLOG
    write(1000+myid,'(A,3(I8,1X))') 'x-dims', dims(:)
#endif
!    write(2000,'(3(I5,1X))') dims(:)
    do ip = 1, npts
      rvec(:,ip) = i2pi * matmul( bvecs, posn(:,ip) )



      phse = dot_product( qcart(:), posn(:,ip) )
      do i = 1, 3
        do while( rvec(i,ip) .gt. 1.0_DP )
          rvec(i,ip) = rvec(i,ip) - 1.0_DP
        end do
        do while( rvec(i,ip) .lt. 0.0_DP )
          rvec(i,ip) = rvec(i,ip) + 1.0_DP
        end do
      enddo
      phase( ip ) = cmplx( dcos(phse), dsin(phse), DP )

    enddo

    splineDims( : ) = dims( : ) + 1
    allocate( splineInput( splineDims( 1 ), splineDims( 2 ), splineDims( 3 ) ) )
    splineInput(:,:,:) = 0.0_DP

    ! FIT ORDER
    order( : ) = splineDims( 3 )
    allocate( xknot( order( 1 ) + splineDims( 1 ) ), yknot( order( 2 ) + splineDims( 2 ) ), & 
              zknot( order( 3 ) + splineDims( 3 ) ) )
    allocate( xvec( splineDims( 1 ) ), yvec( splineDims( 2 ) ), zvec( splineDims( 1 ) ) )
    do i = 1, splineDims( 1 )
      ! remember dims = SplineDims - 1. Vec goes from 0 to 1  
      xvec( i ) = dble( i - 1 )/ dble( dims( 1 ) )
    enddo
    do i = 1, splineDims( 2 ) 
      yvec( i ) = dble( i - 1 )/ dble( dims( 2 ) )
    enddo
    do i = 1, splineDims( 3 )
      zvec( i ) = dble( i - 1 )/ dble( dims( 3 ) )
    enddo

    call dbsnak( splineDims( 1 ), xvec, order( 1 ), xknot )
    call dbsnak( splineDims( 2 ), yvec, order( 2 ), yknot )
    call dbsnak( splineDims( 3 ), zvec, order( 3 ), zknot )

    allocate( bcoef( splineDims( 1 ), splineDims( 2 ), splineDims( 3 ) ) )
    
    do ib = 1, nbands
      write(6,*) ib
!      splineInput( 1 : dims( 1 ), 1, 1 ) = uofx( :, 1, 1 )
!      splineInput( splineDims( 1 ), 1, 1 ) = uofx( 1, 1, 1 )
!      splineInput( 1 : dims( 1 ), splineDims(2), 1 ) = uofx( :, 1, 1 )
!      splineInput( splineDims( 1 ), splineDims(2), 1 ) = uofx( 1, 1, 1 )
!      splineInput( 1 : dims( 1 ), 1, splineDims(3) ) = uofx( :, 1, 1 )
!      splineInput( splineDims( 1 ), 1, splineDims(3) ) = uofx( 1, 1, 1 )
!      splineInput( 1 : dims( 1 ), splineDims(2), splineDims(3) ) = uofx( :, 1, 1 )
!      splineInput( splineDims( 1 ), splineDims(2), splineDims(3) ) = uofx( 1, 1, 1 )

      do i = 1, dims( 3 )
        splineInput( 1 : dims( 1 ), 1, i ) = uofx( :, 1, i, ib )
        splineInput( Splinedims( 1 ), 1, i ) = uofx( 1, 1, i, ib )

        splineInput( 1 : dims( 1 ), splineDims(2), i ) = uofx( :, 1, i, ib )
        splineInput( splineDims( 1 ), splineDims(2), i ) = uofx( 1, 1, i, ib )
        do j = 2, dims( 2 )
          splineInput( 1 : dims( 1 ), j, i ) = uofx( :, j, i, ib )  
          splineInput( splineDims( 1 ), j, i ) = uofx( 1, j, i, ib )
        enddo
      enddo

      do i = 1, dims( 2 )
        do j = 1, dims( 1 )
          splineInput( j, i, dims(3) ) = uofx( j, i, 1, ib )
        enddo
      enddo

      call dbs3in( splineDims(1), xvec, splineDims(2), yvec, splineDims(3), zvec, splineInput, &
                   splineDims(1), splineDims(2), order(1), order(2), order(3), xknot, yknot, &
                   zknot, bcoef )

      do ip = 1, npts
        wavefunctions( ip, ib ) = dbs3vl( rvec(1,ip), rvec(2,ip), rvec(3,ip), & 
                                  order(1), order(2), order(3), xknot, yknot, zknot, &
                                  splineDims(1), splineDims(2), splineDims(3), bcoef ) &
                                * real( phase( ip ), DP )
      enddo
      
      if( ib .eq. 208 ) then
          write(2001,'(5(E20.10,1X))') posn(:,ip), wavefunctions( ip, ib )    
      endif


    enddo

    deallocate( bcoef )
    deallocate( xknot, yknot, zknot, xvec, yvec, zvec )
    deallocate( phase, rvec, splineInput )
    deallocate( pointMap, distanceMap )

  end subroutine  swl_fftpProject
#endif

  subroutine swl_Lagrange3rd(  npts, nbands, uofx, bvecs, qcart, posn, wavefunctions, ierr )
    use ocean_constants, only : pi_dp
    use ocean_mpi, only : myid
    integer, intent( in ) :: npts, nbands
    real(DP), intent( in ) :: bvecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofx( :, :, :, : )
    real(DP), intent( in ) :: posn( 3, npts )
    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr
 
!    complex(DP) :: c00, c01, c10, c11, c0, c1, c
    real(DP) :: P11, P12, P13, P21, P22, P23, P31, P32, P33, Q1, Q2, Q3, R, dx, dy, dz
    real(DP) :: rvec(3), i2pi, phse
    integer :: dims(3), ib, ip, i, j

    real(DP), allocatable :: distanceMap( :, : )
    complex(DP), allocatable :: phase( : )
    integer, allocatable :: pointMap( :, :, : )
!    logical , allocatable :: phaseMap( : )
    character(len=12) :: wvfnfile

    allocate( pointMap( 3, 3, npts ), distanceMap( 3, npts ), phase( npts ), stat=ierr )
    if( ierr .ne. 0 ) return

    i2pi = 1.0_DP / ( 2.0_DP * PI_DP )

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )

#ifdef PRINTLOG
    write(1000+myid,'(A,3(I8,1X))') 'x-dims', dims(:)
#endif
    do ip = 1, npts
      rvec(:) = i2pi * matmul( bvecs, posn(:,ip) )

      phse = dot_product( qcart(:), posn(:,ip) )
      do i = 1, 3
        do while( rvec(i) .gt. 1.0_DP )
          rvec(i) = rvec(i) - 1.0_DP
        end do
        do while( rvec(i) .lt. 0.0_DP )
          rvec(i) = rvec(i) + 1.0_DP
        end do
      enddo
      phase( ip ) = cmplx( dcos(phse), dsin(phse), DP )


      pointMap( :, 2, ip ) = nint(  rvec( : ) * real( dims(:), DP ) ) + 1
!      pointMap( :, 1, ip ) = 1 + floor( rvec( : ) * real( dims(:), DP ) )
      pointMap( :, 1, ip ) = pointMap( :, 2, ip ) - 1
      pointMap( :, 3, ip ) = pointMap( :, 2, ip ) + 1 
      do i = 1, 3
        do j = 1, 3
          if( pointMap( j, i, ip ) .lt. 1 ) pointMap( j, i, ip ) = pointMap( j, i, ip ) + dims(j)
          if( pointMap( j, i, ip ) .gt. dims(j) ) pointMap( j, i, ip ) = pointMap( j, i, ip ) - dims(j)
        enddo
      enddo

      distanceMap(:,ip) = ( rvec( : ) * real( dims(:), DP ) - nint( rvec( : ) * real( dims(:), DP ) ) ) / real(dims( : ), DP )
!      write( 4000,'(I8,3(E24.16))') ip,distanceMap(:,ip)

    enddo

    dx = 1.0_dp / dims( 1 )
    dy = 1.0_dp / dims( 2 )
    dz = 1.0_dp / dims( 3 )

    do ib = 1, nbands
!      write(6,*) ib
      do ip = 1, npts

        P11 = distanceMap( 1, ip ) * ( distanceMap( 1, ip ) - dx ) & 
            * real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ), DP ) & 
            / ( 2.0_dp * dx * dx ) &
            - ( distanceMap( 1, ip ) + dx ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ), DP ) & 
            / ( dx * dx ) &
            + distanceMap( 1, ip ) * ( distanceMap( 1, ip ) + dx ) & 
            * real( uofx( pointMap( 1, 3, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ), DP ) & 
            / ( 2.0_dp * dx * dx ) 

        P21 = distanceMap( 1, ip ) * ( distanceMap( 1, ip ) - dx ) & 
            * real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ), DP ) & 
            / ( 2.0_dp * dx * dx ) &
            - ( distanceMap( 1, ip ) + dx ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ), DP ) &
            / ( dx * dx ) &
            + distanceMap( 1, ip ) * ( distanceMap( 1, ip ) + dx ) &
            * real( uofx( pointMap( 1, 3, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx )

        P31 = distanceMap( 1, ip ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 3, ip ), pointMap( 3, 1, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx ) &
            - ( distanceMap( 1, ip ) + dx ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 3, ip ), pointMap( 3, 1, ip ), ib ), DP ) &
            / ( dx * dx ) &
            + distanceMap( 1, ip ) * ( distanceMap( 1, ip ) + dx ) &
            * real( uofx( pointMap( 1, 3, ip ), pointMap( 2, 3, ip ), pointMap( 3, 1, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx )

        P12 = distanceMap( 1, ip ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx ) &
            - ( distanceMap( 1, ip ) + dx ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ), DP ) &
            / ( dx * dx ) &
            + distanceMap( 1, ip ) * ( distanceMap( 1, ip ) + dx ) &
            * real( uofx( pointMap( 1, 3, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx )

        P22 = distanceMap( 1, ip ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx ) &
            - ( distanceMap( 1, ip ) + dx ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ), DP ) &
            / ( dx * dx ) &
            + distanceMap( 1, ip ) * ( distanceMap( 1, ip ) + dx ) &
            * real( uofx( pointMap( 1, 3, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx )

        P32 = distanceMap( 1, ip ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 3, ip ), pointMap( 3, 2, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx ) &
            - ( distanceMap( 1, ip ) + dx ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 3, ip ), pointMap( 3, 2, ip ), ib ), DP ) &
            / ( dx * dx ) &
            + distanceMap( 1, ip ) * ( distanceMap( 1, ip ) + dx ) &
            * real( uofx( pointMap( 1, 3, ip ), pointMap( 2, 3, ip ), pointMap( 3, 2, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx )

        P13 = distanceMap( 1, ip ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 3, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx ) &
            - ( distanceMap( 1, ip ) + dx ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 3, ip ), ib ), DP ) &
            / ( dx * dx ) &
            + distanceMap( 1, ip ) * ( distanceMap( 1, ip ) + dx ) &
            * real( uofx( pointMap( 1, 3, ip ), pointMap( 2, 1, ip ), pointMap( 3, 3, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx )

        P23 = distanceMap( 1, ip ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 3, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx ) &
            - ( distanceMap( 1, ip ) + dx ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 3, ip ), ib ), DP ) &
            / ( dx * dx ) &
            + distanceMap( 1, ip ) * ( distanceMap( 1, ip ) + dx ) &
            * real( uofx( pointMap( 1, 3, ip ), pointMap( 2, 2, ip ), pointMap( 3, 3, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx )
        
        P33 = distanceMap( 1, ip ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 3, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx ) &
            - ( distanceMap( 1, ip ) + dx ) * ( distanceMap( 1, ip ) - dx ) &
            * real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 3, ip ), ib ), DP ) &
            / ( dx * dx ) &
            + distanceMap( 1, ip ) * ( distanceMap( 1, ip ) + dx ) &
            * real( uofx( pointMap( 1, 3, ip ), pointMap( 2, 1, ip ), pointMap( 3, 3, ip ), ib ), DP ) &
            / ( 2.0_dp * dx * dx )

        Q1 = distanceMap( 2, ip ) * ( distanceMap( 2, ip ) - dy ) * P11 / (2.0_dp * dy * dy ) &
           - ( distanceMap( 2, ip ) + dy ) * ( distanceMap( 2, ip ) - dy ) * P21 / ( dy * dy ) &
           + distanceMap( 2, ip ) * ( distanceMap( 2, ip ) + dy ) * P31 / (2.0_dp * dy * dy )

        Q2 = distanceMap( 2, ip ) * ( distanceMap( 2, ip ) - dy ) * P12 / (2.0_dp * dy * dy ) &
           - ( distanceMap( 2, ip ) + dy ) * ( distanceMap( 2, ip ) - dy ) * P22 / ( dy * dy ) &
           + distanceMap( 2, ip ) * ( distanceMap( 2, ip ) + dy ) * P33 / (2.0_dp * dy * dy )

        Q3 = distanceMap( 2, ip ) * ( distanceMap( 2, ip ) - dy ) * P13 / (2.0_dp * dy * dy ) &
           - ( distanceMap( 2, ip ) + dy ) * ( distanceMap( 2, ip ) - dy ) * P23 / ( dy * dy ) &
           + distanceMap( 2, ip ) * ( distanceMap( 2, ip ) + dy ) * P33 / (2.0_dp * dy * dy )

        R  = distanceMap( 3, ip ) * ( distanceMap( 3, ip ) - dz ) * Q1 / (2.0_dp * dz * dz ) &
           - ( distanceMap( 3, ip ) + dz ) * ( distanceMap( 3, ip ) - dz ) * Q2 / ( dz * dz ) &
           + distanceMap( 3, ip ) * ( distanceMap( 3, ip ) + dz ) * Q3 / (2.0_dp * dz * dz )

        wavefunctions( ip, ib ) = phase( ip ) * r



      enddo
#if 1
          write(wvfnfile, '(A,I8.8)' ) 'wvf3', ib
          open( unit=99, file=wvfnfile, form='formatted' )
          rewind( 99 )
          do ip = 1, npts
            write(99,'(5(E20.10,1X))') posn(:,ip), wavefunctions( ip, ib )
          enddo
          close( 99 )
    ierr = 1
#endif
    enddo

    deallocate( pointMap, distanceMap, phase )

  end subroutine  swl_Lagrange3rd

  subroutine swl_RealDoLagrange( order, npts, nbands, iband, uofx, Pgrid, isInitGrid, &
                                 avecs, qcart, posn, wvfn, ierr )
    use ocean_constants, only : pi_dp
    use ocean_interpolate
    use screen_wavefunction, only : screen_wvfn
    integer, intent( in ) :: order, npts, nbands, iband
    real(DP), intent( in ) :: avecs(3,3), qcart(3)
    real(DP), intent( in ) :: uofx( :, :, :, : )
    real(DP), intent( inout ) :: Pgrid( :, :, :, :, : )
    logical, intent( inout ) :: isInitGrid( :, :, :, : )
    real(DP), intent( in ) :: posn( 3, npts )
    type( screen_wvfn ), intent( inout ) :: wvfn
    integer, intent( inout ) :: ierr

    real(DP), allocatable :: distanceMap(:,:), P(:,:), QGrid(:,:), Q(:), RGrid(:)
    integer, allocatable :: pointMap(:,:)

    real(DP) :: R, dx, dy, dz, rvec(3), invAvecs(3,3)
    integer :: dims(3), ib, ip, i, j, iy, iz, iyy, izz, offset
    integer :: allocErr, threadErr

    allocate( pointMap( 3, npts ), distanceMap( 3, npts ), stat=ierr )
    if( ierr .ne. 0 ) return

    call inv3x3( avecs, invAvecs, ierr )
    if( ierr .ne. 0 ) return

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )

    ! Need to find the offset
    ! pointMap should point to the central value, which is round to nearest for odd-order, but
    ! round to floor for even. 
    if( mod( order, 2 ) .eq. 1 ) then
      offset = order / 2
    else
      offset = order / 2 - 1
    endif

    dx = 1.0_dp / dims( 1 )
    dy = 1.0_dp / dims( 2 )
    dz = 1.0_dp / dims( 3 )

!    if( iband .eq. 1 ) write(1000+myid,'(A,3(I8,1X))') 'x-dims', dims(:)

    allocErr = 0
!$OMP PARALLEL DEFAULT( NONE ) &
!$OMP SHARED( order, nbands, npts, pointMap, offset, dx, dy, dz, isInitGrid, uofx, Pgrid ) &
!$OMP SHARED( wvfn, distanceMap, iband, dims, posn, invAvecs, allocErr ) &
!$OMP PRIVATE( P, QGrid, Q, RGrid, threadErr ) &
!$OMP PRIVATE( ib, ip, iz, iy, izz, iyy, R, j, i ) &
!$OMP PRIVATE( rvec )

!$OMP DO SCHEDULE( STATIC )
    do ip = 1, npts
!      rvec(:) = i2pi * matmul( bvecs, posn(:,ip) )
      do j = 1, 3
        rvec( j ) = dot_product( invAvecs( :, j ), posn( :, ip ) )
      enddo

      do i = 1, 3
        do while( rvec(i) .gt. 1.0_DP )
          rvec(i) = rvec(i) - 1.0_DP
        end do
        do while( rvec(i) .lt. 0.0_DP )
          rvec(i) = rvec(i) + 1.0_DP
        end do
      enddo

      pointMap( :, ip ) = 1 + floor( rvec( : ) * real( dims(:), DP ) )
      do j = 1, 3
        if( pointMap( j, ip ) .lt. 1 ) pointMap( j, ip ) = pointMap( j, ip ) + dims(j)
        if( pointMap( j, ip ) .gt. dims(j) ) pointMap( j, ip ) = pointMap( j, ip ) - dims(j)
      enddo

      distanceMap(:,ip) = ( rvec( : ) * real( dims(:), DP ) - floor( rvec( : ) * real( dims(:), DP ) ) ) &
                        / real(dims( : ), DP )
    enddo
!$OMP END DO


! $OMP PARALLEL DEFAULT( NONE ) &
! $OMP SHARED( order, nbands, npts, pointMap, offset, dx, dy, dz, isInitGrid, uofx, Pgrid, wvfn, distanceMap, iband, dims ) &
! $OMP PRIVATE( P, QGrid, Q, RGrid ) &
! $OMP PRIVATE( ib, ip, iz, iy, izz, iyy, R )

    allocate( P(order,order), QGrid(order,order), Q(order), RGrid(order), STAT=threadErr )
    ! All threads must make the same decision before the band worksharing loop.
    if( threadErr .ne. 0 ) then
!$OMP CRITICAL
      allocErr = max( allocErr, abs( threadErr ) )
!$OMP END CRITICAL
    endif
!$OMP BARRIER
    if( allocErr .eq. 0 ) then

!$OMP DO SCHEDULE( STATIC )
    do ib = 1, nbands
      ! New band, nothing is correct

      do ip = 1, npts

        do iz = 0, order - 1
          izz = pointMap( 3, ip ) + iz - offset
          if( izz .gt. dims( 3 ) ) izz = izz - dims( 3 )
          if( izz .lt. 1 ) izz = izz + dims( 3 )

          do iy = 0, order - 1
            iyy = pointMap( 2, ip ) + iy - offset
            if( iyy .gt. dims( 2 ) ) iyy = iyy - dims( 2 )
            if( iyy .lt. 1 ) iyy = iyy + dims( 2 )

            if( .not. isInitGrid( pointMap( 1, ip ), iyy, izz, ib ) ) then

              call MakeLagrange( order, pointMap( 1, ip ), iyy, izz, uofx(:,:,:,ib), &
                              Pgrid( :, pointMap( 1, ip ), iyy, izz, ib ) )
              isInitGrid( pointMap( 1, ip ), iyy, izz, ib ) = .true.
            endif

          enddo ! iy
        enddo ! iz

        do iz = 1, order
          izz = pointMap( 3, ip ) + iz - 1 - offset
          if( izz .gt. dims( 3 ) ) izz = izz - dims( 3 )
          if( izz .lt. 1 ) izz = izz + dims( 3 )

          do iy = 1, order
            iyy = pointMap( 2, ip ) + iy - 1 - offset
            if( iyy .gt. dims( 2 ) ) iyy = iyy - dims( 2 )
            if( iyy .lt. 1 ) iyy = iyy + dims( 2 )

            P(iy,iz) = evalLagrange( order, distanceMap( 1, ip ), dx, & 
                                     Pgrid( :, pointMap( 1, ip ), iyy, izz, ib ) )
          enddo
        enddo


        do iz = 1, order
          call makeLagrange( order, P(:,iz), QGrid(:,iz) )
          Q(iz) = evalLagrange( order, distanceMap( 2, ip ), dy, Qgrid(:,iz) )
        enddo

        call makeLagrange( order, Q, RGrid )
        R = evalLagrange( order, distanceMap( 3, ip ), dz, Rgrid )
!
        if( wvfn%isSplit ) then
          wvfn%real_wvfn( ip, ib + iband - 1, 1 ) = R
        else
          wvfn%wvfn( ip, ib + iband - 1, 1 ) = R
        endif

      enddo ! ip
    enddo ! ib
!$OMP END DO NOWAIT

    endif
    if( allocated( P ) ) deallocate( P )
    if( allocated( Q ) ) deallocate( Q )
    if( allocated( Qgrid ) ) deallocate( Qgrid )
    if( allocated( Rgrid ) ) deallocate( Rgrid )
!$OMP END PARALLEL
    ierr = allocErr

    deallocate( pointMap, distanceMap )
!    deallocate( P, Q, QGrid, RGrid, pointMap, distanceMap )


  end subroutine swl_RealDoLagrange
    

  subroutine swl_ComplexDoLagrange( order, npts, nbands, iband, uofx, Pgrid, isInitGrid, & 
                                    avecs, qcart, posn, wvfn, ierr )
    use ocean_constants, only : pi_dp
    use ocean_mpi, only : myid
    use ocean_interpolate
    use screen_wavefunction, only : screen_wvfn
    integer, intent( in ) :: order, npts, nbands, iband
    real(DP), intent( in ) :: avecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofx( :, :, :, : )
    compleX(DP), intent( inout ) :: Pgrid( :, :, :, :, : )
    logical, intent( inout ) :: isInitGrid( :, :, :, : )
    real(DP), intent( in ) :: posn( 3, npts )
    type( screen_wvfn ), intent( inout ) :: wvfn
!    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr
    !
!    complex(DP), allocatable :: temp_wavefunctions( :, : )
    complex(DP), allocatable :: phase(:), P(:,:), QGrid(:,:), Q(:), RGrid(:) !, PGrid(:,:,:,:)
    real(DP), allocatable :: distanceMap(:,:) 
    integer, allocatable :: pointMap(:,:)
!    logical, allocatable :: isInitGrid(:,:,:)
    !
    complex(DP) :: R, C
    real(DP) :: dx, dy, dz, rvec(3), phse, invAvecs(3,3)
    integer :: dims(3), ib, ip, i, j, iy, iz, iyy, izz, offset
    integer :: allocErr, threadErr


    allocate( pointMap( 3, npts ), distanceMap( 3, npts ), phase( npts ), stat=ierr )
    if( ierr .ne. 0 ) return

    ! This should be hoisted and put in system
    call inv3x3( avecs, invAvecs, ierr )
    if( ierr .ne. 0 ) return

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )

!    if( iband .eq. 1 ) write(1000+myid,'(A,3(I8,1X))') 'x-dims', dims(:)
#ifdef PRINTLOG
    if( iband .eq. 1 ) write(1000+myid, '(A,6(F20.14,1X))' ) 'posn', posn(:,1), qcart(:)
#endif
    do ip = 1, npts
!      rvec(:) = i2pi * matmul( bvecs, posn(:,ip) )
      do j = 1, 3
        rvec( j ) = dot_product( invAvecs( :, j ), posn( :, ip ) )
      enddo

      phse = dot_product( qcart(:), posn(:,ip) )
      do i = 1, 3
        do while( rvec(i) .gt. 1.0_DP )
          rvec(i) = rvec(i) - 1.0_DP
!          phse = phse + pi_dp
        end do
        do while( rvec(i) .lt. 0.0_DP )
          rvec(i) = rvec(i) + 1.0_DP
!          phse = phse - pi_dp
        end do
      enddo
      phase( ip ) = cmplx( dcos(phse), dsin(phse), DP )
!      phase( ip ) = cmplx( dcos(phse), -dsin(phse), DP )


!      pointMap( :, 2, ip ) = nint(  rvec( : ) * real( dims(:), DP ) ) + 1


      ! For fourth order we want index=2 to be just below
      pointMap( :, ip ) = 1 + floor( rvec( : ) * real( dims(:), DP ) )
      do j = 1, 3
        if( pointMap( j, ip ) .lt. 1 ) pointMap( j, ip ) = pointMap( j, ip ) + dims(j)
        if( pointMap( j, ip ) .gt. dims(j) ) pointMap( j, ip ) = pointMap( j, ip ) - dims(j)
      enddo


      ! distance is mapped to point 2 still
      distanceMap(:,ip) = ( rvec( : ) * real( dims(:), DP ) - floor( rvec( : ) * real( dims(:), DP ) ) ) &
                        / real(dims( : ), DP )
    enddo

    ! Need to find the offset
    ! pointMap should point to the central value, which is round to nearest for odd-order, but
    ! round to floor for even. 
    if( mod( order, 2 ) .eq. 1 ) then
      offset = order / 2
    else
      offset = order / 2 - 1
    endif

    ! These two, isInitGrid and PGrid, allow for the possiblity of re-use at the cost of storage
    ! The amount of computation and data fetching is greatly reduced if we can re-use, and the 
    ! re-used array is in order (whereas sometimes we'll wander around the PBC of the Bloch functions).
!    allocate( isInitGrid( dims(1), dims(2), dims(3) ), PGrid( order, dims(1), dims(2), dims(3) ) )
    dx = 1.0_dp / dims( 1 )
    dy = 1.0_dp / dims( 2 )
    dz = 1.0_dp / dims( 3 )

    allocErr = 0
!$OMP PARALLEL DEFAULT( NONE ) &
!$OMP SHARED( order, nbands, npts, pointMap, offset, dx, dy, dz, isInitGrid, uofx, Pgrid ) &
!$OMP SHARED( wvfn, distanceMap, iband, dims, phase, allocErr ) &
!$OMP PRIVATE( P, QGrid, Q, RGrid, threadErr ) &
!$OMP PRIVATE( ib, ip, iz, iy, izz, iyy, R, C )

    allocate( P(order,order), QGrid(order,order), Q(order), RGrid(order), STAT=threadErr )
    ! All threads must make the same decision before the band worksharing loop.
    if( threadErr .ne. 0 ) then
!$OMP CRITICAL
      allocErr = max( allocErr, abs( threadErr ) )
!$OMP END CRITICAL
    endif
!$OMP BARRIER
    if( allocErr .eq. 0 ) then

!$OMP DO SCHEDULE( STATIC )
    do ib = 1, nbands
      ! New band, nothing is correct
!      isInitGrid(:,:,:) = .false.
!      if( .not. wvfn%isSplit ) wavefunctions(:) => wvfn%wvfn(:,ib,1)

      do ip = 1, npts

        do iz = 0, order - 1
          izz = pointMap( 3, ip ) + iz - offset
          if( izz .gt. dims( 3 ) ) izz = izz - dims( 3 )
          if( izz .lt. 1 ) izz = izz + dims( 3 )

          do iy = 0, order - 1
            iyy = pointMap( 2, ip ) + iy - offset
            if( iyy .gt. dims( 2 ) ) iyy = iyy - dims( 2 )
            if( iyy .lt. 1 ) iyy = iyy + dims( 2 )

            if( .not. isInitGrid( pointMap( 1, ip ), iyy, izz, ib ) ) then
              
              call MakeLagrange( order, pointMap( 1, ip ), iyy, izz, uofx(:,:,:,ib), & 
                              Pgrid( :, pointMap( 1, ip ), iyy, izz, ib ) )
              isInitGrid( pointMap( 1, ip ), iyy, izz, ib ) = .true.
            endif

          enddo ! iy
        enddo ! iz

        do iz = 1, order
          izz = pointMap( 3, ip ) + iz - 1 - offset
          if( izz .gt. dims( 3 ) ) izz = izz - dims( 3 )
          if( izz .lt. 1 ) izz = izz + dims( 3 )

          do iy = 1, order
            iyy = pointMap( 2, ip ) + iy - 1 - offset
            if( iyy .gt. dims( 2 ) ) iyy = iyy - dims( 2 )
            if( iyy .lt. 1 ) iyy = iyy + dims( 2 )

            P(iy,iz) = evalLagrange( order, distanceMap( 1, ip ), dx, & 
                       Pgrid( :, pointMap( 1, ip ), iyy, izz, ib ) )
          enddo
        enddo


        do iz = 1, order
          call makeLagrange( order, P(:,iz), QGrid(:,iz) )
          Q(iz) = evalLagrange( order, distanceMap( 2, ip ), dy, Qgrid(:,iz) )
        enddo

        call makeLagrange( order, Q, RGrid )
        R = evalLagrange( order, distanceMap( 3, ip ), dz, Rgrid )

        if( wvfn%isSplit ) then
          C = R * phase( ip )
          wvfn%real_wvfn( ip, ib + iband - 1, 1 ) = real( C, DP )
          if( .not. wvfn%isGamma ) wvfn%imag_wvfn( ip, ib + iband - 1, 1 ) = aimag( C )
        else
          wvfn%wvfn( ip, ib + iband - 1, 1 ) = R * phase( ip )
        endif
!        wavefunctions( ip, ib ) = R * phase( ip )
!        wavefunctions( ip ) = R * phase( ip )

      enddo ! ip

    enddo ! ib
!$OMP END DO NOWAIT

    endif
    if( allocated( P ) ) deallocate( P )
    if( allocated( Q ) ) deallocate( Q )
    if( allocated( Qgrid ) ) deallocate( Qgrid )
    if( allocated( Rgrid ) ) deallocate( Rgrid )
!$OMP END PARALLEL
    ierr = allocErr
    deallocate( pointMap, phase )


!#ifdef DEBUG
!    write( fnam, '' ) '.wvfn', iq, ib + iband -1
!    open(unit=99, file=fnam, form='formatted', status='unknown' )
!    rad = posn(
!#endif


  end subroutine swl_ComplexDoLagrange

  subroutine swl_Lagrange4th( npts, nbands, uofx, bvecs, qcart, posn, wavefunctions, ierr )
    use ocean_constants, only : pi_dp
    use ocean_mpi, only : myid
    integer, intent( in ) :: npts, nbands
    real(DP), intent( in ) :: bvecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofx( :, :, :, : )
    real(DP), intent( in ) :: posn( 3, npts )
    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr

!    complex(DP) :: c00, c01, c10, c11, c0, c1, c
    complex(DP) :: R, Rgrid(4), Q(4), QGrid(4,4), P(4,4)
    real(DP) :: dx, dy, dz
    real(DP) :: rvec(3), i2pi, phse
    integer :: dims(3), ib, ip, i, j, iy, iz

    real(DP), allocatable :: distanceMap( :, : )
    complex(DP), allocatable :: phase( : ), Pgrid( :,:,:,:)
    integer, allocatable :: pointMap( :, :, : )
!    logical , allocatable :: phaseMap( : )
    logical, allocatable :: isInitGrid( :, : ,: )

    allocate( pointMap( 3, 4, npts ), distanceMap( 3, npts ), phase( npts ), stat=ierr )
    if( ierr .ne. 0 ) return

    i2pi = 1.0_DP / ( 2.0_DP * PI_DP )

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )

#ifdef PRINTLOG
    write(1000+myid,'(A,3(I8,1X))') 'x-dims', dims(:)
#endif
    do ip = 1, npts
      rvec(:) = i2pi * matmul( bvecs, posn(:,ip) )

      phse = dot_product( qcart(:), posn(:,ip) )
      do i = 1, 3
        do while( rvec(i) .gt. 1.0_DP )
          rvec(i) = rvec(i) - 1.0_DP
        end do
        do while( rvec(i) .lt. 0.0_DP )
          rvec(i) = rvec(i) + 1.0_DP
        end do
      enddo
      phase( ip ) = cmplx( dcos(phse), dsin(phse), DP )


!      pointMap( :, 2, ip ) = nint(  rvec( : ) * real( dims(:), DP ) ) + 1


      ! For fourth order we want index=2 to be just below
      pointMap( :, 2, ip ) = 1 + floor( rvec( : ) * real( dims(:), DP ) )
      pointMap( :, 1, ip ) = pointMap( :, 2, ip ) - 1
      pointMap( :, 3, ip ) = pointMap( :, 2, ip ) + 1
      pointMap( :, 4, ip ) = pointMap( :, 2, ip ) + 2
      do i = 1, 4
        do j = 1, 3
          if( pointMap( j, i, ip ) .lt. 1 ) pointMap( j, i, ip ) = pointMap( j, i, ip ) + dims(j)
          if( pointMap( j, i, ip ) .gt. dims(j) ) pointMap( j, i, ip ) = pointMap( j, i, ip ) - dims(j)
        enddo
      enddo


      ! distance is mapped to point 2 still
      distanceMap(:,ip) = ( rvec( : ) * real( dims(:), DP ) - floor( rvec( : ) * real( dims(:), DP ) ) ) & 
                        / real(dims( : ), DP )

    enddo

    allocate( isInitGrid( dims(1), dims(2), dims(3) ), PGrid( 4, dims(1), dims(2), dims(3) ) )
    dx = 1.0_dp / dims( 1 )
    dy = 1.0_dp / dims( 2 )
    dz = 1.0_dp / dims( 3 )   

    do ib = 1, nbands
      isInitGrid(:,:,:) = .false.

      do ip = 1, npts

        ! First determine the x-dimension factors 
        do iz = 1, 4
          do iy = 1, 4
            if( .not. isInitGrid( pointMap( 1, 2, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) ) then
              
              call makeP4( pointMap( 1, 1, ip ), pointMap( 1, 2, ip ), pointMap( 1, 3, ip ), pointMap( 1, 4, ip ), &
                           pointMap( 2, iy, ip ), pointMap( 3, iz, ip ), 1.0_dp, uofx(:,:,:,ib), &
                           PGrid( :, pointMap( 1, 2, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) )
              
              isInitGrid( pointMap( 1, 2, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) = .true.
            endif 
          enddo
        enddo


        ! Now figure out the Ps
        do iz = 1, 4
          do iy = 1, 4
            P(iy,iz) = evalP4( distanceMap( 1, ip )/dx, & 
                       PGrid( :, pointMap( 1, 2, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) )
          enddo
        enddo

        ! Now the Qs
        do iz = 1, 4
          call makeP4simple( 1.0_dp, P(:,iz), QGrid(:,iz) )
          Q(iz) = evalP4( distanceMap( 2, ip )/dy, QGrid(:,iz ) )
        enddo 


        call makeP4Simple( 1.0_dp, Q(:), RGrid(:) )
        R = evalP4( distanceMap( 3, ip )/dz, RGrid(:) )
        wavefunctions( ip, ib ) = R * phase( ip )

!        if( ib .gt. 200 .and. ib .lt. 208 ) then
!          write(2001,'(5(E20.10,1X))') posn(:,ip), wavefunctions( ip, ib )
!        endif
          

      enddo

#if 0
          write(wvfnfile, '(A,I8.8)' ) 'wvf4', ib
          open( unit=99, file=wvfnfile, form='formatted' )
          rewind( 99 )
          do ip = 1, npts
            write(99,'(5(E20.10,1X))') posn(:,ip), wavefunctions( ip, ib )
          enddo
          close( 99 )
    ierr = 1
#endif
!      if( ib .gt. 200 .and. ib .lt. 208 ) then
!        write(2001,*) ''
!        write(2001,*) ''
!      endif

    enddo

    deallocate( isInitGrid, PGrid, pointMap, phase )

  end subroutine swl_Lagrange4th


  subroutine swl_Lagrange5th( npts, nbands, uofx, bvecs, qcart, posn, wavefunctions, ierr )
    use ocean_constants, only : pi_dp
    use ocean_mpi, only : myid
    integer, intent( in ) :: npts, nbands
    real(DP), intent( in ) :: bvecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofx( :, :, :, : )
    real(DP), intent( in ) :: posn( 3, npts )
    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr

!    complex(DP) :: c00, c01, c10, c11, c0, c1, c
    complex(DP) :: R, Rgrid(5), Q(5), QGrid(5,5), P(5,5)
    real(DP) :: dx, dy, dz
    real(DP) :: rvec(3), i2pi, phse, dxtemp
    integer :: dims(3), ib, ip, i, j, iy, iz

    real(DP), allocatable :: distanceMap( :, : )
    complex(DP), allocatable :: phase( : ), Pgrid( :,:,:,:)
    integer, allocatable :: pointMap( :, :, : )
!    logical , allocatable :: phaseMap( : )
    logical, allocatable :: isInitGrid( :, : ,: )
    character(len=12):: wvfnfile

    allocate( pointMap( 3, 5, npts ), distanceMap( 3, npts ), phase( npts ), stat=ierr )
    if( ierr .ne. 0 ) return

    i2pi = 1.0_DP / ( 2.0_DP * PI_DP )

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )

#ifdef PRINTLOG
    write(1000+myid,'(A,3(I8,1X))') 'x-dims', dims(:)
#endif
    do ip = 1, npts
      rvec(:) = i2pi * matmul( bvecs, posn(:,ip) )

      phse = dot_product( qcart(:), posn(:,ip) )
      do i = 1, 3
        do while( rvec(i) .gt. 1.0_DP )
          rvec(i) = rvec(i) - 1.0_DP
        end do
        do while( rvec(i) .lt. 0.0_DP )
          rvec(i) = rvec(i) + 1.0_DP
        end do
      enddo
      phase( ip ) = cmplx( dcos(phse), dsin(phse), DP )


!      pointMap( :, 2, ip ) = nint(  rvec( : ) * real( dims(:), DP ) ) + 1


      ! For fifth order we want index=3 to be closest
      pointMap( :, 3, ip ) = nint(  rvec( : ) * real( dims(:), DP ) ) + 1
      pointMap( :, 1, ip ) = pointMap( :, 3, ip ) - 2
      pointMap( :, 2, ip ) = pointMap( :, 3, ip ) - 1
      pointMap( :, 4, ip ) = pointMap( :, 3, ip ) + 1
      pointMap( :, 5, ip ) = pointMap( :, 3, ip ) + 2
      do i = 1, 5
        do j = 1, 3
          if( pointMap( j, i, ip ) .lt. 1 ) pointMap( j, i, ip ) = pointMap( j, i, ip ) + dims(j)
          if( pointMap( j, i, ip ) .gt. dims(j) ) pointMap( j, i, ip ) = pointMap( j, i, ip ) - dims(j)
        enddo
      enddo


      ! distance is mapped to point 3
!      distanceMap(:,ip) = ( rvec( : ) * real( dims(:), DP ) - nint( rvec( : ) * real( dims(:), DP ) ) ) &
!                        / real(dims( : ), DP )
      distanceMap(:,ip) = ( rvec( : ) - real( nint( rvec( : ) * real( dims(:), DP ) ), DP  ) &
                        / real(dims( : ), DP ) )

    enddo

    allocate( isInitGrid( dims(1), dims(2), dims(3) ), PGrid( 5, dims(1), dims(2), dims(3) ) )
    dx = 1.0_dp / real(dims( 1 ),DP)
    dy = 1.0_dp / real(dims( 2 ),DP)
    dz = 1.0_dp / real(dims( 3 ),DP)

    do ib = 1, nbands
      isInitGrid(:,:,:) = .false.
      PGrid( :,:,:,: ) = 0.0_dp

      do ip = 1, npts

        ! First determine the x-dimension factors 
        do iz = 1, 5
          do iy = 1, 5
            if( .not. isInitGrid( pointMap( 1, 3, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) ) then

              call makeP5( pointMap( 1, 1, ip ), pointMap( 1, 2, ip ), pointMap( 1, 3, ip ), & 
                           pointMap( 1, 4, ip ), pointMap( 1, 5, ip ), &
                           pointMap( 2, iy, ip ), pointMap( 3, iz, ip ), dx, uofx(:,:,:,ib), &
                           PGrid( :, pointMap( 1, 3, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) )

              isInitGrid( pointMap( 1, 3, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) = .true.
            endif
          enddo
        enddo


        ! Now figure out the Ps
        dxtemp = distanceMap( 1, ip ) / dx
        do iz = 1, 5
          do iy = 1, 5
            P(iy,iz) = evalP5( dxtemp, & !distanceMap( 1, ip ), &
                       PGrid( :, pointMap( 1, 3, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) )
          enddo
        enddo

        ! Now the Qs
        dxtemp = distanceMap( 2, ip ) / dy
        do iz = 1, 5
          call makeP5simple( dy, P(:,iz), QGrid(:,iz) )
          Q(iz) = evalP5( dxtemp, QGrid(:,iz ) )
!          Q(iz) = evalP5( distanceMap( 2, ip ), QGrid(:,iz ) )
        enddo


        dxtemp = distanceMap( 3, ip ) / dz
        call makeP5Simple( dz, Q(:), RGrid(:) )
!        R = evalP5( distanceMap( 3, ip ), RGrid(:) )
        R = evalP5( dxtemp, RGrid(:) )
        wavefunctions( ip, ib ) = R * phase( ip )


      enddo

          write(wvfnfile, '(A,I8.8)' ) 'wvf5', ib
          open( unit=99, file=wvfnfile, form='formatted' )
          rewind( 99 )
          do ip = 1, npts
            write(99,'(5(E20.10,1X),3(F20.10,1x))') posn(:,ip), wavefunctions( ip, ib ), &
              distanceMap(1,ip)/dx, distanceMap(2,ip)/dy, distanceMap(3,ip)/dz
          enddo
          close( 99 )

    enddo

    deallocate( isInitGrid, PGrid, pointMap, phase )
    ierr = 1

  end subroutine swl_Lagrange5th

  subroutine swl_Lagrange6th( npts, nbands, uofx, bvecs, qcart, posn, wavefunctions, ierr )
    use ocean_constants, only : pi_dp
    use ocean_mpi, only : myid
    integer, intent( in ) :: npts, nbands
    real(DP), intent( in ) :: bvecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofx( :, :, :, : )
    real(DP), intent( in ) :: posn( 3, npts )
    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr

!    complex(DP) :: c00, c01, c10, c11, c0, c1, c
    complex(DP) :: R, Rgrid(6), Q(6), QGrid(6,6), P(6,6)
    real(DP) :: rvec(3), i2pi, phse
    integer :: dims(3), ib, ip, i, j, iy, iz

    real(DP), allocatable :: distanceMap( :, : )
    complex(DP), allocatable :: phase( : ), Pgrid( :,:,:,:)
    integer, allocatable :: pointMap( :, :, : )
!    logical , allocatable :: phaseMap( : )
    logical, allocatable :: isInitGrid( :, : ,: )
    character(len=12) :: wvfnfile

    allocate( pointMap( 3, 6, npts ), distanceMap( 3, npts ), phase( npts ), stat=ierr )
    if( ierr .ne. 0 ) return

    i2pi = 1.0_DP / ( 2.0_DP * PI_DP )

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )

#ifdef PRINTLOG
    write(1000+myid,'(A,3(I8,1X))') 'x-dims', dims(:)
#endif
    do ip = 1, npts
      rvec(:) = i2pi * matmul( bvecs, posn(:,ip) )

      phse = dot_product( qcart(:), posn(:,ip) )
      do i = 1, 3
        do while( rvec(i) .gt. 1.0_DP )
          rvec(i) = rvec(i) - 1.0_DP
        end do
        do while( rvec(i) .lt. 0.0_DP )
          rvec(i) = rvec(i) + 1.0_DP
        end do
      enddo
      phase( ip ) = cmplx( dcos(phse), dsin(phse), DP )


!      pointMap( :, 2, ip ) = nint(  rvec( : ) * real( dims(:), DP ) ) + 1


      ! For sixth order (even) we want to be just below
      pointMap( :, 3, ip ) = 1 + floor( rvec( : ) * real( dims(:), DP ) )
      pointMap( :, 1, ip ) = pointMap( :, 3, ip ) - 2
      pointMap( :, 2, ip ) = pointMap( :, 3, ip ) - 1
      pointMap( :, 4, ip ) = pointMap( :, 3, ip ) + 1
      pointMap( :, 5, ip ) = pointMap( :, 3, ip ) + 2
      pointMap( :, 6, ip ) = pointMap( :, 3, ip ) + 3

      do i = 1, 6
        do j = 1, 3
          if( pointMap( j, i, ip ) .lt. 1 ) pointMap( j, i, ip ) = pointMap( j, i, ip ) + dims(j)
          if( pointMap( j, i, ip ) .gt. dims(j) ) pointMap( j, i, ip ) = pointMap( j, i, ip ) - dims(j)
        enddo
      enddo

      ! distance is actual distance / delta 
!      distanceMap(:,ip) = ( rvec( : ) * real( dims(:), DP ) - floor( rvec( : ) * real( dims(:), DP ) ) ) &
!                        / real(dims( : ), DP )
      distanceMap(:,ip) = rvec( : ) * real( dims(:), DP ) - floor( rvec( : ) * real( dims(:), DP ) ) 

    enddo

    allocate( isInitGrid( dims(1), dims(2), dims(3) ), PGrid( 6, dims(1), dims(2), dims(3) ) )
!    dx = 1.0_dp / dims( 1 )
!    dy = 1.0_dp / dims( 2 )
!    dz = 1.0_dp / dims( 3 )

    do ib = 1, nbands
      isInitGrid(:,:,:) = .false.

      do ip = 1, npts

        ! First determine the x-dimension factors 
        do iz = 1, 6
          do iy = 1, 6
            if( .not. isInitGrid( pointMap( 1, 1, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) ) then

              call makeP6( pointMap( 1, 1, ip ), pointMap( 1, 2, ip ), pointMap( 1, 3, ip ), & 
                           pointMap( 1, 4, ip ), pointMap( 1, 5, ip ), pointMap( 1, 6, ip ), &
                           pointMap( 2, iy, ip ), pointMap( 3, iz, ip ), uofx(:,:,:,ib), &
                           PGrid( :, pointMap( 1, 1, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) )

              isInitGrid( pointMap( 1, 1, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) = .true.
            endif
          enddo
        enddo


        ! Now figure out the Ps
        do iz = 1, 6
          do iy = 1, 6
            P(iy,iz) = evalP6( distanceMap( 1, ip ), &
                       PGrid( :, pointMap( 1, 1, ip ), pointMap( 2, iy, ip ), pointMap( 3, iz, ip ) ) )
          enddo
        enddo

        ! Now the Qs
        do iz = 1, 6
          call makeP6simple( P(:,iz), QGrid(:,iz) )
          Q(iz) = evalP6( distanceMap( 2, ip ), QGrid(:,iz ) )
        enddo


        call makeP6Simple( Q(:), RGrid(:) )
        R = evalP6( distanceMap( 3, ip ), RGrid(:) )
        wavefunctions( ip, ib ) = R * phase( ip )

!        if( ib .gt. 200 .and. ib .lt. 208 ) then
!          write(2001,'(5(E20.10,1X))') posn(:,ip), wavefunctions( ip, ib )
!        endif


      enddo

#if 1
          write(wvfnfile, '(A,I8.8)' ) 'wvf6', ib
          open( unit=99, file=wvfnfile, form='formatted' )
          rewind( 99 )
          do ip = 1, npts
            write(99,'(5(E20.10,1X))') posn(:,ip), wavefunctions( ip, ib )
          enddo
          close( 99 )
    ierr = 1
#endif
!      if( ib .gt. 200 .and. ib .lt. 208 ) then
!        write(2001,*) ''
!        write(2001,*) ''
!      endif

    enddo

    deallocate( isInitGrid, PGrid, pointMap, phase )

  end subroutine swl_Lagrange6th

  function evalP6( x, Pgrid )
    real(dp), intent( in ) :: x
    complex(dp), intent( in ) :: Pgrid( 6 )
    complex(dp) :: evalP6
    !
    evalP6 = Pgrid(1) + x * Pgrid(2) + x*x*Pgrid(3) + x*x*x*Pgrid(4) &
           + x*x*x*x*Pgrid(5) + x*x*x*x*x*x*Pgrid(6)
  end function evalP6

  subroutine makeP6simple( inData, P )
    complex( dp ), intent( in ) :: inData(:)
    complex( dp ), intent( inout ) :: P( 6 )

    complex( dp ) :: y1, y2, y3, y4, y5, y6

    y1 = inData(1)
    y2 = inData(2)
    y3 = inData(3)
    y4 = inData(4)
    y5 = inData(5)
    y6 = inData(6)

    P(1) = y3
    P(2) = 0.05_dp * y1 - 0.5_dp * y2 - (1.0_dp/3.0_dp) * y3 + y4 - 0.25_dp * y5 + 0.05_dp * y6
    P(3) = (-1.0_dp / 24.0_dp)*y1 + (2.0_dp/3.0_dp) * y2 - 1.25_dp * y3 + (2.0_dp/3.0_dp) * y4 &
         - (1.0_dp / 24.0_dp)*y5
    P(4) = (-1.0_dp / 24.0_dp)*y1 - (1.0_dp / 24.0_dp)*y2 + (5.0_dp/12.0_dp)*y3 &
         - (7.0_dp/12.0_dp)*y4 + (7.0_dp/24.0_dp)*y5 - (1.0_dp/24.0_dp)*y6
    P(5) = (1.0_dp/24.0_dp)*y1 - (1.0_dp/6.0_dp)*y2 + 0.25_dp * y3 - (1.0_dp/6.0_dp)*y4 + (1.0_dp/24.0_dp)*y5
    P(6) = (-1.0_dp/120.0_dp)*y1 + (1.0_dp/24.0_dp)*y2 - (1.0_dp/12.0_dp)*y3 + (1.0_dp/12.0_dp)*y4 &
         - (1.0_dp/24.0_dp)*y5 + (1.0_dp/120.0_dp)*y6

  end subroutine makeP6simple

  subroutine makeP6( ix1, ix2, ix3, ix4, ix5, ix6, iy, iz, uofx, P )
    integer, intent( in ) :: ix1, ix2, ix3, ix4, ix5, ix6, iy, iz
    complex( dp ), intent( in ) :: uofx(:,:,:)
    complex( dp ), intent( inout ) :: P( 6 )

    complex( dp ) :: Q(6)

    Q(1) = uofx(ix1,iy,iz)
    Q(2) = uofx(ix2,iy,iz)
    Q(3) = uofx(ix3,iy,iz)
    Q(4) = uofx(ix4,iy,iz)
    Q(5) = uofx(ix5,iy,iz)
    Q(6) = uofx(ix6,iy,iz)

    call makeP6simple( Q, P )
  end subroutine makeP6

  function evalP4( x, Pgrid )
    real(dp), intent( in ) :: x
    complex(dp), intent( in ) :: Pgrid( 4 )
    complex(dp) :: evalP4
    !
    evalP4 = Pgrid(1) + x * Pgrid(2) + x*x*Pgrid(3) + x*x*x*Pgrid(4)
  end function evalP4

  subroutine makeP4simple( dx, inData, Qgrid )
    real( dp ), intent( in ) :: dx
    complex( dp ), intent( in ) :: inData(:)
    complex( dp ), intent( inout ) :: Qgrid( 4 )

    real( dp ) :: dx1, dx2, dx3
    complex( dp ) :: y1, y2, y3, y4

    y1 = inData(1)
    y2 = inData(2)
    y3 = inData(3)
    y4 = inData(4)

    dx1 = 1.0_dp / dx
    dx2 = 1.0_dp / ( dx * dx )
    dx3 = 1.0_dp / ( dx * dx * dx )

    Qgrid( 1 ) = y2
    Qgrid( 2 ) = dx1 * ( -y1/3.0_dp - y2 / 2.0_dp + y3 - y4/6.0_dp )
    Qgrid( 3 ) = dx2 * ( y1/2.0_dp - y2 + y3/2.0_dp )
    Qgrid( 4 ) = dx3 * ( -y1/6.0_dp + y2/2.0_dp - y3/2.0_dp + y4 / 6.0_dp )

  end subroutine makeP4simple

  subroutine makeP4( ix1, ix2, ix3, ix4, iy, iz, dx, uofx, PGrid )
    integer, intent( in ) :: ix1, ix2, ix3, ix4, iy, iz
    real( dp ), intent( in ) :: dx
    complex( dp ), intent( in ) :: uofx(:,:,:)
    complex( dp ), intent( inout ) :: Pgrid( 4 )

    real( dp ) :: dx1, dx2, dx3
    complex( dp ) :: y1, y2, y3, y4

    y1 = uofx(ix1,iy,iz)
    y2 = uofx(ix2,iy,iz)
    y3 = uofx(ix3,iy,iz)
    y4 = uofx(ix4,iy,iz)

    dx1 = 1.0_dp / dx
    dx2 = 1.0_dp / ( dx * dx )
    dx3 = 1.0_dp / ( dx * dx * dx )

    Pgrid( 1 ) = y2
    Pgrid( 2 ) = dx1 * ( -y1/3.0_dp - y2 / 2.0_dp + y3 - y4/6.0_dp )
    Pgrid( 3 ) = dx2 * ( y1/2.0_dp - y2 + y3/2.0_dp )
    Pgrid( 4 ) = dx3 * ( -y1/6.0_dp + y2/2.0_dp - y3/2.0_dp + y4 / 6.0_dp )

  end subroutine makeP4


  function evalP5( x, Pgrid )
    real(dp), intent( in ) :: x
    complex(dp), intent( in ) :: Pgrid( 5 )
    complex(dp) :: evalP5
    !
    evalP5 = Pgrid(1) + x * Pgrid(2) + x*x*Pgrid(3) + x*x*x*Pgrid(4) + x*x*x*x*Pgrid(5)
  end function evalP5

  subroutine makeP5( ix1, ix2, ix3, ix4, ix5, iy, iz, dx, uofx, PGrid )
    integer, intent( in ) :: ix1, ix2, ix3, ix4, ix5, iy, iz
    real( dp ), intent( in ) :: dx
    complex( dp ), intent( in ) :: uofx(:,:,:)
    complex( dp ), intent( inout ) :: Pgrid( 5 )

    complex( dp ) :: dataHolder( 5 )

    
    dataHolder( 1 ) = uofx(ix1,iy,iz)
    dataHolder( 2 ) = uofx(ix2,iy,iz)
    dataHolder( 3 ) = uofx(ix3,iy,iz)
    dataHolder( 4 ) = uofx(ix4,iy,iz)
    dataHolder( 5 ) = uofx(ix5,iy,iz)

    call makeP5simple( dx, dataHolder, Pgrid )
  end subroutine makeP5


  ! x is centered around the third element
  subroutine makeP5simple( dx, inData, Qgrid )
    real( dp ), intent( in ) :: dx
    complex( dp ), intent( in ) :: inData(:)
    complex( dp ), intent( inout ) :: Qgrid( 5 )

    real( dp ) :: dx0, dx1, dx2, dx3, dx4
    complex( dp ) :: y1, y2, y3, y4, y5

    y1 = inData(1)
    y2 = inData(2)
    y3 = inData(3)
    y4 = inData(4)
    y5 = inData(5)

!    dx0 = 1.0dp
!    dx1 = 1.0_dp / dx
!    dx2 = 1.0_dp / ( dx * dx )
!    dx3 = 1.0_dp / ( dx * dx * dx )
!    dx4 = 1.0_dp / ( dx * dx * dx * dx)


!    dx0 = dx*dx
!    dx1 = dx
!    dx2 = 1.0_dp
!    dx3 = 1.0_dp / dx
!    dx4 = 1.0_dp / ( dx * dx )
 
    dx0 = 1.0_dp   
    dx1 = 1.0_dp   
    dx2 = 1.0_dp   
    dx3 = 1.0_dp   
    dx4 = 1.0_dp   

    Qgrid( 1 ) = y3 * dx0
    Qgrid( 2 ) = dx * ( y1/12.0_dp - y2 * 2.0_dp/3.0_dp + y4 * 2.0_dp/3.0_dp - y5/12.0_dp )
    Qgrid( 3 ) = -dx2 * ( y1/24.0_dp - y2 * 2.0_dp/3.0_dp + y3 * 5.0_dp/4.0_dp & 
                         - y4 * 2.0_dp/3.0_dp + y5 / 24.0_dp )
    Qgrid( 4 ) = dx3 * ( -y1/12.0_dp + y2/6.0_dp - y4/6.0_dp + y5/12.0_dp )
    Qgrid( 5 ) = dx4 * ( y1/24.0_dp - y2/6.0_dp + y3/4.0_dp - y4/6.0_dp + y5/24.0_dp )

  end subroutine makeP5simple


  subroutine swl_recpConvert( npts, nbands, uofx, bvecs, avecs, qcart, posn, wavefunctions, ierr )
!    use screen_system, only : physical_system, psys
    use ocean_constants, only : pi_dp
    use ocean_mpi, only : myid 
    integer, intent( in ) :: npts, nbands
    real(DP), intent( in ) :: bvecs(3,3), avecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofx( :, :, :, : )
    real(DP), intent( in ) :: posn( 3, npts )
    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    integer, intent( inout ) :: ierr

    complex(DP) :: c00, c01, c10, c11, c0, c1, c
    real(DP) :: rvec(3), i2pi, phse, dxtemp, dytemp, invAvecs(3,3)
    integer :: dims(3), ib, ip, i, j
  
    real(DP), allocatable :: distanceMap( :, : )
    complex(DP), allocatable :: phase( : )
    integer, allocatable :: pointMap( :, :, : )
!    logical , allocatable :: phaseMap( : )

    allocate( pointMap( 3, 2, npts ), distanceMap( 3, npts ), phase( npts ), stat=ierr )
    if( ierr .ne. 0 ) return

    ! This should be hoisted and put in system
    call inv3x3( avecs, invAvecs, ierr )
    if( ierr .ne. 0 ) return
    
    i2pi = 1.0_DP / ( 2.0_DP * PI_DP )

    dims(1) = size( uofx, 1 )
    dims(2) = size( uofx, 2 )
    dims(3) = size( uofx, 3 )

#ifdef PRINTLOG
    write(1000+myid,'(A,3(I8,1X))') 'x-dims', dims(:)
#endif
!    write(2000,'(3(I5,1X))') dims(:)
    do ip = 1, npts
!      rvec(:) = i2pi * matmul( transpose(bvecs), posn(:,ip) )
!      rvec(:) = 0.0_DP
      do j = 1, 3
        rvec( j ) = dot_product( invAvecs( :, j ), posn( :, ip ) )
      enddo

!      rvec = matmul( invAvecs, posn( :, ip ) )

!      write(6,*) posn(:,ip)
!      write(6,*) rvec(:)

!      i = sum( int( abs(rvec(:)) ) )
!      if( mod( i, 2 ) .eq. 0 ) then
!        phaseMap(ip) = .false. 
!      else
!        phaseMap(ip) = .true. 
!      endif

      phse = dot_product( qcart(:), posn(:,ip) )
      do i = 1, 3
        do while( rvec(i) .gt. 1.0_DP ) 
          rvec(i) = rvec(i) - 1.0_DP
!          phse = phse - PI_DP
        end do
        do while( rvec(i) .lt. 0.0_DP )
          rvec(i) = rvec(i) + 1.0_DP
!          phse = phse + PI_DP
        end do
      enddo
      phase( ip ) = cmplx( dcos(phse), dsin(phse), DP )
        
!      rvec(:) = mod(rvec(:),1.0_DP)
!      write(6,*) rvec(:)

      pointMap( :, 1, ip ) = 1 + floor( rvec( : ) * real( dims(:), DP ) )
      pointMap( :, 2, ip ) = pointMap( :, 1, ip ) + 1
      do i = 1, 2
        do j = 1, 3
          if( pointMap( j, i, ip ) .lt. 1 ) pointMap( j, i, ip ) = pointMap( j, i, ip ) + dims(j)
          if( pointMap( j, i, ip ) .gt. dims(j) ) pointMap( j, i, ip ) = pointMap( j, i, ip ) - dims(j)
        enddo
      enddo

      distanceMap(:,ip) = rvec( : ) * real( dims(:), DP ) - floor( rvec( : ) * real( dims(:), DP ) )

!      phase(ip) = 1.0_DP
!      write(4000+myid,'(6(F10.6,1X),3(I5,1X),9(F10.6,1X))') posn(1,ip)/8.49790929909_DP, posn(2,ip)/14.7188106641359_DP, &
!        posn(3,ip)/13.83487375071_DP, rvec(:), pointMap(:,1,ip), &
!        real(pointMap(:,1,ip)-1, DP)/dims(:), real(pointMap(:,2,ip)-1, DP)/dims(:), distanceMap(:,ip)
    enddo


!    flush(2000)

    do ib = 1, nbands
      do ip = 1, npts

        dxtemp = 1.0_DP - distanceMap( 1, ip )
        dytemp = 1.0_DP - distanceMap( 2, ip )
        c00 = uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ) * dxtemp &
            + uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ) * distanceMap( 1, ip )
        c10 = uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ) * dxtemp &
            + uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ) * distanceMap( 1, ip )
        c01 = uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ) * dxtemp &
            + uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ) * distanceMap( 1, ip )
        c11 = uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ) * dxtemp &
            + uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ) * distanceMap( 1, ip )

        c0  = c00 * dytemp + c10 * distanceMap( 2, ip )
        c1  = c01 * dytemp + c11 * distanceMap( 2, ip )

        c   = c0 * ( 1.0_DP - distanceMap( 3, ip ) ) + c1 * distanceMap( 3, ip )
        wavefunctions( ip, ib ) = phase( ip ) * c

        if( ib .eq. 208 ) then 
          write(2001,'(5(E20.10,1X))') posn(:,ip), wavefunctions( ip, ib )
#if 0
     write(2003,'(3(I3,1X),16(E9.2,1X))') pointMap( :, 1, ip ), &
        uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ) * phase(ip), &
        uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ) * phase(ip), &
        uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ) * phase(ip), &
        uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ) * phase(ip), &
        uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ) * phase(ip), &
        uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ) * phase(ip), &
        uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ) * phase(ip), &
        uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ) * phase(ip)


            write(2004,'(2(E20.10,1X))') 0.125_DP * &
       (uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ) * phase(ip)+ &
        uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ) * phase(ip)+ &
        uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ) * phase(ip)+ &
        uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ) * phase(ip)+ &
        uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ) * phase(ip)+ &
        uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ) * phase(ip)+ &
        uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ) * phase(ip)+ &
        uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ) * phase(ip) )

          write(2005,'(2(E20.10,1X))') &
          min( real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ), DP) ), &
          max( real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 1, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 1, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 1, ip ), pointMap( 3, 2, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 2, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ), DP), &
               real( uofx( pointMap( 1, 1, ip ), pointMap( 2, 2, ip ), pointMap( 3, 2, ip ), ib ), DP) )
#endif

          endif



      enddo
      write(2001,*) ''
      write(2001,*) ''
    enddo

    deallocate( pointMap, distanceMap, phase )    

  end subroutine  swl_recpConvert



  subroutine realu2_split( ngvecs, npts, nbands, uofg, gvecs, bvecs, qcart, &
                     posn, real_wavefunctions, ierr, imag_wavefunctions )
    integer, intent( inout ) :: ierr
    integer, intent( in ) :: ngvecs, npts, nbands
    integer, intent( in ) :: gvecs( 3, ngvecs )
    real(DP), intent( in ) :: bvecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofg( ngvecs, nbands )
    real(DP), intent( in ) :: posn( 3, npts )
    real(DP), intent( out ) :: real_wavefunctions( npts, nbands )
    real(DP), intent( out ), optional :: imag_wavefunctions( npts, nbands )
    !
    real(DP) :: prefac
    real(DP), allocatable, dimension(:,:) :: phse2, gplusq2, cos_phases, sin_phases, real_uofg, imag_uofg
    integer :: i, j, blockFactor, ii, ig_start, ig_stop, ig_width
    real(DP), parameter :: done = 1.0_DP
    real(DP), parameter :: mone = -1.0_DP
    real(DP), parameter :: dzero = 0.0_DP

    integer, parameter :: blockParameter = 512

    prefac = dzero
    blockFactor = min( blockParameter, ngvecs )
    allocate( cos_phases( npts, blockFactor ), sin_phases( npts, blockFactor ), STAT=ierr )
    if( ierr .ne. 0 ) return
    allocate( real_uofg( blockFactor, nbands ), imag_uofg( blockFactor, nbands ), STAT=ierr )
    if( ierr .ne. 0 ) return

    ! Need to block this for large cells or the memory requirement is too big
    allocate( gplusq2( 3, blockFactor ), phse2( npts, blockFactor ), STAT=ierr )
    if( ierr .ne. 0 ) return
    do ig_start = 1, ngvecs, blockParameter

      ig_stop = min( ngvecs, ig_start+blockParameter - 1 )
!      ig_width = min( blockParameter, ig_stop - ig_start + 1 )
      ig_width = ig_stop - ig_start + 1

      ii = 0
      do i = ig_start, ig_stop
        ii = ii + 1
        gplusq2(:,ii) = matmul( bvecs(:,:), real(gvecs( :, i ), DP ) ) + qcart(:)
      enddo

      call DGEMM( 'T', 'N', npts, ig_width, 3, 1.0_DP, posn, 3, gplusq2, 3, 0.0_DP, phse2, npts )
  


      real_uofg( 1:ig_width, : ) = real( uofg( ig_start:ig_stop, : ), DP )
      imag_uofg( 1:ig_width, : ) = aimag( uofg( ig_start:ig_stop, : ) )
      do ii = 1, ig_width
        do j = 1, npts
          cos_phases( j, ii ) = dcos(phse2(j,ii))
          sin_phases( j, ii ) = dsin(phse2(j,ii))
        enddo
      enddo


      call dgemm( 'N', 'N', npts, nbands, ig_width, done, cos_phases, npts, real_uofg, blockFactor, &
                  prefac, real_wavefunctions, npts )
      call dgemm( 'N', 'N', npts, nbands, ig_width, mone, sin_phases, npts, imag_uofg, blockFactor, &
                  done, real_wavefunctions, npts )

      if( present( imag_wavefunctions ) ) then
        call dgemm( 'N', 'N', npts, nbands, ig_width, done, sin_phases, npts, real_uofg, blockFactor, &
                    prefac, imag_wavefunctions, npts )
        call dgemm( 'N', 'N', npts, nbands, ig_width, done, cos_phases, npts, imag_uofg, blockFactor, &
                    done, imag_wavefunctions, npts )
      endif
      ! first time through we write over wavefunctions, every other time we add
      prefac = done

    enddo
    deallocate( gplusq2, phse2 )

    ! In the future store wavefunctions by real/imag?
    !  or have some more gamma-only stuff programmed in
!    wavefunctions(:,:) = real_wavefunctions(:,:)

    deallocate( real_uofg, imag_uofg )
    deallocate( cos_phases, sin_phases )
  end subroutine realu2_split


  subroutine realu2( ngvecs, npts, nbands, uofg, gvecs, bvecs, qcart, & 
                     posn, wavefunctions, ierr )
#ifdef MKL_VML
    include 'mkl_vml.f90'
#endif
    integer, intent( inout ) :: ierr
    integer, intent( in ) :: ngvecs, npts, nbands
    integer, intent( in ) :: gvecs( 3, ngvecs )
    real(DP), intent( in ) :: bvecs(3,3), qcart(3)
    complex(DP), intent( in ) :: uofg( ngvecs, nbands )
    real(DP), intent( in ) :: posn( 3, npts )
    complex(DP), intent( out ) :: wavefunctions( npts, nbands )
    !
    complex(DP), allocatable :: phases(:,:)
    complex(DP) :: prefac
    real(DP), allocatable :: phse2(:,:), gplusq2(:,:)
    integer :: i, j, blockFactor, ii, ig_start, ig_stop, ig_width
    complex(DP), parameter :: cone = 1.0_DP
    complex(DP), parameter :: czero = 0.0_DP
    real(DP), parameter :: done = 1.0_DP
    real(DP), parameter :: dzero = 0.0_DP

    integer, parameter :: blockParameter = 512

    prefac = czero
    blockFactor = min( blockParameter, ngvecs )
    allocate( phases( npts, blockFactor ), STAT=ierr )
    if( ierr .ne. 0 ) return


#if 0
    ! Need to block this for large cells or the memory requirement is too big
    do ig_start = 1, ngvecs, blockParameter

      ig_stop = min( ngvecs, ig_start+blockParameter - 1 )
      ig_width = min( blockParameter, ig_stop - ig_start + 1 )
    
!      do i = 1, ngvecs
      ii = 0
      do i = ig_start, ig_stop
        ii = ii + 1
        gcart(:) = matmul( bvecs(:,:), real(gvecs( :, i ), DP ) )
        gplusq(:) = gcart(:) + qcart( : )
        do j = 1, npts
          phse = dot_product( gplusq, posn(:, j ) )
          phases( j, ii ) = cmplx( dcos(phse), dsin(phse), DP )
        enddo
      enddo

      call zgemm( 'N', 'N', npts, nbands, ig_width, cone, phases, npts, uofg( ig_start, 1 ), ngvecs, &
                  prefac, wavefunctions, npts )
!      call zgemm( 'N', 'N', npts, nbands, ngvecs, cone, phases, npts, uofg, ngvecs, czero, &
!                  wavefunctions, npts )

      ! first time through we write over wavefunctions, every other time we add
      prefac = cone

    enddo
#else
    ! Need to block this for large cells or the memory requirement is too big
    allocate( gplusq2( 3, blockFactor ), phse2( npts, blockFactor ), STAT=ierr )
    if( ierr .ne. 0 ) return
    do ig_start = 1, ngvecs, blockFactor

      ig_stop = min( ngvecs, ig_start+blockFactor - 1 )
      ig_width = min( blockFactor, ig_stop - ig_start + 1 )

      ii = 0
      do i = ig_start, ig_stop
        ii = ii + 1
        gplusq2(:,ii) = matmul( bvecs(:,:), real(gvecs( :, i ), DP ) ) + qcart(:)
      enddo
!      call DGEMM( 'T', 'N', npts, ig_width, 3, 1.0_DP, gplusq2, 3, posn, 3, 0.0_DP, phse2, npts )
      call DGEMM( 'T', 'N', npts, ig_width, 3, 1.0_DP, posn, 3, gplusq2, 3, 0.0_DP, phse2, npts )


      
#ifdef MKL_VML
      call vmzCIS( npts*ig_width, phse2, phases, VML_EP )
#else
      do ii = 1, ig_width
        do j = 1, npts
!          phse2( j, ii ) = dot_product( gplusq2( :, ii ), posn( :, j ) )
          phases( j, ii ) = cmplx( dcos(phse2(j,ii)), dsin(phse2(j,ii)), DP )
        enddo
      enddo
#endif


      call zgemm( 'N', 'N', npts, nbands, ig_width, cone, phases, npts, uofg( ig_start, 1 ), ngvecs, &
                  prefac, wavefunctions, npts )

      ! first time through we write over wavefunctions, every other time we add
      prefac = cone

    enddo
    deallocate( gplusq2, phse2 )

#endif

#ifdef DEBUG2
        do j = 1, nbands
          write(wvfnfile, '(A,I8.8)' ) 'real', j
          open( unit=99, file=wvfnfile, form='formatted' )
          rewind( 99 )
          do i = 1, npts
            write(99,'(5(E20.10,1X))') posn(:,i), wavefunctions( i, j )
          enddo
          close( 99 )
        enddo
!    do j = 200, 207
!!      j = 208
!      do i = 1, npts
!        write(2002,'(5(E20.10,1X))') posn(:,i), wavefunctions( i, j )
!      enddo
!      write(2002,*) ''
!      write(2002,*) ''
!    enddo
#endif

    deallocate( phases )
  end subroutine realu2

  subroutine ylmeval( l, m, x, y, z, ylm, prefs )
    implicit none
    !
    integer, intent( in )  :: l, m
    !
    real( DP ), intent( in ) :: x, y, z, prefs( 0 : 1000 )
    complex( DP ), intent( out ) :: ylm
    !
    integer :: lam, j, mm
    real( DP ) :: r, rinv, xred, yred, zred, f
    real( DP ) :: u, u2, u3, u4, u5
    complex( DP ) :: rm1
    !
    if ( l .gt. 5 ) stop 'l .gt. 5 not yet allowed'
    !
    r = sqrt( x ** 2 + y ** 2 + z ** 2 )
    if ( r .eq. 0.d0 ) r = 1
    rinv = 1 / r
    xred = x * rinv
    yred = y * rinv
    zred = z * rinv
    !
    u = zred
    u2 = u * u
    u3 = u * u2
    u4 = u * u3
    u5 = u * u4
    !
    rm1 = -1
    rm1 = sqrt( rm1 )
    !
    mm = abs( m ) + 0.1
    lam = 10 * mm + l
    !
    select case( lam )
       !
    case( 00 )
       f =   1                                       !00
       !
    case( 11 )
       f = - 1                                       !11
    case( 01 )
       f =   u                                       !10
       !
    case( 22 )
       f =   3                                       !22
    case( 12 )
       f = - 3 * u                                   !21
    case( 02 )
       f =   ( 3 * u2 - 1 ) / 2                      !20
       !
    case( 33 )
       f = - 15                                      !33
    case( 23 )
       f =   15 * u                                  !32
    case( 13 )
       f = - ( 15 * u2 - 3 ) / 2                     !31
    case( 03 )
       f =   ( 5 * u3 - 3 * u ) / 2                  !30
       !
    case( 44 )
       f =   105                                     !44
    case( 34 )
       f = - 105 * u                                 !43
    case( 24 )
       f =   ( 105 * u2 - 15 ) / 2                   !42
    case( 14 )
       f = - ( 35 * u3 - 15 * u ) / 2                !41
    case( 04 )
       f =   ( 35 * u4 - 30 * u2 + 3 ) / 8           !40
       !
    case( 55 )
       f = - 945                                     !55
    case( 45 )
       f =   945 * u                                 !54
    case( 35 )
       f = - ( 945 * u2 - 105 ) / 2                  !53
    case( 25 )
       f =   ( 315 * u3 - 105 * u ) / 2              !52
    case( 15 )
       f = - ( 315 * u4 - 210 * u2 + 15 ) / 8        !51
    case( 05 )
       f =   ( 63 * u5 - 70 * u3 + 15 * u ) / 8      !50
       !
    end select
    !
    ylm = prefs( lam ) * f
    if ( m .gt. 0 ) then
       do j = 1, m
          ylm = ylm * ( xred + rm1 * yred )
       end do
    end if
    if ( m .lt. 0 ) then
       do j = 1, mm
          ylm = - ylm * ( xred - rm1 * yred )
       end do
    end if
    !
    return
  end subroutine ylmeval

  subroutine real_ylmeval( l, m, x, y, z, ylm )
    use ocean_constants, only : PI_DP
    integer, intent( in ) :: l, m
    real(DP), intent( in ) :: x, y, z
    real(DP), intent( out ) :: ylm

    real(DP) :: r, xred, yred, zred

    real(DP), parameter :: invRootPi = 1.0_DP / sqrt( PI_DP )
    real(DP), parameter :: invRootTwo = 1.0_DP / sqrt( 2.0_DP )
    real(DP), parameter :: rootThree = sqrt( 3.0_DP )
    real(DP), parameter :: rootFive  = sqrt( 5.0_DP )
    real(DP), parameter :: rootSeven = sqrt( 7.0_DP )
    real(DP), parameter :: rootFifteen = sqrt( 15.0_DP )

    if( l .eq. 0 ) then
      ylm = 0.5_DP * invRootPi
      return
    endif

    r = sqrt( x ** 2 + y ** 2 + z ** 2 )
    if ( r .eq. 0.d0 ) r = 1
    xred = x / r
    yred = y / r
    zred = z / r

    select case( l )
!      case( 0 )
!        ylm = 0.5_DP * invRootPi

      case( 1 )
        select case( m )
          case( -1 )
            ylm = 0.5_DP * invRootPi * rootThree * yred
          case( 0 ) 
            ylm = 0.5_DP * invRootPi * rootThree * zred
          case( 1 )
            ylm = 0.5_DP * invRootPi * rootThree * xred
          case default
            ylm = 0.0_DP
        end select

      case( 2 )
        select case( m )
          case( -2 )
            ylm = 0.5_DP * rootFifteen * invRootPi * xred * yred
          case( -1 )
            ylm = 0.5_DP * rootFifteen * invRootPi * yred * zred
          case( 0 )
            ylm = 0.25_DP * rootFive * invRootPi * ( 2.0_DP * zred**2 - xred**2 - yred**2 )
          case( 1 )
            ylm = 0.5_DP * rootFifteen * invRootPi * zred * xred
          case( 2 )
            ylm = 0.25_DP * rootFifteen * invRootPi * ( xred**2 - yred**2 )
          case default
            ylm = 0.0_DP
        end select

      case( 3 )
        select case( m )
          case( -3 )
            ylm = 0.25_DP * rootFive * rootSeven * invRootPi * invRootTwo &
                * yred * ( 3.0_DP * xred**2 - yred**2 )
          case( -2 )
            ylm = 0.5_DP * rootThree * rootFive * rootSeven * invRootPi &
                * xred * yred * zred
          case( -1 )
            ylm = 0.25_DP * rootThree * rootSeven * invRootPi * invRootTwo &
                * yred * ( 4.0_DP * zred**2 - xred**2 - yred**2 )
          case( 0 ) 
            ylm = 0.25_DP * rootSeven * invRootPi & 
                * zred * ( 2.0_DP * zred**2 - 3.0_DP * xred**2 - 3.0_DP * yred**2 )
          case( 1 )
            ylm = 0.25_DP * rootThree * rootSeven * invRootPi * invRootTwo &
                * xred * ( 4.0_DP * zred**2 - xred**2 - yred**2 )
          case( 2 )
            ylm = 0.25_DP * rootThree * rootFive * RootSeven * invRootPi &
                * zred * ( xred**2 - yred**2 )
          case( 3 ) 
            ylm = 0.25_DP * rootFive * rootSeven * invRootPi * invRootTwo &
                * xred * ( xred**2 - 3.0_DP * yred**2 )

          case default
            ylm = 0.0_DP
        end select

      case default
        ylm = 0.0_DP
    end select

  end subroutine real_ylmeval

  subroutine OLD_real_ylmeval( l, m, x, y, z, ylm, prefs )
    implicit none
    !
    integer, intent( in )  :: l, m
    !
    real( DP ), intent( in ) :: x, y, z, prefs( 0 : 1000 )
    real( DP ), intent( out ) :: ylm
    !
    integer :: lam, j, mm
    real( DP ) :: r, rinv, xred, yred, zred, f
    real( DP ) :: u, u2, u3, u4, u5
    complex( DP ) :: rm1, pYlm, mYlm
    !
    if ( l .gt. 5 ) stop 'l .gt. 5 not yet allowed'
    !
    r = sqrt( x ** 2 + y ** 2 + z ** 2 )
    if ( r .eq. 0.d0 ) r = 1
    rinv = 1 / r
    xred = x * rinv
    yred = y * rinv
    zred = z * rinv
    !
    u = zred
    u2 = u * u
    u3 = u * u2
    u4 = u * u3
    u5 = u * u4
    !
    rm1 = -1
    rm1 = sqrt( rm1 )
    !
    mm = abs( m ) + 0.1
    lam = 10 * mm + l
    !
    select case( lam )
       !
    case( 00 )
       f =   1                                       !00
       !
    case( 11 )
       f = - 1                                       !11
    case( 01 )
       f =   u                                       !10
       !
    case( 22 )
       f =   3                                       !22
    case( 12 )
       f = - 3 * u                                   !21
    case( 02 )
       f =   ( 3 * u2 - 1 ) / 2                      !20
       !
    case( 33 )
       f = - 15                                      !33
    case( 23 )
       f =   15 * u                                  !32
    case( 13 )
       f = - ( 15 * u2 - 3 ) / 2                     !31
    case( 03 )
       f =   ( 5 * u3 - 3 * u ) / 2                  !30
       !
    case( 44 )
       f =   105                                     !44
    case( 34 )
       f = - 105 * u                                 !43
    case( 24 )
       f =   ( 105 * u2 - 15 ) / 2                   !42
    case( 14 )
       f = - ( 35 * u3 - 15 * u ) / 2                !41
    case( 04 )
       f =   ( 35 * u4 - 30 * u2 + 3 ) / 8           !40
       !
    case( 55 )
       f = - 945                                     !55
    case( 45 )
       f =   945 * u                                 !54
    case( 35 )
       f = - ( 945 * u2 - 105 ) / 2                  !53
    case( 25 )
       f =   ( 315 * u3 - 105 * u ) / 2              !52
    case( 15 )
       f = - ( 315 * u4 - 210 * u2 + 15 ) / 8        !51
    case( 05 )
       f =   ( 63 * u5 - 70 * u3 + 15 * u ) / 8      !50
       !
    end select
    !
    ylm = prefs( lam ) * f
    if( m .eq. 0 ) return

    pYlm = ylm
    mYlm = ylm
    do j = 1, m
      pYlm = pYlm * ( xred + rm1 * yred )
    end do
    do j = 1, mm
      mylm = - mylm * ( xred - rm1 * yred )
    end do

    if( m .lt. 0 ) then
      if( mod( abs(m), 2 ) .eq. 0 ) then
        ylm = -aimag( mYlm - pYlm ) / sqrt( 2.0_DP ) 
      else
        ylm = -aimag( mYlm + pYlm ) / sqrt( 2.0_DP ) 
      endif
    else
      if( mod( m, 2 ) .eq. 0 ) then
        ylm = real( mYlm + pYlm, DP ) / sqrt( 2.0_DP ) 
      else
        ylm = real( mYlm - pYlm, DP ) / sqrt( 2.0_DP ) 
      endif
    endif

    !
    return
  end subroutine OLD_real_ylmeval

  subroutine getprefs( prefs )
    implicit none
    !
    real( DP ), intent(out) :: prefs( 0 : 1000 )
    !
    integer l, m, lam, lamold
    real( DP ) :: pi
    !
    pi = 4.0d0 * atan( 1.0d0 )
    !
    do l = 0, 5
       prefs( l ) = dble( 2 * l + 1 ) / ( 4.0d0 * pi )
       lamold = l
       do m = 1, l
          lam = 10 * m + l
          prefs( lam ) = prefs( lamold ) / dble( ( l - m + 1 ) * ( l + m ) )
          lamold = lam
       end do
    end do
    !
    do l = 0, 5
       do m = 0, l
          lam = 10 * m + l
          prefs( lam ) = sqrt( prefs( lam ) )
       end do
    end do
    !
    return
  end subroutine getprefs  

  subroutine inv3x3( inMat, outMat, ierr )
  
    real(dp), intent(in) :: inMat(3,3)
    real(dp), intent(out) :: outMat(3,3)
    integer, intent( inout ) :: ierr
    !
    real(dp) :: det

    outMat(1,1) = inMat(2,2) * inMat(3,3) - inMat(3,2) * inMat(2,3)
    outMat(2,1) = inMat(3,2) * inMat(1,3) - inMat(1,2) * inMat(3,3)
    outMat(3,1) = inMat(1,2) * inMat(2,3) - inMat(2,2) * inMat(1,3)
    det  = inMat(1,1) * outMat(1,1) + inMat(2,1) * outMat(2,1) + inMat(3,1) * outMat(3,1)

    if (abs(det)>0.000000001) then
      det = 1.0_dp / det
    else
      outMat = 0.0_DP
      write(6,*) 'Inv failed'
      write(6,*) inMat(:,1)
      write(6,*) inMat(:,2)
      write(6,*) inMat(:,3)
      ierr = 9
      return
    end if

    outMat(1,2) = inMat(3,1) * inMat(2,3) - inMat(2,1) * inMat(3,3)
    outMat(2,2) = inMat(1,1) * inMat(3,3) - inMat(3,1) * inMat(1,3)
    outMat(3,2) = inMat(2,1) * inMat(1,3) - inMat(1,1) * inMat(2,3)
    outMat(1,3) = inMat(2,1) * inMat(3,2) - inMat(3,1) * inMat(2,2)
    outMat(2,3) = inMat(3,1) * inMat(1,2) - inMat(1,1) * inMat(3,2)
    outMat(3,3) = inMat(1,1) * inMat(2,2) - inMat(2,1) * inMat(1,2)

    outMat(:,:) = outMat(:,:) * det

  end subroutine inv3x3

  subroutine swl_DoAugOverlap( isite, npts, nbands, wavefunctions, betaMatrix, ierr, iq )
    use screen_system, only : screen_system_allaug
    use screen_sites, only : site
    use screen_opf
    use screen_wavefunction, only : screen_wvfn

    type( site ), intent( in ) :: isite
    integer, intent( in ) :: npts, iq
    integer, intent( in ) :: nbands
    type( screen_wvfn ), intent( inout ) :: wavefunctions
    complex(DP), intent( inout ) :: betaMatrix( :, : )
    integer, intent( inout ) :: ierr


    real(DP), allocatable, dimension( :, :, : ) :: psproj, diffproj, amat, psproj_hold

    integer :: l, lmin, lmax, itarg, nproj, maxNproj, ncutoff
    integer :: i, j, totLM


    if( .not. screen_system_allaug() ) return
    if( isite%grid%npt .eq. 0 ) return

    call screen_opf_lbounds( isite%info%z, lmin, lmax, ierr, itarg )
    if( ierr .ne. 0 ) return
    call screen_opf_getNCutoff( isite%info%z, ncutoff, isite%grid%rgrid(1)%rad, ierr, itarg )
    if( ierr .ne. 0 ) return

    call screen_opf_maxNproj( isite%info%z, maxNproj, ierr, itarg )
    if( ierr .ne. 0 ) return

    totLM = ( lmax + 1 ) ** 2

    allocate( psproj( ncutoff, maxnproj, lmin:lmax ), diffproj( ncutoff, maxnproj, lmin:lmax ), &
              amat( maxnproj, maxnproj, lmin:lmax ), psproj_hold( ncutoff, maxnproj, lmin:lmax ), stat=ierr )
    if( ierr .ne. 0 ) return
    psproj = 0.0_DP
    psproj_hold = 0.0_DP

    do l = lmin, lmax
      call screen_opf_nprojForChannel( isite%info%z, l, nproj, ierr, itarg )
      if( ierr .ne. 0 ) return

      call screen_opf_interpProjs( isite%info%z, l, isite%grid%rgrid(1)%rad, psproj(:,:,l), &
                                   diffproj(:,:,l), ierr, itarg )
      if( ierr .ne. 0 ) return

      call screen_opf_makeAMat( nproj, ncutoff, isite%grid%rgrid(1)%rad, isite%grid%rgrid(1)%drad, &
                                psproj(:,:,l), amat(:,:,l), ierr )
      if( ierr .ne. 0 ) return

      ! precompute r^2 dr on the ps projector
      do i = 1, nproj
        do j = 1, ncutoff
          psproj_hold( j, i, l ) = psproj( j, i, l )
          psproj( j, i, l ) = psproj( j, i, l ) * isite%grid%rgrid(1)%rad( j ) ** 2 * isite%grid%rgrid(1)%drad( j )
        enddo
      enddo
    enddo

    if( wavefunctions%isSplit ) then
      if( wavefunctions%isGamma ) then
        ierr = -124
      else
        call FinishAugment_Split( isite, npts, nbands, iq, ncutoff, maxnproj, lmin, lmax, &
                                  psproj, diffProj, psProj_hold, aMat, &
                                  wavefunctions%real_wvfn(:,:,1), ierr, wavefunctions%imag_wvfn(:,:,1), & 
                                  betaMatrix, .false. )
      endif
    else
        call FinishAugment( isite, npts, nbands, iq, ncutoff, maxnproj, lmin, lmax, &
                                  psproj, diffProj, psProj_hold, aMat, &
                                  wavefunctions%wvfn(:,:,1), ierr, betaMatrix, .false. )
    endif

    deallocate( psproj, diffproj, amat, psProj_hold )

  end subroutine swl_DoAugOverlap

#if 0
  subroutine swl_DoAugAll( nbandUse, iband, avecs, qcart, betaMatrix, &
                           natoms, all_atoms, grid, wvfn, ierr )
    use ocean_constants, only : pi_dp
    use ocean_mpi, only : myid
    use screen_wavefunction, only : screen_wvfn
    use screen_sites, only : site
    use screen_grid, only : sgrid

    integer, intent( in ) :: nbandUse, iband, natoms
    real( DP ), intent( in ) :: avecs(3,3), qcart(3)
    complex( DP ), intent( in ) :: betaMatrix(:,:,:)
    type( site ), intent( in ) :: all_atoms( natoms )
    type( sgrid ), intent( in ) :: grid
    type( screen_wvfn ), intent( inout ) :: wvfn
    integer, intent( inout ) :: ierr

    complex(DP), allocatable :: phase(:)
    real(DP) :: rvec(3), phse, invAvecs(3,3), shiftedPosn(3), tempAtom(3), vec(3), rmax, dist, &
                deltaR, deltaAng
    integer :: ip, iatom, i, j, k, itarg, npt, nang, ir, iang, iinter
    logical :: found
    real(DP), allocatable :: prefs(:)

    if( natoms .lt. 1 ) return

    npt = grid%npt

    call inv3x3( avecs, invAvecs, ierr )
    if( ierr .ne. 0 ) return

    allocate( phase( npt ), stat=ierr )
    if( ierr .ne. 0 ) return

    allocate( prefs(0:1000) )
    call getprefs( prefs )

    do ip = 1, npt
      phse = dot_product( qcart(:), grid%posn(:,ip) )
      phase( ip ) = cmplx( dcos(phse), dsin(phse), DP )
    enddo

    totLM = 0
    maxNproj = 0
    icount = 0
    minr = grid%rmax
    do iatom = 1, natoms
      if( all_atoms( iatom )%grid%npt .eq. 0 ) cycle
      icount = icount + 1
      call screen_opf_lbounds( all_atoms(iatom)%info%z, lmin, lmax, ierr, itarg )
      if( ierr .ne. 0 ) return
      if( (lmax+1)**2 .gt. totLM ) totLM = (lmax+1)**2
      call screen_opf_maxNproj( all_atoms(iatom)%info%z, Nproj, ierr, itarg )
      if( Nproj .gt. maxNproj ) maxNproj = Nproj
      if( minr .gt. all_atoms(iatom)%grid%rmax ) minr = all_atoms(iatom)%grid%rmax
    enddo
    if( maxNproj .eq. 0 ) return

!    maxAtoms = icount * 27
    maxAtoms = 0.06 * 4.0_DP * (grid%rmax-minr)**3 + 10
!    allocate( amat( maxNproj, maxNproj, totLM, maxAtoms ) )
    
    !JTV here we should test for distance possibilities
    icount = 0
    do iatom = 1, natoms
      call screen_opf_lbounds( all_atoms(iatom)%info%z, lmin, lmax, ierr, itarg )
      if( ierr .ne. 0 ) return
      
      do ix = -2, 2
        do iy = -2, 2
          do iz = -2, 2
            tempAtom(:) = all_atoms( iatom )%grid%center(:) &
                        + dble(ix) * avecs(:,1) + dble(iy) * avecs(:,2) + dble(iz) * avecs(:,3)
            dist = ( tempAtom(1) - grid%center(1) ) ** 2 &
                 + ( tempAtom(2) - grid%center(2) ) ** 2 &
                 + ( tempAtom(3) - grid%center(3) ) ** 2
            if( dist .lt. ( grid%rmax - all_atoms( iatom )%grid%rmax ) ) then
              icount = icount + 1
!              call screen_opf_offSiteMakeAmat( all_atoms( iatom ), tempAtom, &
!                  grid%posn, amat(:,:,:,icount), norm, ierr )
              atomlist(icount) = iatom
              atomcenterlist( :, icount ) = tempAtom(:)
!              if( norm .gt. 0.2) icount = icount - 1 ! if the amat is too terrible, don't augment
!              call screen_opf_offSiteNormalize( all_atoms( iatom ), tempAtom, &
!                   grid%posn, norm(:,:), jcount

            endif
          enddo
        enddo
      enddo
    enddo

  end subroutine DoAugAll
#endif

#if 0
  subroutine swl_DoAugAll_prev( nbandUse, iband, avecs, qcart, betaMatrix, &
                           natoms, all_atoms, grid, wvfn, ierr )
    use ocean_constants, only : pi_dp
    use ocean_mpi, only : myid
    use screen_wavefunction, only : screen_wvfn
    use screen_sites, only : site
    use screen_grid, only : radial_grid, angular_grid, sgrid
    
    integer, intent( in ) :: nbandUse, iband, natoms
    real( DP ), intent( in ) :: avecs(3,3), qcart(3)
    complex( DP ), intent( in ) :: betaMatrix(:,:,:)
    type( site ), intent( in ) :: all_atoms( natoms )
!    real( DP ), intent( in ) :: posn( 3, npts )
    type( screen_sgrid ), intent( in ) :: grid
    type( screen_wvfn ), intent( inout ) :: wvfn
    integer, intent( inout ) :: ierr

    complex(DP), allocatable :: phase(:)
    real(DP) :: rvec(3), phse, invAvecs(3,3), shiftedPosn(3), tempAtom(3), vec(3), rmax, dist, &
                deltaR, deltaAng
    integer :: ip, iatom, i, j, k, itarg, npt, nang, ir, iang, iinter
    logical :: found
    real(DP), allocatable :: prefs(:)

    if( natoms .lt. 1 ) return

    npt = grid%npt

    call inv3x3( avecs, invAvecs, ierr )
    if( ierr .ne. 0 ) return

    allocate( phase( npt ), stat=ierr )
    if( ierr .ne. 0 ) return

    allocate( prefs(0:1000) )
    call getprefs( prefs )

    do ip = 1, npt
!      do j = 1, 3
!        rvec( j ) = dot_product( invAvecs( :, j ), posn( :, ip ) )
!      enddo

      phse = dot_product( qcart(:), posn(:,ip) )
      phase( ip ) = cmplx( dcos(phse), dsin(phse), DP )
    enddo
    
  
    ! Here if the cell were larger we'd grid the atomic sites
    rmax = 0.0_DP
    do iatom = 1, natoms
      if( all_atoms( iatom )%grid%rmax .gt. rmax ) rmax = all_atoms( iatom )%grid%rmax
    enddo
    if( rmax .eq. 0.0_DP ) return  ! all sites are empty!

    itarg = 0
    
!    do ip = 1, npt
    ip = 0
    do iinter = 1, grid%ninter
      deltaAng = 2.0_DP / real( grid%agrid(iinter)%nang, DP )
      do ir = 1, grid%rgrid(iinter)%nr
        do iang = 1, grid%agrid(iinter)%nang
          ip = ip + 1

      do j = 1, 3
        rvec( j ) = dot_product( invAvecs( :, j ), grid%posn( :, ip ) )
        do while( rvec(j) .gt. 1.0_DP )
          rvec(j) = rvec(j) - 1.0_DP
        enddo
        do while( rvec(j) .lt. 1.0_DP )
          rvec(j) = rvec(j) + 1.0_DP
        enddo
      enddo
      
      shiftedPosn( : ) = matmul( avecs, rvec )
#ifdef PRINTLOG
      if( mod( ip, 20 ) .eq. 0 ) write(1000+myid,*) grid%posn(:,ip), shiftedPosn(:)
#endif

      do iatom = 1, natoms

        ! skip empty sites
        if( all_atoms( iatom )%grid%npt .eq. 0 ) cycle

        found = .false.
        
        do i = -1, 1
          do j = -1, 1
            do k = -1, 1
              tempAtom(:) = all_atoms( iatom )%grid%center(:) & 
                          + dble( i ) * avecs(:,1) + dble( j ) * avecs(:,2) + dble(k) * avecs(:,3)
              dist = ( tempAtom(1) - shiftedPosn(1) ) ** 2 &
                   + ( tempAtom(2) - shiftedPosn(2) ) ** 2 &
                   + ( tempAtom(3) - shiftedPosn(3) ) ** 2 
              if( sqrt( dist ) .lt. all_atoms( iatom )%grid%rmax ) then
                found = .true.
                goto 135
              endif
            enddo 
          enddo
        enddo

135     continue
        if( found ) then
          ! if the smapling is too rough, skip augmentation
          scaleRmax = 0.25_DP * all_atoms( iatom )%grid%rmax
          if( deltaAng * grid%rad( ir ) .lt. scaleRmax .and. grid%drad( ir ) .lt. scaleRmax ) then
            vec(:) = tempAtom(:) - grid%posn(:,ip)
            call AugAtPosn( ip, nbandUse, iband, qcart, vec, dist, phase( ip ), &
                            all_atoms( iatom ), wvfn, itarg, prefs, betamatrix(:,:,iatom), ierr )
          endif
        endif
      enddo
    enddo

    deallocate( phase, prefs )
  end subroutine swl_DoAugAll_prev
#endif


  subroutine AugAtPosn( ip, nbandUse, iband, qcart, vec, dist, phase, isite, wavefunctions, itarg, prefs, betamatrix, ierr )
    use screen_sites, only : site
    use screen_opf, only : screen_opf_lbounds, screen_opf_maxNproj, screen_opf_interpSingleDelta, &
                           screen_opf_nprojForChannel
    use screen_wavefunction, only : screen_wvfn

    integer, intent( in ) :: ip, nbandUse, iband
    real(DP), intent( in ) :: qcart(3), vec(3), dist
    type( site ), intent( in ) :: isite
    type( screen_wvfn ), intent( inout ) :: wavefunctions
    integer, intent( inout) :: itarg
    real(DP), intent( in )  :: prefs(:)
    complex(DP), intent( in ) :: betamatrix(:,:), phase
    integer, intent( inout ) :: ierr

    complex(DP), allocatable :: ylm(:)
    complex(DP) :: tmp
    real(DP), allocatable :: delta(:,:)

    integer :: lmin, lmax, maxNproj, nproj, l, m, n, i, il, ib

    call screen_opf_lbounds( isite%info%z, lmin, lmax, ierr, itarg )
    if( ierr .ne. 0 ) return
    call screen_opf_maxNproj( isite%info%z, maxNproj, ierr, itarg )
    if( ierr .ne. 0 ) return

    
    allocate( ylm((lmax+1)**2), delta( maxNproj, lmin:lmax ) )
    i = 0
    do l = lmin, lmax
      do m = -l, l
        i = i + 1
        call ylmeval( l, m, vec(1), vec(2), vec(3), ylm(i), prefs )
      enddo
    enddo

    
    do l = lmin, lmax
      call screen_opf_interpSingleDelta( isite%info%z, l, dist, delta(:,l), ierr, itarg )
    enddo


    do ib = iband, iband+nbandUse-1
      tmp = 0.0_DP
      i = 0
      il = 0
      do l = lmin, lmax
        call screen_opf_nprojForChannel( isite%info%z, l, nproj, ierr, itarg )
        do m = -l, l
          il = il + 1
          do n = 1, nproj
            i = i + 1
            tmp = tmp + ylm(il) * delta(n,l) * betamatrix( i, ib - iband+1 )
          enddo
        enddo
      enddo
      tmp = tmp * phase

      if( wavefunctions%isSplit ) then
        wavefunctions%real_wvfn( ip, ib, 1 ) = wavefunctions%real_wvfn( ip, ib, 1 ) + real( tmp, DP )
        if( .not. wavefunctions%isGamma ) then
          wavefunctions%imag_wvfn( ip, ib, 1 ) = wavefunctions%imag_wvfn( ip, ib, 1 ) + aimag( tmp )
        endif
      else
        wavefunctions%wvfn( ip, ib, 1 ) = wavefunctions%wvfn( ip, ib, 1 ) + tmp
      endif
    enddo

    deallocate( ylm, delta )

  end subroutine AugAtPosn
  
  subroutine swl_atomMap( dims, natoms, all_atoms, avecs, atomLookup, atomVec, umklapp )
    use screen_sites, only : site
!    use ocean_mpi, only : myid

    integer, intent( in ) :: dims(3), natoms
    type( site ), intent( in ) :: all_atoms( natoms )
    real(DP), intent( in ) :: avecs(3,3)
    integer, intent( inout ) :: atomLookup( dims(1), dims(2), dims(3) )
    real(DP), intent( inout ) :: atomVec( 3, dims(1), dims(2), dims(3) )
    real(DP), intent( inout ) :: umklapp( 3, dims(1), dims(2), dims(3) )

    integer :: ix, iy, iz, iix, iiy, iiz, iatom, i
    real(DP) :: xcoord(3), tempAtom(3), vec(3), dist

    do iz = 1, dims(3)
!      xcoord(3) = real( iz - 1, DP )/real(dims(3),DP)
      do iy = 1, dims(2)
!        xcoord(2) = real( iy - 1, DP )/real(dims(2),DP)
        do ix = 1, dims(1)
!          xcoord(1) = real( ix - 1, DP )/real(dims(1),DP)
          xcoord(:) = 0.0_DP
          do i = 1, 3
            xcoord(i) = xcoord(i) + real( ix - 1, DP )/real(dims(1),DP) * avecs(i,1) &
                      + real( iy - 1, DP )/real(dims(2),DP) * avecs(i,2) &
                      + real( iz - 1, DP )/real(dims(3),DP) * avecs(i,3) 
          enddo

          do iatom = 1, natoms
            if( all_atoms( iatom )%grid%npt .eq. 0 ) cycle
            do iix = -1, 1
              do iiy = -1, 1
                do iiz = -1, 1

                  tempAtom(:) = all_atoms( iatom )%grid%center(:) &
                              + real(iix,DP) * avecs(:,1) + real(iiy,DP) * avecs(:,2) &
                              + real(iiz,DP) * avecs(:,3)
                  vec(:) = -tempAtom(:) + xcoord(:)
                  dist = sqrt( vec(1)**2 + vec(2)**2 + vec(3)**2 )
                  ! Need to add in something that tracks the phase based on the atom 
                  ! coming from a neighboring cell
                  if( dist .lt. all_atoms( iatom )%grid%rmax ) then
                    atomLookup(ix,iy,iz) = iatom
                    atomVec(:,ix,iy,iz) = vec(:)
                    ! umklap in cartesian since the k-point will be too
                    umklapp(1,ix,iy,iz) = iix*avecs(1,1) + iiy*avecs(1,2) + iiz*avecs(1,3)
                    umklapp(2,ix,iy,iz) = iix*avecs(2,1) + iiy*avecs(2,2) + iiz*avecs(2,3)
                    umklapp(3,ix,iy,iz) = iix*avecs(3,1) + iiy*avecs(3,2) + iiz*avecs(3,3)
!                    umklapp(2,ix,iy,iz) = iiy
!                    umklapp(3,ix,iy,iz) = iiz
!                    if( myid .eq. 0 ) write(9000,'(3I10,4F16.6,I5)') ix, iy, iz, vec(:), dist,  iatom !all_atoms( iatom )%grid%rmax
                    goto 2020
                  endif
                enddo
              enddo
            enddo
          enddo

2020      continue
        enddo
      enddo
    enddo
  end subroutine swl_atomMap


  subroutine swl_AugUofX( nbandUse, natoms, all_atoms, betaMatrix, atomLookup, atomVec, umklapp, uofx, &
                          avecs, qcart, ierr )
    use screen_sites, only : site
    use screen_opf, only : screen_opf_lbounds, screen_opf_nprojForChannel, screen_opf_interpSingleDelta

    integer, intent( in ) :: nbandUse, natoms
    type( site ), intent( in ) :: all_atoms( natoms )
    complex(DP), intent( in ) :: betaMatrix(:,:,:)
    integer, intent( in ) :: atomLookup(:,:,:)
    real(DP), intent( in ) :: atomVec(:,:,:,:)
    real(DP), intent( in ) :: umklapp(:,:,:,:)
    type( xHolder ), intent( inout ) :: uofx
    real(DP), intent( in ) :: avecs(3,3), qcart(3)
    integer, intent( inout ) :: ierr


    integer :: xchunk, iz, iy, ix, iix, i, l, m, ip, ib, itarg, xstop, lmin, lmax, nproj
    complex(DP) :: dephase, ylm
    complex(DP), allocatable :: TD(:,:)
    real(DP), allocatable :: projDelta(:), prefs(:)
    real(DP) :: rad, phse,posn(3)

    
    allocate( prefs(0:1000), STAT=ierr )
    if( ierr .ne. 0 ) return
    call getprefs( prefs )
    xchunk = min( 32, uofx%dims(1) )

    if( uofx%dims(1) .lt. 1 ) return


    allocate( projDelta( size(betaMAtrix,1) ), STAT=ierr )
    if( ierr .ne. 0 ) return
    allocate( TD( nbandUse, xchunk ), STAT=ierr )
    if( ierr .ne. 0 ) return
    itarg = 0
!    write(6,*) betaMatrix(:,1,2)

    do iz = 1, uofx%dims(3)
      do iy = 1, uofx%dims(2)
        do ix = 1, uofx%dims(1), xchunk
          xstop = min( ix + xchunk-1, uofx%dims(1) )
          TD(:,:) = 0.0_DP
          do iix = ix, xstop
            if( atomLookup( iix, iy, iz ) .eq. 0 ) cycle

            posn(:) = real( iix - 1, DP )/real( uofx%dims(1), DP ) * avecs(:,1) &
                    + real( iy - 1, DP )/real( uofx%dims(2), DP ) * avecs(:,2) &
                    + real( iz - 1, DP )/real( uofx%dims(3), DP ) * avecs(:,3)
            posn(:) = posn(:) - umklapp(:,iix, iy, iz ) 
            phse = dot_product( qcart(:), posn(:) )
            dephase = cmplx( dcos(phse), -dsin(phse), DP )
  
            ! Get delta as a function of projectors for this site
            call screen_opf_lbounds( all_atoms( atomLookup( iix, iy, iz ) )%info%z, lmin, lmax, ierr, itarg )
            if( ierr .ne. 0 ) return

            rad = sqrt( atomVec(1,iix,iy,iz)**2 + atomVec(2,iix,iy,iz)**2 + atomVec(3,iix,iy,iz)**2 )
            i = 0
            do l = lmin, lmax
              call screen_opf_nprojForChannel( all_atoms( atomLookup( iix, iy, iz ) )%info%z, &
                                               l, nproj, ierr, itarg )
              if( ierr .ne. 0 ) return

              call screen_opf_interpSingleDelta( all_atoms( atomLookup( iix, iy, iz ) )%info%z, &
                                                 l, rad, projDelta, ierr, itarg )
              if( ierr .ne. 0 ) return

              do m = -l, l
!                call real_ylmeval( l, m, atomVec(1,iix,iy,iz), atomVec(2,iix,iy,iz), &
!                                   atomVec(3,iix,iy,iz), ylm )
                call ylmeval( l, m, atomVec(1,iix,iy,iz), atomVec(2,iix,iy,iz), &
                                    atomVec(3,iix,iy,iz), ylm, prefs )
                do ip = 1, nproj
                  i = i + 1
                  do ib = 1, nbandUse !JTV fix the loop orderings
!                    delta( iix - ix + 1, ib ) = delta( iix, ix + 1, ib ) &
                    TD( ib, iix - ix + 1 ) = TD( ib, iix - ix + 1 ) &
                                           + projDelta(ip) * (ylm) * betaMatrix( i, ib, atomLookup( iix, iy, iz ) ) &
                                           * dephase 
                  enddo
                enddo
              enddo
            enddo
!            write(6, * ) iix, iy, iz, TD( :, iix - ix + 1 ) 
!                        sqrt( real( TD( 1, iix-ix+1 )*conjg(TD( 1, iix-ix+1 )),DP) / &
!                              real( uofx%cUofX(iix,iy,iz,1) * conjg(uofx%cUofX(iix,iy,iz,1)), DP ) )
!                                      all_atoms( atomLookup( iix, iy, iz ) )%info%z, &
!                         TD( 1, iix-ix+1 ), uofx%cUofX(iix,iy,iz,1)
          enddo
          do ib = 1, nbandUse
            do iix = ix, xstop
!              rad = real(delta( iix-ix+1, ib )*conjg(delta( iix-ix+1, ib )),DP)
!              if( rad .gt. 0.01_DP ) then
!                write(6,*) uofx%cUofX(iix,iy,iz,ib)
!                write(6,*) delta( iix-ix+1, ib ), TD( ib,  iix-ix+1 )
!              endif
              uofx%cUofX(iix,iy,iz,ib) = uofx%cUofX(iix,iy,iz,ib) + TD( ib, iix-ix+1 )
!              if( rad .gt. 0.01_DP ) then
!                write(6,*) uofx%cUofX(iix,iy,iz,ib), iix, iy, iz, ib
!              endif
            enddo
          enddo

        enddo
      enddo
    enddo

#if 0
    call screen_opf_lbounds( all_atoms(2)%info%z, lmin, lmax, ierr, itarg )
    do ib = 1, nbandUse
      i = 0
      do l = lmin, lmax
        call screen_opf_nprojForChannel( all_atoms(2)%info%z, l, nproj, ierr, itarg )
        do m = -l, l
          do ip = 1, nproj
            i = i + 1
            write(6000,*) ib, 2*l+m+1, betaMatrix( i, ib, 2 )
          enddo
        enddo
      enddo
    enddo
#endif

    deallocate( projDelta )

  end subroutine swl_AugUofX

end module screen_wvfn_converter

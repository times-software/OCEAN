! Copyright (C) 2019 OCEAN collaboration
!
! This file is part of the OCEAN project and distributed under the terms 
! of the University of Illinois/NCSA Open Source License. See the file 
! `License' in the root directory of the present distribution.
!
!
! by John Vinson 04-2019
!
!
! This module deals with calculating overlaps between the DFT orbitals and the local OPFs
module ocean_cks
  use ai_kinds, only : DP
  implicit none


  private


  type site_info
    character( len=2 ) :: elname
    integer :: indx
    integer :: z
!    real(DP) :: xred( 3 )
    real(DP) :: xcoord( 3 )
  end type site_info

  type cks_holder
    complex(DP), allocatable :: con(:,:,:)
    complex(DP), allocatable :: val(:,:,:)
  end type cks_holder


  type( site_info ), allocatable :: allSites(:)
  type( cks_holder ), allocatable :: allCksHolders(:)
  real(DP), allocatable :: angularGrid( :, : )
  real(DP), allocatable :: angularWeights( : )
  complex(DP), allocatable :: weightedYlmStar(:,:)

  integer :: ylmMax
  
  public :: ocean_cks_init, ocean_cks_build

  public :: ocean_cks_nsites

  public :: ocean_cks_makeCksHolders, ocean_cks_cleanCksHolders, ocean_cks_writeCksHolders, ocean_cks_doLegacyCks

  contains

  subroutine ocean_cks_doLegacyCks( ierr )
    use ocean_mpi
    use prep_system, only : params
    integer, intent( inout ) :: ierr

    complex(DP), allocatable :: cksIn(:)
    real(DP), allocatable :: reCksOut(:), imCksOut(:)
    integer :: isite, i, nbands, nkpts, nspin, nproj, nproj_, ntot_, nspin_
    character( len=14 ) :: parFilnam
    character( len=11 ) :: filnam

    if( myid .ne. root ) then
      call MPI_BARRIER( comm, ierr )
      return
    endif


    do isite = 1, size( allSites )
      nproj = size( allCksHolders( isite )%con, 1 )
      nbands = params%brange(4)-params%brange(3)+1
      nkpts = product( params%kmesh(:) )
      nspin = params%nspin

      allocate( cksIn( nproj * nbands * nkpts * nspin ), reCksOut( nproj * nbands * nkpts * nspin ), &
                imCksOut( nproj * nbands * nkpts * nspin ) )

      write( parFilnam, '(A8,A2,I4.4)' ) 'parcksc.', allSites( isite )%elname, allSites( isite )%indx
      open( unit=99, file=parFilnam, form='unformatted', access='stream', status='old' )
      read(99) nproj_, ntot_, nspin_
      read(99) cksIn
      close( 99 )

      write(6,*) nproj_, nproj
      write(6,*) ntot_, nkpts*nbands
      write(6,*) nspin_, nspin
      do i = 1, nproj * nbands * nkpts * nspin
        reCksOut(i) = real( cksIn(i), DP )
        imCksOut(i) = aimag( cksIn(i) )
      enddo

      write( filnam, '(A5,A2,I4.4)' ) 'cksc.', allSites( isite )%elname, allSites( isite )%indx
      open( unit=99, file=filnam, form='unformatted', status='unknown' )
      write(99) nproj, nbands*nkpts, nspin
      write(99) allSites( isite )%xcoord(:)  ! this should be xred?
      write(99) reCksOut
      write(99) imCksOut
      close( 99 )

      deallocate( cksIn, reCksOut, imCksOut )

      nbands = params%brange(2)-params%brange(1)+1
      allocate( cksIn( nproj * nbands * nkpts * nspin ), reCksOut( nproj * nbands * nkpts * nspin ), &
                imCksOut( nproj * nbands * nkpts * nspin ) )
      
      write( parFilnam, '(A8,A2,I4.4)' ) 'parcksv.', allSites( isite )%elname, allSites( isite )%indx
      open( unit=99, file=parFilnam, form='unformatted', access='stream', status='old' )
      read(99) nproj_, ntot_, nspin_
      read(99) cksIn
      close( 99 )

      do i = 1, nproj * nbands * nkpts * nspin
        reCksOut(i) = real( cksIn(i), DP )
        imCksOut(i) = aimag( cksIn(i) )
      enddo

      write( filnam, '(A5,A2,I4.4)' ) 'cksv.', allSites( isite )%elname, allSites( isite )%indx
      open( unit=99, file=filnam, form='unformatted', status='unknown' )
      write(99) nproj, nbands*nkpts, nspin
      write(99) allSites( isite )%xcoord(:)  ! this should be xred?
      write(99) reCksOut
      write(99) imCksOut
      close( 99 )

      deallocate( cksIn, reCksOut, imCksOut )

    enddo

    call MPI_BARRIER( comm, ierr )
  end subroutine ocean_cks_doLegacyCks

  subroutine ocean_cks_writeCksHolders( ierr )
    use ocean_dft_files, only : ODF_CONDUCTION, ODF_VALENCE
    integer, intent( inout ) :: ierr

    integer :: isite
    character( len=14 ) :: filnam

    do isite = 1, ocean_cks_nsites()
      write( filnam, '(A8,A2,I4.4)' ) 'parcksc.', allSites( isite )%elname, allSites( isite )%indx
      call ocean_cks_write_file( filnam, allCksHolders( isite )%con, ODF_CONDUCTION, ierr )
      if( ierr .ne. 0 ) return

      write( filnam, '(A8,A2,I4.4)' ) 'parcksv.', allSites( isite )%elname, allSites( isite )%indx
      call ocean_cks_write_file( filnam, allCksHolders( isite )%val, ODF_VALENCE, ierr )
      if( ierr .ne. 0 ) return
    enddo
  end subroutine ocean_cks_writeCksHolders

  ! Gather each k-point's projectors within its pool before writing them on root.
  subroutine ocean_cks_write_file( filnam, coefficients, bandKind, ierr )
    use ocean_mpi, only : myid, nproc, root, comm, MPI_GATHERV, MPI_SEND, MPI_RECV, MPI_DOUBLE_COMPLEX, MPI_STATUS_IGNORE
    use ocean_dft_files, only : odf_nprocPerPool, odf_poolID, odf_poolComm, odf_getPoolIndex, &
                                odf_returnGlobalID, odf_getBandsForPoolID
    use prep_system, only : params
    character( len=* ), intent( in ) :: filnam
    complex(DP), contiguous, intent( in ) :: coefficients(:,:,:)
    integer, intent( in ) :: bandKind
    integer, intent( inout ) :: ierr

    complex(DP), allocatable :: buffer(:,:)
    integer :: counts(0:odf_nprocPerPool()-1), displs(0:odf_nprocPerPool()-1)
    integer :: nproj, nbands, nprocPool, fh, ispin, ikpt, iuni, pool, poolID, id, source, blockCount, closeError

    ierr = 0
    nproj = size( coefficients, 1 )
    poolID = odf_poolID()
    nprocPool = odf_nprocPerPool()

    do id = 0, nprocPool - 1
      counts(id) = odf_getBandsForPoolID( id, bandKind )
    enddo
    nbands = sum( counts )
    if( nproc .gt. 1 ) then
      blockCount = nproj * nbands
      counts = counts * nproj
      displs(0) = 0
      do id = 1, nprocPool - 1
        displs(id) = displs(id-1) + counts(id-1)
      enddo

      if( myid .eq. root .or. ( poolID .eq. 0 .and. nprocPool .gt. 1 ) ) then
        allocate( buffer(nproj,nbands), stat=ierr )
      elseif( nprocPool .gt. 1 ) then
        ! MPI ignores the receive buffer on the other ranks in the pool.
        allocate( buffer(1,1), stat=ierr )
      endif
      if( ierr .ne. 0 ) then
        write(6,*) 'Failed to allocate write buffer for ', filnam
        return
      endif
    endif

    if( myid .eq. root ) then
      open( newunit=fh, file=filnam, form='unformatted', access='stream', status='replace', action='write', iostat=ierr )
      if( ierr .ne. 0 ) then
        write(6,*) 'Failed to open ', filnam, ierr
        return
      endif
      write(fh, iostat=ierr) nproj, nbands * params%nkpts, params%nspin
      if( ierr .ne. 0 ) goto 111
    endif

    iuni = 0
    do ispin = 1, params%nspin
      do ikpt = 1, params%nkpts
        pool = odf_getPoolIndex( ispin, ikpt )
        ! The holder numbers only the k-point/spin pairs assigned to this pool.
        if( odf_returnGlobalID( pool, poolID ) .eq. myid ) then
          iuni = iuni + 1
          if( nprocPool .gt. 1 ) then
            call MPI_GATHERV( coefficients(:,:,iuni), counts(poolID), MPI_DOUBLE_COMPLEX, buffer, counts, displs, &
                              MPI_DOUBLE_COMPLEX, 0, odf_poolComm(), ierr )
            if( ierr .ne. 0 ) then
              if( myid .eq. root ) goto 111
              return
            endif
          endif
          if( poolID .eq. 0 .and. myid .ne. root ) then
            if( nprocPool .eq. 1 ) then
              call MPI_SEND( coefficients(:,:,iuni), blockCount, MPI_DOUBLE_COMPLEX, root, 1, comm, ierr )
            else
              call MPI_SEND( buffer, blockCount, MPI_DOUBLE_COMPLEX, root, 1, comm, ierr )
            endif
            if( ierr .ne. 0 ) return
          endif
        endif
        if( myid .ne. root ) cycle

        source = odf_returnGlobalID( pool, 0 )
        if( source .ne. root ) then
          call MPI_RECV( buffer, blockCount, MPI_DOUBLE_COMPLEX, source, 1, comm, MPI_STATUS_IGNORE, ierr )
          if( ierr .ne. 0 ) goto 111
        endif
        if( nprocPool .eq. 1 .and. source .eq. root ) then
          write(fh, iostat=ierr) coefficients(:,:,iuni)
        else
          write(fh, iostat=ierr) buffer
        endif
        if( ierr .ne. 0 ) goto 111
      enddo
    enddo

    if( allocated( buffer ) ) deallocate( buffer )

    if( myid .ne. root ) return

111 continue
    close( fh, iostat=closeError )
    if( ierr .eq. 0 ) ierr = closeError
    if( ierr .ne. 0 ) write(6,*) 'Failed to write ', filnam, ierr
  end subroutine ocean_cks_write_file

  subroutine ocean_cks_cleanCksHolders( )
    integer :: nsites, i
    
    if( .not. allocated( allCksHolders ) ) return

    nsites = ocean_cks_nsites( )

    do i = 1, nsites
      deallocate( allCksHolders( i )%val, allCksHolders( i )%con )
    enddo
    deallocate( allCksHolders )
  end subroutine ocean_cks_cleanCksHolders
      

  subroutine ocean_cks_makeCksHolders( myValBands, myConBands, myKpts, ierr )
    use screen_opf, only : screen_opf_lbounds, screen_opf_nprojForChannel
    integer, intent( in ) :: myValBands, myConBands, myKpts
    integer, intent( inout ) :: ierr
    !
    integer :: nsites, i, np, itarg, lmin, lmax, l, nptot

    nsites = ocean_cks_nsites( )

    allocate( allCksHolders( nsites ), stat=ierr )
    if( ierr .ne. 0 ) return

    itarg = 0
    do i = 1, nsites
      call screen_opf_lbounds( allSites( i )%z, lmin, lmax, ierr, itarg )
      if( ierr .ne. 0 ) return
      
      nptot = 0
      do l = lmin, lmax
        call screen_opf_nprojForChannel( allSites( i )%z, l, np, ierr, itarg )
        if( ierr .ne. 0 ) return

        nptot = nptot + np * ( 2*l + 1 )
      enddo
      
      allocate( allCksHolders( i )%con( nptot, myConBands, myKpts ), &
                allCksHolders( i )%val( nptot, myValBands, myKpts ), stat=ierr )
      if( ierr .ne. 0 ) return
      allCksHolders( i )%con(:,:,:) = 0.0_DP
      allCksHolders( i )%val(:,:,:) = 0.0_DP

    enddo

  end subroutine ocean_cks_makeCksHolders
      

  pure function ocean_cks_nsites( )
    integer :: ocean_cks_nsites

    if( allocated( allSites ) ) then
      ocean_cks_nsites = size( allSites )
    else
      ocean_cks_nsites = 0 
    endif
  end function ocean_cks_nsites

  subroutine load_angularGrid( lMax, ierr )
    use ocean_mpi, only : myid, root, comm, MPI_INTEGER, MPI_DOUBLE_PRECISION
    use ocean_constants, only  : PI_DP
    integer, intent( in ) :: lMax
    integer, intent( inout ) :: ierr

    real(DP) :: su, su2
    integer :: i, n

    ! in the future we could choose our anuglar grid. At the moment all specpnt.5 all the time
    if( myid .eq. root ) then
      open( unit=99, file='specpnt.5', form='formatted', status='old' )
      read( 99, * ) n
      allocate( angularGrid( 3, n ), angularWeights( n ) )

      su = 0.0_DP
      do i = 1, n
        read(99,*) angularGrid( :, i ), angularWeights( i )
        su = su + angularWeights( i )
        su2 = dot_product( angularGrid( :, i ), angularGrid( :, i ) )
        su2 = 1.0_DP / sqrt( su2 )
        angularGrid( :, i ) = angularGrid( :, i ) * su2
      enddo
      su = 4.0_DP * PI_DP / su
      angularWeights( : ) = angularWeights( : ) * su
      close( 99 )
    endif

    call MPI_BCAST( n, 1, MPI_INTEGER, root, comm, ierr )
    if( ierr .ne. 0 ) return

    if( myid .ne. root ) then
      allocate( angularGrid( 3, n ), angularWeights( n ) )
    endif
    call MPI_BCAST( angularGrid, 3*n, MPI_DOUBLE_PRECISION, root, comm, ierr )
    if( ierr .ne. 0 ) return
    call MPI_BCAST( angularWeights, n, MPI_DOUBLE_PRECISION, root, comm, ierr )
    if( ierr .ne. 0 ) return

  end subroutine


  subroutine ocean_cks_init( ierr )
    use prep_system, only : physical_system, atoms, psys
    use ocean_mpi, only : myid, root, comm, MPI_LOGICAL
    use screen_opf, only : screen_opf_loadAll, screen_opf_largestL
    integer, intent( inout ) :: ierr

    integer :: nL, totLM, il, l, m, i, j, totSites, reason, nzee
    logical, allocatable :: tempEdgeList(:)
    integer, allocatable :: zeeFirstPass(:), zeeList(:)
    real(DP), allocatable :: prefs(:)

    if( psys%natoms .lt. 1 ) then
      if( myid .eq. root ) write(6,*) 'Tried to run cks, but no atoms! Possibly xyz.wyck was missing'
      ierr = 10
      return
    endif

    ! only need unique sites
    allocate( tempEdgeList( psys%natoms ) )
    tempEdgeList(:) = .false.
    if( myid .eq. root ) then
      open( unit=99, file='edges', form='formatted', status='old' )
      do 
        ! edge format: site index, principle quantum, angular quantum 
        !               (but I don't care about the second two )
        read( 99, *, iostat=reason ) j, l, m
        if( reason > 0 ) then
          write(6,*) 'Problem reading edges'
          ierr = 11
          exit
        elseif( reason < 0 ) then
          exit
        else
          if( j .lt. 0 .or. j .gt. psys%natoms ) then
            ierr = 12
            return
          endif
          tempEdgeList( j ) = .true.
        endif
      enddo
      close( 99 )
      if( ierr .ne. 0 ) return

    endif

    call MPI_BCAST( tempEdgeList, psys%natoms, MPI_LOGICAL, root, comm, ierr )
    if( ierr .ne. 0 ) return
    allocate( zeeFirstPass( psys%natoms ) )
    zeeFirstPass(:) = 0

    Nzee = 0
    totSites = 0
    do j = 1, psys%natoms
      if( tempEdgeList( j ) ) then
        totSites = totSites + 1
        do i = 1, Nzee
          if( zeeFirstPass( i ) .eq. psys%atom_list( j )%z ) goto 10
        enddo
        Nzee = Nzee + 1
        zeeFirstPass( Nzee ) = psys%atom_list( j )%z
10      continue
      endif
    enddo
        
    if( totSites .eq. 0 ) then
      if( myid .eq. root ) write(6,*) 'Edge count came up empty, but cks was requested!'
      ierr = 13
      return
    endif
  
    allocate( zeeList( Nzee ) )
    zeeList( : ) = zeeFirstPass(1:Nzee)

    allocate( allSites( totSites ) )

    i = 0
    do j = 1, psys%natoms
      if( tempEdgeList( j ) ) then
        i = i + 1
        allSites( i )%elname = psys%atom_list( j )%el_name
        allSites( i )%indx = psys%atom_list( j )%indx
        allSites( i )%z = psys%atom_list( j )%z
!        allSites( i )%xred(:) = psys%atom_list( j )%reduced_coord(:)
!        allSites( i )%xcoord( : ) = matmul( psys%avecs, psys%atom_list( j )%reduced_coord(:) )
        allSites( i )%xcoord( : ) = psys%atom_list( j )%xcoord(:)
        write(1000+myid, * ) allSites( i )%elname, allSites( i )%indx , allSites( i )%z
        write(1000+myid, * ) allSites( i )%xcoord( : ) 
        write(1000+myid, * ) psys%atom_list( j )%reduced_coord(:)
      endif
    enddo

    deallocate( tempEdgeList, zeeFirstPass )
    ! done making list of unique sites

    ! now load up the projector information for each unique z
    call screen_opf_loadAll( ierr, zeeList )
    if( ierr .ne. 0 ) return
    deallocate(zeeList)

    ! done loading projectors

    ! Find largest L in any of the projectors. 
    ! This will determine ylmMax and it will set the angular grid we need (but probably just specpnt.5)

    ylmMax = screen_opf_largestL()

    ! set up angular grid and pre-load Ylm information
    call load_AngularGrid( ylmMax, ierr )
    if( ierr .ne. 0 ) return
     


    

    nL = size( angularGrid, 2 ) 
    totLM = ( ylmMax + 1 ) **2
    allocate( prefs(0:1000), weightedYlmStar( nL, totLM ) )
    call getprefs( prefs )

    il = 0
    do l = 0, ylmMax
      do m = -l, l
        il = il + 1
        do j = 1, nL
          call ylmeval( l, m, angularGrid(1,j), angularGrid(2,j), angularGrid(3,j), &
                        weightedYlmStar(j,il), prefs )
          weightedYlmStar(j,il) = angularWeights( j ) * conjg( weightedYlmStar(j,il) ) 
        enddo
      enddo
    enddo
    deallocate( prefs )

    ! done with angular grid and YLM

  end subroutine ocean_cks_init


! This is designed to be inside a loop over k-points/spin. Therefore we only need a single k-point for cks
! and then it'll be flushed to file between loops
!
! qkVec : the k (or k+q) point
! deltaR : minimum spacing for radial grid
! bandOffset : because the input wvfn might be a subset of bands to save memory, this tells us where to 
!              store into cks
  subroutine ocean_cks_build( wvfn, kqVec, deltaR, avecs, isValence, localKpt, bandOffset, ierr, gvecs, UofG )
    use ocean_mpi, only : myid
    use screen_opf, only : screen_opf_lbounds, screen_opf_maxnproj, screen_opf_nprojforchannel, &
                           screen_opf_interppsprojs, screen_opf_makeamat, screen_opf_getrmax, &
                           screen_opf_nprojforchannel

    ! cks( nprojectors_total (max over all sites), ntot = nband, sites )
!    complex(DP), intent(out) :: cksArray( :, :, : )
    ! wvfn( fft(1), fft(2), fft(3), nbands )
    complex(DP), intent( in ) :: wvfn( :, :, :, : )
    real(DP), intent( in ) :: kqVec(3), deltaR, avecs(3,3)
    logical, intent( in ) :: isValence
    integer, intent( in ) :: localKpt
    integer, intent( in ) :: bandOffset
    integer, intent( inout ) :: ierr
    integer, intent( in ), optional :: gvecs(:,:)
    complex(DP), intent( in ), optional :: UofG(:,:)

    real(DP) :: rmax, trueDeltaR
    logical, allocatable :: isInitGrid( :, :, : ) 
    integer :: itarg, zee, nR, nL, ir, il, lmin, lmax, maxNproj, dims(3), nband, order, isite, nsites, iband
    integer :: i, m, l, nproj, ip, j, iang, k
    complex(DP), allocatable :: localWvfn( :, : ), Pgrid( :, :, :, : ), waveByLM( :, : ), Smat(:,:), Cmat(:,:)
    real(DP), allocatable :: uniSphericalGrid( :, :, : ), SphericalGrid( :, :, : ), radGrid( : )
    real(DP), allocatable :: psproj( :, :, : ), amat( :, :, : ), deltaRadGrid(:)

    ! 
    dims(1) = size( wvfn, 1 )
    dims(2) = size( wvfn, 2 )
    dims(3) = size( wvfn, 3 )
    nband = size( wvfn, 4 )
!    nsites = size( allSites, 1 )
    nsites = ocean_cks_nsites()

    !JTV at some point order could be an input, but 4 is nice
    order = 4
    nL = size( angularGrid, 2 )

!$OMP PARALLEL DEFAULT( NONE ) &
!$OMP SHARED( dims, nsites, order, nL, nband, deltaR, wvfn, allSites, bandOffset, angularGrid ) &
!$OMP SHARED( avecs, kqVec, weightedYlmStar, allCksHolders ) &
!$OMP PRIVATE( zee, iband, isite, nR, rmax, itarg, ir, il, lmin, lmax, maxNproj, l, nproj, m, ip ) &
!$OMP PRIVATE( isInitGrid, Pgrid, localWvfn, uniSphericalGrid, SphericalGrid, radGrid, deltaRadGrid ) &
!$OMP PRIVATE( waveByLM, Smat, Cmat, psproj, amat ) &
!$OMP REDUCTION (+:ierr)

    allocate( isInitGrid( dims(1), dims(2), dims(3) ), Pgrid( order, dims(1), dims(2), dims(3)) )

    ! For later on to support multiple elements, pre-allocate empty, will deallocate in first trip through
    itarg = 1
    zee = 0
    allocate( localWvfn( 0, 0 ), uniSphericalGrid( 0, 0, 0 ), SphericalGrid( 0, 0, 0 ), &
              radGrid( 0 ), deltaRadGrid( 0 ) )

!$OMP DO SCHEDULE( STATIC )
    do iband = 1, nband
      isInitGrid = .false. 

      do isite = 1, nsites

        ! Step 1, get wvfn around this site
          ! get cut-off for this site's projectors

        ! cache some of this nonsense ?
        if( zee .ne. allSites( isite )%z ) then
          zee = allSites( isite )%z 
          deallocate( localWvfn, uniSphericalGrid, SphericalGrid, radGrid, deltaRadGrid )

          call screen_opf_getRMax( zee, rmax, ierr, itarg )
          nR = ceiling( rmax / deltaR )
          trueDeltaR = (rmax-0.0000001_DP) / real( nR, DP )

          ! from cut-off, determine number of radial points
!$OMP MASTER          
          if( iband .eq. 1 .and. bandOffset .eq. 0 ) then
            write(1000+myid, * ) 'cks'
            write(1000+myid, * ) zee, rmax, deltaR
            write(1000+myid, * ) nR, trueDeltaR
          endif
!$OMP END MASTER

          ! allocate wvfn holder
          ! 
          allocate( localWvfn( nL, nR ), uniSphericalGrid( 3, nL, nR ), SphericalGrid( 3, nL, nR ), &
                    radGrid( nr ), deltaRadGrid( nr ) )

          deltaRadGrid( : ) = trueDeltaR
          do ir = 1, nR
            radGrid( ir ) = trueDeltaR * real( ir, DP )
            uniSphericalGrid( :, :, ir ) = angularGrid( :, : ) * radGrid( ir )
          enddo

        endif


        do ir = 1, nR
          do il = 1, nl
            SphericalGrid( :, il, ir ) = uniSphericalGrid( :, il, ir ) + allSites( isite )%xcoord(:)
          enddo
        enddo

        ! interpolation step with phase
!        if( present( gvecs ) ) then
!          call cks_realu2( nbands, gvecs, uofg, bvecs, kqVec, 
!        else
          call cks_ComplexDoLagrange( nl, nr, wvfn(:,:,:,iband), Pgrid, isInitGrid, avecs, kqVec, &
                                      SphericalGrid, localWvfn, ierr )
!        endif

        ! step 2
          ! loop over projectors and integrate
        call screen_opf_lbounds( zee, lmin, lmax, ierr, itarg )
        if( ierr .ne. 0 ) return

        call screen_opf_maxNproj( zee, maxNproj, ierr, itarg )
        if( ierr .ne. 0 ) return


        allocate( psproj( nR, maxNproj, lmin:lmax ), amat( maxNproj, maxNproj, lmin:lmax ) )
        psproj = 0.0_DP

        do l = lmin, lmax
          call screen_opf_nprojForChannel( zee, l, nproj, ierr, itarg )
          if( ierr .ne. 0 ) return

          call screen_opf_interpPSProjs( zee, l, radGrid, psproj(:,:,l), ierr, itarg )
          if( ierr .ne. 0 ) return

          call screen_opf_makeAMat( nproj, nR, radGrid, deltaRadGrid, psproj(:,:,l), amat(:,:,l), ierr )
          if( ierr .ne. 0 ) return
!          if( iband .eq. 1 ) write(1000+myid,*) amat(:,:,l)

          ! precompute r^2 dr on the ps projector
          do i = 1, nproj
            do j = 1, nR
!              psproj_hold( j, i, l ) = psproj( j, i, l )
              psproj( j, i, l ) = psproj( j, i, l ) * radGrid( j ) ** 2 * trueDeltaR
            enddo
          enddo
        enddo

        allocate( waveByLM( nR, (lmax+1)**2 ) )
        waveByLM = 0.0_DP
        il = 0
        ! Ylms are tabulated starting at 0
        do l = 0, lmin - 1
          do m = -l, l
            il = il + 1
          enddo
        enddo
        ! end skip
        do l = lmin, lmax
          do m = -l, l
            il = il + 1

            do ir = 1, nR
              do iang = 1, nL
              
                waveByLM( ir, il ) = waveByLM( ir, il ) &
                                   + localWvfn( iang, ir ) * weightedYlmStar( iang, il )
              enddo
            enddo

          enddo
        enddo

        il = 0
        ip = 0
        allocate( Smat( maxNproj, 2*lmax+1 ), Cmat( maxNproj, 2*lmax + 1 ) )

        do l = lmin, lmax
        
          call screen_opf_nprojForChannel( zee, l, nproj, ierr, itarg )
          if( ierr .ne. 0 ) return

          
!          allocate( Smat( nproj, 2*l+1 ), Cmat( nproj, 2*l + 1 ) )

          do i = 1, 2*l+1
            do j = 1, nproj
              Smat( j, i ) = sum( psproj( :, j, l ) * waveByLM( :, i+il ) )
            enddo
          enddo

          Cmat = 0.0_DP
          do i = 1, 2*l+1
            do j = 1, nproj
              do k = 1, nproj
                Cmat( k, i ) = Cmat( k, i ) + aMat( k, j, l ) * Smat( j, i )
              enddo
            enddo
          enddo 
        
          
          if( isValence ) then
            do i = 1, 2*l + 1
              do j = 1, nproj
                ip = ip + 1
!              cksArray( ip, iband, isite ) = Cmat( j, i )
                allCksHolders( isite )%val( ip, iband + bandOffset, localKpt ) = Cmat( j, i )
              enddo
            enddo
          else
            do i = 1, 2*l + 1
              do j = 1, nproj
                ip = ip + 1
                allCksHolders( isite )%con( ip, iband + bandOffset, localKpt ) = Cmat( j, i )
              enddo
            enddo
          endif

          il = il + 2*l + 1

        enddo ! l
        deallocate( Smat, Cmat, waveByLM, psproj, amat )


      enddo ! isite

    enddo  ! iband
!$OMP END DO NOWAIT

    deallocate( localWvfn, uniSphericalGrid, SphericalGrid, radGrid, deltaRadGrid )
    deallocate( isInitGrid, Pgrid )

!$OMP END PARALLEL
    


  end subroutine ocean_cks_build


  subroutine cks_realConvert( )
  end subroutine cks_realConvert


  subroutine cks_ComplexDoLagrange( nl, nr, wvfnOnGrid, Pgrid, isInitGrid, avecs, qcart, posn, & 
                                    wvfnInSphere, ierr )
    use ocean_constants, only : pi_dp
    use ocean_interpolate
    integer, intent( in ) :: nl, nr
    complex(DP), intent( in ) :: wvfnOnGrid(:,:,:)
    complex(DP), intent( inout ) :: Pgrid(:,:,:,:)
    logical, intent( inout ) :: isInitGrid(:,:,:)
    real(DP), intent( in ) :: avecs(3,3), qcart(3)
    real(DP), intent( in ) :: posn(:,:,:)
    complex(DP), intent( out ) :: wvfnInSphere(:,:)
    integer, intent( inout ) :: ierr



    complex(DP), allocatable ::  P(:,:), QGrid(:,:), Q(:), RGrid(:)
!    real(DP), allocatable :: distanceMap(:,:)
!    integer, allocatable :: pointMap(:,:)
    !
    complex(DP) :: R, C, phase
    real(DP) :: dx, dy, dz, rvec(3), phse, invAvecs(3,3), distanceMap( 3 )
    integer :: dims(3), il, ir, i, j, ix, iy, iz, iyy, izz, offset, order, pointMap( 3 )


    order = size( Pgrid, 1 )
    
!    allocate( pointMap( 3, npts ), distanceMap( 3, npts ), phase( npts ), stat=ierr )
!    if( ierr .ne. 0 ) return

    ! This should be hoisted and put in system
    call inv3x3( avecs, invAvecs, ierr )
    if( ierr .ne. 0 ) return

    dims(1) = size( wvfnOnGrid, 1 )
    dims(2) = size( wvfnOnGrid, 2 )
    dims(3) = size( wvfnOnGrid, 3 )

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
    allocate( P(order,order), QGrid(order,order), Q(order), RGrid(order) )
    dx = 1.0_dp / dims( 1 )
    dy = 1.0_dp / dims( 2 )
    dz = 1.0_dp / dims( 3 )

    do ir = 1, nr
      do il = 1, nl

        do j = 1, 3
          rvec( j ) = dot_product( invAvecs( :, j ), posn( :, il, ir ) )
        enddo

        phse = dot_product( qcart(:), posn(:,il,ir) )
        do i = 1, 3
          do while( rvec(i) .gt. 1.0_DP )
            rvec(i) = rvec(i) - 1.0_DP
          end do
          do while( rvec(i) .lt. 0.0_DP )
            rvec(i) = rvec(i) + 1.0_DP
          end do
        enddo

        phase = cmplx( dcos(phse), dsin(phse), DP )

        ! For fourth order we want index=2 to be just below
        pointMap( : ) = 1 + floor( rvec( : ) * real( dims(:), DP ) )
        do j = 1, 3
          if( pointMap( j ) .lt. 1 ) pointMap( j ) = pointMap( j ) + dims(j)
          if( pointMap( j ) .gt. dims(j) ) pointMap( j ) = pointMap( j ) - dims(j)
        enddo

        ! distance is mapped to point 2 still
        distanceMap(:) = ( rvec( : ) * real( dims(:), DP ) - floor( rvec( : ) * real( dims(:), DP ) ) ) &
                          / real(dims( : ), DP )

        do iz = 0, order - 1
          izz = pointMap( 3 ) + iz - offset
          if( izz .gt. dims( 3 ) ) izz = izz - dims( 3 )
          if( izz .lt. 1 ) izz = izz + dims( 3 )

          do iy = 0, order - 1
            iyy = pointMap( 2 ) + iy - offset
            if( iyy .gt. dims( 2 ) ) iyy = iyy - dims( 2 )
            if( iyy .lt. 1 ) iyy = iyy + dims( 2 )

            if( .not. isInitGrid( pointMap( 1 ), iyy, izz ) ) then

              call MakeLagrange( order, pointMap( 1 ), iyy, izz, wvfnOnGrid(:,:,:), &
                              Pgrid( :, pointMap( 1 ), iyy, izz ) )
              isInitGrid( pointMap( 1 ), iyy, izz ) = .true.
            endif

          enddo ! iy
        enddo ! iz

        do iz = 1, order
          izz = pointMap( 3 ) + iz - 1 - offset
          if( izz .gt. dims( 3 ) ) izz = izz - dims( 3 )
          if( izz .lt. 1 ) izz = izz + dims( 3 )

          do iy = 1, order
            iyy = pointMap( 2 ) + iy - 1 - offset
            if( iyy .gt. dims( 2 ) ) iyy = iyy - dims( 2 )
            if( iyy .lt. 1 ) iyy = iyy + dims( 2 )

            P(iy,iz) = evalLagrange( order, distanceMap( 1 ), dx, &
                       Pgrid( :, pointMap( 1 ), iyy, izz ) )
          enddo
        enddo


        do iz = 1, order
          call makeLagrange( order, P(:,iz), QGrid(:,iz) )
          Q(iz) = evalLagrange( order, distanceMap( 2 ), dy, Qgrid(:,iz) )
        enddo

        call makeLagrange( order, Q, RGrid )
        R = evalLagrange( order, distanceMap( 3 ), dz, Rgrid )

        wvfnInSphere( il, ir ) = R * phase

      enddo ! il
    enddo ! ir

    deallocate( P, Q, QGrid, RGrid )

  end subroutine cks_ComplexDoLagrange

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
    if ( r .lt. 0.0000000001_dp ) r = 1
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
    case default
       f = 0.0_DP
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

end module ocean_cks

! Copyright (C) 2019 OCEAN collaboration
!
! This file is part of the OCEAN project and distributed under the terms 
! of the University of Illinois/NCSA Open Source License. See the file 
! `License' in the root directory of the present distribution.
!
!
! by John Vinson 06-2019
!
!
module ocean_tmels
  use AI_kinds, only : DP
#ifdef MPI_F08
  use ocean_mpi, only : MPI_File
#endif

  implicit none
  private

  logical, save :: is_init = .false.
#ifdef MPI_F08
  type(MPI_File), save :: tmelsFH
#else
  integer, save :: tmelsFH
#endif
#ifdef MPI
  integer, allocatable, save :: conBandEnd(:)
#endif

  public :: ocean_tmels_open, ocean_tmels_close, ocean_tmels_calc, ocean_tmels_legacy

  contains


  subroutine ocean_tmels_calc( ikpt, ispin, valGvecs, conGvecs, ValUofG, conUofG, ierr )
    integer, intent( in ) :: ikpt, ispin, valGvecs(:,:), conGvecs(:,:)
    complex(DP), intent( in ) :: ValUofG(:,:), conUofG(:,:)
    integer, intent(inout) :: ierr

    complex(DP), allocatable :: tmels(:,:)
    integer, allocatable :: gVecMap(:)
    integer :: i, j, k, nGV, nGC, nValBands, nConBands

    if( .not. is_init ) then
      ierr = 10123
      return
    endif
    if( ikpt .lt. 1 ) return

    nValBands = size( valUofG, 2 )
    nConBands = size( conUofG, 2 )
    allocate( tmels( nValBands, nConBands ), stat=ierr )
    if( ierr .ne. 0 ) return
    ! for openmp move to first touch
    tmels = 0.0_DP
    nGV = size( valGvecs, 2 )
    nGC = size( conGvecs, 2 )

    allocate( gVecMap( nGV ), stat=ierr )
    if( ierr .ne. 0 ) return
    do i = 1, nGV
      do j = i, nGC
        if( valGvecs( 1, i ) .eq. conGvecs( 1, j ) &
            .and. valGvecs( 2, i ) .eq. conGvecs( 2, j ) & 
            .and. valGvecs( 3, i ) .eq. conGvecs( 3, j ) ) then
          gVecMap( i ) = j
          goto 11
        endif
      enddo
      do j = 1, min( nGC, i - 1 )
        if( valGvecs( 1, i ) .eq. conGvecs( 1, j ) .and. valGvecs( 2, i ) .eq. conGvecs( 2, j ) &
            .and. valGvecs( 3, i ) .eq. conGvecs( 3, j ) ) then
          gVecMap( i ) = j
          goto 11
        endif
      enddo
      gVecMap( i ) = 0
11      continue
    enddo
    
    do i = 1, nConBands
      do j = 1, nValBands
        do k = 1, nGV
          if( gVecMap( k ) .ne. 0 ) then
            tmels( j, i ) = tmels( j, i ) + conUofG( gVecMap( k ), i ) * conjg( valUofG( k, j ) )
!            tmels( j, i ) = tmels( j, i ) + conjg( conUofG( gVecMap( k ), i ) ) * valUofG( k, j )
          endif
        enddo
      enddo
    enddo
  

    deallocate( gVecMap )
#ifdef MPI
    call tmels_write( ikpt, ispin, tmels, ierr )
#else
    write( tmelsFH, iostat=ierr ) tmels
#endif

  end subroutine ocean_tmels_calc

#ifdef MPI
  ! Gather consecutive conduction-band columns within each pool before its root writes them.
  subroutine tmels_write( ikpt, ispin, tmels, ierr )
    use ocean_dft_files, only : odf_nprocPerPool, odf_poolID, odf_poolComm
    use ocean_mpi, only : MPI_DOUBLE_COMPLEX, MPI_OFFSET_KIND, MPI_GATHERV, MPI_ERR_COUNT
    use prep_system, only : params
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop

    integer, intent( in ) :: ikpt, ispin
    complex(DP), contiguous, target, intent( in ) :: tmels(:,:)
    integer, intent( inout ) :: ierr

    integer, parameter :: maxWriteBytes = 64 * 1024 * 1024
    complex(DP), allocatable :: writeBuffer(:,:)
    complex(DP), target :: emptySend(1,1)
    complex(DP), contiguous, pointer :: sendBuffer(:,:)
    integer :: counts(odf_nprocPerPool()), displs(odf_nprocPerPool())
    integer :: nprocPool, poolRank, nValBands, nConBands, bandsPerWrite
    integer :: firstBand, lastBand, first, last, id
    integer(MPI_OFFSET_KIND) :: offset

    nprocPool = odf_nprocPerPool()
    poolRank = odf_poolID()
    nValBands = size( tmels, 1 )
    nConBands = conBandEnd(nprocPool)
    if( size( tmels, 2 ) .ne. conBandEnd(poolRank+1) - conBandEnd(poolRank) ) then
      ierr = MPI_ERR_COUNT
      return
    endif
    if( nValBands .eq. 0 .or. nConBands .eq. 0 ) return

    ! Keep the buffer bounded without splitting a conduction-band column.
    bandsPerWrite = max( 1, maxWriteBytes / (storage_size(emptySend)/8) / nValBands )
    bandsPerWrite = min( bandsPerWrite, nConBands )
    if( nprocPool .gt. 1 ) then
      if( poolRank .eq. 0 ) then
        allocate( writeBuffer(nValBands, bandsPerWrite), stat=ierr )
      else
        ! MPI ignores the receive buffer on nonroots.
        allocate( writeBuffer(1,1), stat=ierr )
      endif
      if( ierr .ne. 0 ) return
    endif

    ! The native MPI file view expresses offsets in complex elements.
    offset = ( (int(ispin, MPI_OFFSET_KIND) - 1) * params%nkpts + ikpt - 1 ) * nValBands * nConBands
    if( poolRank .eq. 0 ) write(6,*) ikpt, offset
    do firstBand = 1, nConBands, bandsPerWrite
      lastBand = firstBand - 1 + min( bandsPerWrite, nConBands - firstBand + 1 )
      if( nprocPool .eq. 1 ) then
        call tmels_write_block( offset, tmels(:,firstBand:lastBand), ierr )
      else
        ! Intersect each rank's columns with this chunk and rebase to the receive buffer.
        do id = 1, nprocPool
          first = max( firstBand, conBandEnd(id-1) + 1 )
          last = min( lastBand, conBandEnd(id) )
          counts(id) = nValBands * max( 0, last - first + 1 )
          displs(id) = 0
          if( counts(id) .gt. 0 ) displs(id) = nValBands * ( first - firstBand )
        enddo

        id = poolRank + 1
        sendBuffer => emptySend
        if( counts(id) .gt. 0 ) then
          first = max( 1, firstBand - conBandEnd(poolRank) )
          last = first - 1 + counts(id) / nValBands
          sendBuffer => tmels(:,first:last)
        endif
        call screen_tk_start( "tmels-gather" )
        call MPI_GATHERV( sendBuffer, counts(id), MPI_DOUBLE_COMPLEX, writeBuffer, counts, displs, &
                          MPI_DOUBLE_COMPLEX, 0, odf_poolComm(), ierr )
        call screen_tk_stop( "tmels-gather" )
        if( ierr .ne. 0 ) return
        if( poolRank .eq. 0 ) then
          call tmels_write_block( offset, writeBuffer(:,1:lastBand-firstBand+1), ierr )
        endif
      endif
      if( ierr .ne. 0 ) return
      offset = offset + int( lastBand - firstBand + 1, MPI_OFFSET_KIND ) * nValBands
    enddo

  end subroutine tmels_write

  ! Time the payload write separately from assembling its buffer.
  subroutine tmels_write_block( offset, block, ierr )
    use ocean_mpi, only : MPI_DOUBLE_COMPLEX, MPI_OFFSET_KIND, MPI_STATUS_IGNORE, MPI_FILE_WRITE_AT
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop
    integer(MPI_OFFSET_KIND), intent( in ) :: offset
    complex(DP), contiguous, intent( in ) :: block(:,:)
    integer, intent( inout ) :: ierr

    call screen_tk_start( "tmels-write" )
    call MPI_FILE_WRITE_AT( tmelsFH, offset, block, size(block), MPI_DOUBLE_COMPLEX, MPI_STATUS_IGNORE, ierr )
    call screen_tk_stop( "tmels-write" )
  end subroutine tmels_write_block
#endif

  subroutine ocean_tmels_open( ierr )
    use ocean_mpi, only : myid, root
#ifdef MPI
    use ocean_mpi, only : comm, &
                          MPI_MODE_WRONLY, MPI_MODE_CREATE, MPI_MODE_UNIQUE_OPEN, MPI_INFO_NULL, &
                          MPI_OFFSET_KIND, MPI_DOUBLE_COMPLEX, MPI_ERR_COUNT, MPI_FILE_OPEN, MPI_FILE_SET_VIEW
    use ocean_dft_files, only : odf_nprocPerPool, odf_getBandsForPoolID, ODF_CONDUCTION
#endif
    use prep_system, only : params

    integer, intent( inout ) :: ierr

#ifdef MPI
    integer :: fflags, id, nprocPool
#endif

    if( myid .eq. root ) then
      open( unit=99, file='tmels.info', form='formatted', status='unknown', iostat=ierr )
      if( ierr .ne. 0 ) return
      write(99,*,iostat=ierr) params%brange(2)-params%brange(1)+1, params%brange(3), params%brange(4), &
                             params%nkpts, params%nspin
      if( ierr .ne. 0 ) return
      close(99,iostat=ierr)
      if( ierr .ne. 0 ) return
    endif
#ifdef MPI
    nprocPool = odf_nprocPerPool()
    allocate( conBandEnd(0:nprocPool), stat=ierr )
    if( ierr .ne. 0 ) return
    conBandEnd(0) = 0
    do id = 1, nprocPool
      conBandEnd(id) = conBandEnd(id-1) + odf_getBandsForPoolID( id-1, ODF_CONDUCTION )
    enddo
    if( conBandEnd(nprocPool) .ne. params%brange(4) - params%brange(3) + 1 ) then
      ierr = MPI_ERR_COUNT
      return
    endif

    fflags = IOR( MPI_MODE_WRONLY, MPI_MODE_CREATE )
    fflags = IOR( fflags, MPI_MODE_UNIQUE_OPEN )
    call MPI_FILE_OPEN( comm, "ptmels.dat", fflags, MPI_INFO_NULL, tmelsFH, ierr )
    if( ierr .ne. 0 ) return

    call MPI_FILE_SET_VIEW( tmelsFH, 0_MPI_OFFSET_KIND, MPI_DOUBLE_COMPLEX, MPI_DOUBLE_COMPLEX, &
                            "native", MPI_INFO_NULL, ierr )
#else
    open( file='ptmels', form='unformatted', status='unknown', newunit=tmelsFH, access='stream', iostat=ierr )
#endif
    if( ierr .ne. 0 ) return
    is_init = .true.
  end subroutine ocean_tmels_open

  subroutine ocean_tmels_close( ierr )
#ifdef MPI
    use ocean_mpi, only : MPI_FILE_CLOSE
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop
#endif
    integer, intent( inout ) :: ierr

#ifdef MPI
    call screen_tk_start( "tmels-close" )
    call MPI_FILE_CLOSE( tmelsFH, ierr )
    call screen_tk_stop( "tmels-close" )
    deallocate( conBandEnd )
#else
    close( tmelsFH, iostat=ierr )
#endif
    is_init = .false.
  end subroutine


!# define TESTMPI
  subroutine ocean_tmels_legacy( nv, nc, nk, nspin, ierr )
    use ocean_mpi
    integer, intent( in ) :: nv, nc, nk, nspin
    integer, intent( inout ) :: ierr

    complex(dp), allocatable :: ttt( :, : )
    integer :: ispn, ik, fh, elements
    integer(8) :: offset

#ifdef TESTMPI
    call MPI_FILE_OPEN( comm, 'ptmels.dat', MPI_MODE_RDONLY, MPI_INFO_NULL, fh, ierr )
    if( ierr .ne. MPI_SUCCESS ) return
    offset = 0
    call MPI_FILE_SET_VIEW( fh, offset, MPI_DOUBLE_COMPLEX, MPI_DOUBLE_COMPLEX, &
                            'native', MPI_INFO_NULL, ierr)
    if( ierr .ne. MPI_SUCCESS ) return
#else
    if( myid .eq. root ) open(unit=98, form='unformatted', access='stream', file='ptmels.dat')
#endif
    allocate( ttt( nv, nc ) )

    if( myid .eq. root ) then
    open( unit=99, file='tmels', form='formatted' )
!JTV if we want to allow spin-flipping transitions we'll need to do it here
    do ispn = 1, nspin
      do ik = 1, nk
        ! Read in the tmels
        offset = nv * nc  * ( ik - 1 )
        elements = nv * nc
#ifdef TESTMPI
        call MPI_FILE_READ_AT( FH, offset, ttt, elements, &
                                   MPI_DOUBLE_COMPLEX, MPI_STATUS_IGNORE, ierr )
        if( ierr .ne. MPI_SUCCESS) return
#else
        read(98) ttt
#endif

        write(99, '(2E23.15)' ) ttt(:,:)

      enddo
    enddo

    close(99)
    endif

#ifdef TESTMPI
    call MPI_FILE_CLOSE( fh, ierr )
    if( ierr .ne. MPI_SUCCESS ) return
#else
    if( myid .eq. root )close(98)
#endif

  end subroutine ocean_tmels_legacy

end module ocean_tmels

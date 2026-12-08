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
#if defined(MPI) && !defined(__OLD_MPI)
#define TMELS_RMA
#endif
module ocean_tmels
  use AI_kinds, only : DP
#ifdef MPI_F08
  use ocean_mpi, only : MPI_File, MPI_Comm
#ifdef TMELS_RMA
  use ocean_mpi, only : MPI_Win
#endif
#endif
#ifdef MPI
  use ocean_mpi, only : MPI_OFFSET_KIND
#endif
#ifdef TMELS_RMA
  use ocean_mpi, only : MPI_ADDRESS_KIND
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
  integer, parameter :: maxWriteBytes = 64 * 1024 * 1024
  integer, parameter :: elementBytes = storage_size((0.0_DP,0.0_DP))/8
  logical, save :: singleRoot = .false.
  integer, allocatable, save :: conBandEnd(:)
#endif
#ifdef TMELS_RMA
#ifdef MPI_F08
  type(MPI_Win), save :: tmelsWin
#else
  integer, save :: tmelsWin
#endif
  complex(DP), contiguous, pointer, asynchronous, save :: rootTmels(:,:) => null()
#endif

  public :: ocean_tmels_open, ocean_tmels_close, ocean_tmels_calc, ocean_tmels_legacy

  contains


  subroutine ocean_tmels_calc( ikpt, ispin, valGvecs, conGvecs, ValUofG, conUofG, ierr )
    integer, intent( in ) :: ikpt, ispin, valGvecs(:,:), conGvecs(:,:)
    complex(DP), intent( in ) :: ValUofG(:,:), conUofG(:,:)
    integer, intent(inout) :: ierr

    complex(DP), allocatable, asynchronous :: tmels(:,:)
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
  ! Gather consecutive conduction-band columns within each pool before submitting them.
  subroutine tmels_write( ikpt, ispin, tmels, ierr )
    use ocean_dft_files, only : odf_nprocPerPool, odf_poolID, odf_poolComm
    use ocean_mpi, only : MPI_DOUBLE_COMPLEX, MPI_GATHERV, MPI_ERR_COUNT
    use prep_system, only : params
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop

    integer, intent( in ) :: ikpt, ispin
    complex(DP), contiguous, target, asynchronous, intent( inout ) :: tmels(:,:)
    integer, intent( inout ) :: ierr

    complex(DP), allocatable, asynchronous :: writeBuffer(:,:)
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
    bandsPerWrite = max( 1, maxWriteBytes / elementBytes / nValBands )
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
        call tmels_write_block( offset, tmels(:,firstBand:lastBand), singleRoot, ierr )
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
          call tmels_write_block( offset, writeBuffer(:,1:lastBand-firstBand+1), singleRoot, ierr )
        endif
      endif
      if( ierr .ne. 0 ) return
      offset = offset + int( lastBand - firstBand + 1, MPI_OFFSET_KIND ) * nValBands
    enddo

  end subroutine tmels_write

  ! Either write a pool's chunk or deliver it to the same offset on rank zero.
  subroutine tmels_write_block( offset, block, toWindow, ierr, written )
    use ocean_mpi, only : MPI_DOUBLE_COMPLEX, MPI_STATUS_IGNORE, MPI_FILE_WRITE_AT, MPI_GET_COUNT
#ifdef MPI_F08
    use ocean_mpi, only : MPI_Status
#else
    use ocean_mpi, only : MPI_STATUS_SIZE
#endif
#ifdef TMELS_RMA
    use ocean_mpi, only : root, MPI_PUT, MPI_WIN_FLUSH_LOCAL, MPI_F_SYNC_REG, &
                          MPI_ASYNC_PROTECTS_NONBLOCKING
#endif
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop
    integer(MPI_OFFSET_KIND), intent( in ) :: offset
    complex(DP), contiguous, asynchronous, intent( inout ) :: block(:,:)
    logical, intent( in ) :: toWindow
    integer, intent( inout ) :: ierr
    integer, intent( out ), optional :: written
#ifdef MPI_F08
    type(MPI_Status) :: status
#else
    integer :: status(MPI_STATUS_SIZE)
#endif

#ifdef TMELS_RMA
    if( toWindow ) then
      call screen_tk_start( "tmels-rma" )
      call MPI_PUT( block, size(block), MPI_DOUBLE_COMPLEX, root, int(offset,MPI_ADDRESS_KIND), &
                    size(block), MPI_DOUBLE_COMPLEX, tmelsWin, ierr )
      if( ierr .eq. 0 ) call MPI_WIN_FLUSH_LOCAL( root, tmelsWin, ierr )
      if( .not. MPI_ASYNC_PROTECTS_NONBLOCKING ) call MPI_F_SYNC_REG( block )
      call screen_tk_stop( "tmels-rma" )
      return
    endif
#endif
    call screen_tk_start( "tmels-write" )
    if( present( written ) ) then
      call MPI_FILE_WRITE_AT( tmelsFH, offset, block, size(block), MPI_DOUBLE_COMPLEX, status, ierr )
    else
      call MPI_FILE_WRITE_AT( tmelsFH, offset, block, size(block), MPI_DOUBLE_COMPLEX, MPI_STATUS_IGNORE, ierr )
    endif
    call screen_tk_stop( "tmels-write" )
    if( present( written ) ) then
      if( ierr .eq. 0 ) call MPI_GET_COUNT( status, MPI_DOUBLE_COMPLEX, written, ierr )
      if( ierr .ne. 0 ) written = -1
    endif
  end subroutine tmels_write_block

#ifdef TMELS_RMA
  ! Allocate MPI-owned memory only on rank zero for the complete matrix.
  subroutine tmels_open_window( ierr )
    use iso_c_binding, only : c_ptr, c_f_pointer
    use ocean_mpi, only : comm, myid, root, MPI_INFO_NULL, MPI_ERR_COUNT, MPI_ERRORS_RETURN, &
                          MPI_WIN_ALLOCATE, MPI_WIN_SET_ERRHANDLER, MPI_WIN_LOCK, MPI_LOCK_SHARED
    use ocean_dft_files, only : odf_poolID
    use prep_system, only : params
    integer, intent( inout ) :: ierr

    integer, parameter :: sizeKind = selected_int_kind( max( range(0_MPI_ADDRESS_KIND), range(0_MPI_OFFSET_KIND) ) )
    integer(sizeKind), parameter :: byteLimit = min( int(huge(0_MPI_ADDRESS_KIND),sizeKind), &
                                                     int(huge(0_MPI_OFFSET_KIND),sizeKind) )
    integer(sizeKind) :: dims(4), bytes
    integer(MPI_ADDRESS_KIND) :: localBytes
    type(c_ptr) :: base
    integer :: i

    dims = [ int(params%brange(2),sizeKind) - params%brange(1) + 1, &
             int(params%brange(4),sizeKind) - params%brange(3) + 1, &
             int(params%nkpts,sizeKind), int(params%nspin,sizeKind) ]
    bytes = elementBytes
    do i = 1, size(dims)
      if( dims(i) .le. 0 ) exit
      if( bytes .gt. byteLimit / dims(i) ) exit
      bytes = bytes * dims(i)
    enddo
    if( i .le. size(dims) .or. dims(1) .gt. huge(0) .or. dims(2) .gt. huge(0) ) then
      if( myid .eq. root ) write(6,*) 'Single-root ptmels: invalid or unrepresentable matrix dimensions', dims
      ierr = MPI_ERR_COUNT
      return
    endif
    localBytes = 0
    if( myid .eq. root ) then
      localBytes = int(bytes,MPI_ADDRESS_KIND)
      write(6,'(a,i0,a)') 'Single-root ptmels window requires ', bytes, ' bytes on rank zero'
      flush(6)
    endif
    call MPI_WIN_ALLOCATE( localBytes, elementBytes, MPI_INFO_NULL, comm, base, tmelsWin, ierr )
    if( ierr .ne. 0 ) then
      write(6,*) 'Single-root ptmels: MPI_WIN_ALLOCATE failed', ierr
      return
    endif
    call MPI_WIN_SET_ERRHANDLER( tmelsWin, MPI_ERRORS_RETURN, ierr )
    if( ierr .ne. 0 ) return
    if( myid .eq. root ) call c_f_pointer( base, rootTmels, [ dims(1), product(dims(2:)) ] )
    if( odf_poolID() .eq. 0 .or. myid .eq. root ) call MPI_WIN_LOCK( MPI_LOCK_SHARED, root, 0, tmelsWin, ierr )
  end subroutine tmels_open_window
#endif

  ! Open the same native complex file view on either the PREP or the root communicator.
  subroutine tmels_open_file( fileComm, ierr )
    use ocean_mpi, only : MPI_MODE_WRONLY, MPI_MODE_CREATE, MPI_MODE_UNIQUE_OPEN, MPI_INFO_NULL, &
                          MPI_DOUBLE_COMPLEX, MPI_FILE_OPEN, MPI_FILE_SET_VIEW
#ifdef MPI_F08
    type(MPI_Comm), intent( in ) :: fileComm
#else
    integer, intent( in ) :: fileComm
#endif
    integer, intent( inout ) :: ierr
    integer :: fflags, closeError

    fflags = IOR( MPI_MODE_WRONLY, MPI_MODE_CREATE )
    fflags = IOR( fflags, MPI_MODE_UNIQUE_OPEN )
    call MPI_FILE_OPEN( fileComm, "ptmels.dat", fflags, MPI_INFO_NULL, tmelsFH, ierr )
    if( ierr .ne. 0 ) return
    call MPI_FILE_SET_VIEW( tmelsFH, 0_MPI_OFFSET_KIND, MPI_DOUBLE_COMPLEX, MPI_DOUBLE_COMPLEX, &
                            "native", MPI_INFO_NULL, ierr )
    if( ierr .ne. 0 .and. singleRoot ) call tmels_close_file( closeError )
  end subroutine tmels_open_file

#ifdef TMELS_RMA
  ! Drain the receive window to a native file, bounding each MPI count.
  subroutine tmels_write_root( ierr )
    use ocean_mpi, only : MPI_COMM_SELF, MPI_FILE_SET_SIZE
    integer, intent( inout ) :: ierr
    integer :: nValBands, bandsPerWrite, closeError, written
    integer(MPI_ADDRESS_KIND) :: first, last, ncols
    integer(MPI_OFFSET_KIND) :: elements

    call tmels_open_file( MPI_COMM_SELF, ierr )
    if( ierr .ne. 0 ) return
    elements = size(rootTmels,kind=MPI_OFFSET_KIND)
    call MPI_FILE_SET_SIZE( tmelsFH, elements*elementBytes, ierr )
    written = -1
    if( ierr .eq. 0 .and. elements .le. huge(written) ) then
      call tmels_write_block( 0_MPI_OFFSET_KIND, rootTmels, .false., ierr, written )
    endif
    ! Chunk the write if the count is too large or MPI reports a short write.
    if( ierr .eq. 0 .and. written .ne. elements ) then
      nValBands = size(rootTmels,1)
      ncols = size(rootTmels,2,kind=MPI_ADDRESS_KIND)
      bandsPerWrite = max( 1, maxWriteBytes / elementBytes / nValBands )
      do first = 1, ncols, int(bandsPerWrite,MPI_ADDRESS_KIND)
        last = min( ncols, first + bandsPerWrite - 1 )
        call tmels_write_block( int(first-1,MPI_OFFSET_KIND)*nValBands, rootTmels(:,first:last), .false., ierr )
        if( ierr .ne. 0 ) exit
      enddo
    endif
    call tmels_close_file( closeError )
    if( ierr .eq. 0 ) ierr = closeError
  end subroutine tmels_write_root

  ! Complete incoming puts before reading the target, including on separate-memory windows.
  subroutine tmels_close_window( ierr )
    use ocean_mpi, only : comm, myid, root, MPI_INTEGER, MPI_WIN_FLUSH, MPI_BARRIER, MPI_WIN_SYNC, &
                          MPI_WIN_UNLOCK, MPI_WIN_FREE, MPI_BCAST, MPI_F_SYNC_REG, MPI_ASYNC_PROTECTS_NONBLOCKING
    use ocean_dft_files, only : odf_poolID
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop
    integer, intent( inout ) :: ierr
    integer :: writeError

    call screen_tk_start( "tmels-rma-sync" )
    ! Unlock completes the remote puts. Rank zero keeps its lock through MPI_WIN_SYNC.
    if( myid .eq. root ) then
      call MPI_WIN_FLUSH( root, tmelsWin, ierr )
    else if( odf_poolID() .eq. 0 ) then
      call MPI_WIN_UNLOCK( root, tmelsWin, ierr )
    endif
    if( ierr .ne. 0 ) return
    call MPI_BARRIER( comm, ierr )
    if( ierr .ne. 0 ) return
    if( myid .eq. root ) then
      call MPI_WIN_SYNC( tmelsWin, ierr )
      if( ierr .ne. 0 ) return
      if( .not. MPI_ASYNC_PROTECTS_NONBLOCKING ) call MPI_F_SYNC_REG( rootTmels )
      call MPI_WIN_UNLOCK( root, tmelsWin, ierr )
    endif
    call screen_tk_stop( "tmels-rma-sync" )
    if( ierr .ne. 0 ) return

    writeError = 0
    if( myid .eq. root ) call tmels_write_root( writeError )
    call MPI_WIN_FREE( tmelsWin, ierr )
    nullify( rootTmels )
    if( ierr .ne. 0 ) return
    call MPI_BCAST( writeError, 1, MPI_INTEGER, root, comm, ierr )
    if( ierr .eq. 0 ) ierr = writeError
  end subroutine tmels_close_window
#endif

  ! Time file close independently of both data movement and writes.
  subroutine tmels_close_file( ierr )
    use ocean_mpi, only : MPI_FILE_CLOSE
    use screen_timekeeper, only : screen_tk_start, screen_tk_stop
    integer, intent( out ) :: ierr

    call screen_tk_start( "tmels-close" )
    call MPI_FILE_CLOSE( tmelsFH, ierr )
    call screen_tk_stop( "tmels-close" )
  end subroutine tmels_close_file
#endif

  subroutine ocean_tmels_open( ierr )
    use ocean_mpi, only : myid, root
#ifdef MPI
    use ocean_mpi, only : comm, nproc, MPI_ERR_COUNT, MPI_ERR_OTHER
    use ocean_dft_files, only : odf_nprocPerPool, odf_getBandsForPoolID, ODF_CONDUCTION
#endif
    use prep_system, only : params, calcParams

    integer, intent( inout ) :: ierr

#ifdef MPI
    integer :: id, nprocPool

    singleRoot = calcParams%tmelsSingleRoot .and. nproc .gt. 1
    if( singleRoot ) then
#ifdef TMELS_RMA
      call tmels_open_window( ierr )
      if( ierr .ne. 0 ) return
#else
      if( myid .eq. root ) write(6,*) 'Single-root ptmels requires MPI-3 module bindings'
      ierr = MPI_ERR_OTHER
      return
#endif
    endif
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

    if( .not. singleRoot ) call tmels_open_file( comm, ierr )
#else
    open( file='ptmels', form='unformatted', status='unknown', newunit=tmelsFH, access='stream', iostat=ierr )
#endif
    if( ierr .ne. 0 ) return
    is_init = .true.
  end subroutine ocean_tmels_open

  subroutine ocean_tmels_close( ierr )
    integer, intent( inout ) :: ierr

#ifdef MPI
    if( .not. singleRoot ) then
      call tmels_close_file( ierr )
#ifdef TMELS_RMA
    else
      call tmels_close_window( ierr )
#endif
    endif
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

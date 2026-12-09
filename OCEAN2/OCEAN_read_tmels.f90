subroutine OCEAN_read_tmels( sys, p, file_selector, ierr )
  use OCEAN_mpi
  use OCEAN_system
  use OCEAN_psi

  implicit none

  type(O_system), intent( in ) :: sys
  type(OCEAN_vector), intent( inout ) :: p
  integer, intent( in ) :: file_selector
  integer, intent( inout ) :: ierr


  integer :: nbc(2), nbv, nk, ik, fh, i, j
  integer :: ispn, ibeta, ibw, ivb(4), close_err

  real(dp) :: inv_qlength, qinb(3), max_psi, su
  complex(dp), allocatable :: psi_in(:,:)
  real(dp), allocatable :: psi_transpose(:,:), re_wgt(:,:,:), im_wgt(:,:,:)

#ifdef MPI
  integer :: count, mpierr
#endif

  max_psi = 0.0_dp

! qlength
  qinb(:) = sys%qinunitsofbvectors(:)
    
  inv_qlength = (qinb(1) * sys%bvec(1,1) + qinb(2) * sys%bvec(1,2) + qinb(3) * sys%bvec(1,3) ) ** 2 &
              + (qinb(1) * sys%bvec(2,1) + qinb(2) * sys%bvec(2,2) + qinb(3) * sys%bvec(2,3) ) ** 2 &
              + (qinb(1) * sys%bvec(3,1) + qinb(2) * sys%bvec(3,2) + qinb(3) * sys%bvec(3,3) ) ** 2 
  inv_qlength = 1.0_dp / dsqrt( inv_qlength )
!  inv_qlength = dsqrt( inv_qlength )


  if( sys%cur_run%num_bands .ne. ( sys%brange(4)-sys%brange(3)+1 ) ) then
    if(myid .eq. root ) write(6,*) 'Conduction band mismatch!', sys%cur_run%num_bands, ( sys%brange(4)-sys%brange(3)+1 ) 
    ierr = -1
    return
  endif
  if( sys%cur_run%val_bands .ne. ( sys%brange(2)-sys%brange(1)+1 ) ) then
    if(myid .eq. root ) write(6,*) 'Valence band mismatch!', sys%cur_run%val_bands, ( sys%brange(2)-sys%brange(1)+1 )
    ierr = -1
    return
  endif

!DASb
!  write(*,*) "DAS nspin, nalpha, nbeta, valhamsp:",sys%nspn, sys%nalpha, sys%nbeta, sys%valence_ham_spin
!DASe

  select case (file_selector )
  
  case( 1 )

    if( myid .eq. root ) then
      write(6,*) 'Inverse Q-length:', inv_qlength
      open(newunit=fh,file='tmels.info',form='formatted',status='old',iostat=ierr)
      if( ierr .ne. 0 ) then
        write(6,*) 'Unable to open tmels.info:', ierr
        goto 111
      endif
      read(fh,*,iostat=ierr) nbv, nbc, nk
      close(fh,iostat=close_err)
      if( ierr .eq. 0 ) ierr = close_err
      if( ierr .ne. 0 ) then
        write(6,*) 'Unable to read or close tmels.info:', ierr
        goto 111
      endif

      if( nk .ne. sys%nkpts .or. nk .lt. 1 ) then
        write(6,*) 'tmels.info mismatch: nkpts', nk, sys%nkpts
        ierr = -1
        goto 111
      endif
      ivb = sys%brange - sys%file_brange(1) + 1
      if( sys%cur_run%val_bands .lt. 1 .or. sys%cur_run%num_bands .lt. 1 .or. &
          ivb(1) .lt. 1 .or. ivb(2) .gt. nbv .or. &
          sys%brange(3) .lt. nbc(1) .or. sys%brange(4) .gt. nbc(2) ) then
        write(6,*) 'tmels.info mismatch: band ranges'
        ierr = -1
        goto 111
      endif
      if( sys%bwflg ) then
        if( ivb(3) .lt. 1 .or. ivb(4) .gt. nbv .or. &
            sys%brange(1) .lt. nbc(1) .or. sys%brange(2) .gt. nbc(2) ) then
          write(6,*) 'tmels.info mismatch: backward band ranges'
          ierr = -1
          goto 111
        endif
      endif

      allocate( psi_in( nbv, nbc(1):nbc(2) ), &
                psi_transpose( sys%cur_run%val_bands, sys%cur_run%num_bands ), stat=ierr )
      if( ierr .ne. 0 ) then
        write(6,*) 'Unable to allocate the ptmels.dat input buffer:', ierr
        goto 111
      endif
      open(newunit=fh,file='ptmels.dat',form='unformatted',status='old',access='stream',iostat=ierr)
      if( ierr .ne. 0 ) then
        write(6,*) 'Unable to open ptmels.dat:', ierr
        goto 111
      endif

      p%valr = 0.0_DP
      p%vali = 0.0_DP

!JTV if we want to allow spin-flipping transitions we'll need to do it here
      do ispn = 1, min( sys%nspn, sys%valence_ham_spin )
        ibeta = ispn * ispn
        do ik = 1, sys%nkpts
          read(fh,iostat=ierr) psi_in
          if( ierr .ne. 0 ) then
            write(6,*) 'Unable to read ptmels.dat at spin and k-point', ispn, ik, ierr
            exit
          endif

          psi_transpose( :, : ) = inv_qlength * real( psi_in( ivb(1):ivb(2), sys%brange(3):sys%brange(4) ), DP )
          p%valr(1:sys%cur_run%num_bands,1:sys%cur_run%val_bands,ik,ibeta,1) = transpose( psi_transpose )

          psi_transpose( :, : ) = inv_qlength * &
                                real( aimag( psi_in( ivb(1):ivb(2), sys%brange(3):sys%brange(4) ) ), DP )
          p%vali(1:sys%cur_run%num_bands,1:sys%cur_run%val_bands,ik,ibeta,1) = -transpose( psi_transpose )

          max_psi = max( max_psi, maxval( p%valr(1:sys%cur_run%num_bands,1:sys%cur_run%val_bands,ik,ibeta,1) ) )

          if( sys%bwflg ) then
            p%valr(1:sys%cur_run%num_bands,1:sys%cur_run%val_bands,ik,ibeta,2) = inv_qlength * &
              real( psi_in( ivb(3):ivb(4), sys%brange(1):sys%brange(2) ), DP )
            p%vali(1:sys%cur_run%num_bands,1:sys%cur_run%val_bands,ik,ibeta,2) = -inv_qlength * &
              real( aimag( psi_in( ivb(3):ivb(4), sys%brange(1):sys%brange(2) ) ), DP )
          endif
        enddo
        if( ierr .ne. 0 ) exit
        su = 0.0_DP

        do ibw = 1, sys%nbw
          do ik = 1, sys%nkpts
            do i = 1, sys%cur_run%val_bands
              do j = 1, sys%cur_run%num_bands
                su = su + p%valr( j, i, ik, ibeta, ibw )**2 + p%vali( j, i, ik, ibeta, ibw )**2
              enddo
            enddo
          enddo
        enddo

        su = sqrt( su )
        write(6,*) 'pnorm=', su, sys%cur_run%val_bands, sys%cur_run%num_bands, ispn, ibeta
      enddo

      close(fh,iostat=close_err)
      if( close_err .ne. 0 ) write(6,*) 'Unable to close ptmels.dat:', close_err
      if( ierr .eq. 0 ) ierr = close_err
      deallocate( psi_in, psi_transpose )
      if( ierr .ne. 0 ) goto 111

      ! If using force_val_ham_spin.ipt then copy the transition matrix elements
      if( sys%valence_ham_spin .gt. sys%nspn ) then
        write(6,*) '--!!!!!!! Using force_val_ham_spin'
        p%valr( :, :, :, 4, : ) = p%valr( :, :, :, 1, : )
        p%vali( :, :, :, 4, : ) = p%vali( :, :, :, 1, : )
        write(6,*) '--!!!!!!!'
      endif
    endif

111 continue
#ifdef MPI
    if( nproc .gt. 1 ) then
      ! Share the root's read status before broadcasting either part of the vector.
      call MPI_BCAST( ierr, 1, MPI_INTEGER, root, comm, mpierr )
      if( mpierr .ne. MPI_SUCCESS ) ierr = mpierr
      if( ierr .ne. 0 ) return

      count = size( p%valr )
      call MPI_BCAST( p%valr, count, MPI_DOUBLE_PRECISION, root, comm, ierr )
      if( ierr .eq. MPI_SUCCESS ) call MPI_BCAST( p%vali, count, MPI_DOUBLE_PRECISION, root, comm, ierr )
    endif
#endif
    if( ierr .ne. 0 ) return

#if DEBUG
    if( myid .eq. 0 ) then
      ibeta = min( sys%nspn, sys%valence_ham_spin )**2
      open(unit=99,file='tmels.test',form='formatted',status='unknown')
      do ik = 1, sys%nkpts
        do j = 1, sys%brange(4)-sys%brange(3)+1
           do i = 1, sys%brange(2)-sys%brange(1) + 1
             write(99,*) p%valr( j, i, ik, ibeta, 1 ), -p%vali( j, i, ik, ibeta, 1 ) 
           enddo
        enddo
      enddo
        close(99)
    endif
#endif



  case( 0 )

    if( myid .eq. root ) then
      write(6,*) 'Inverse Q-length:', inv_qlength
#if 0
      open(unit=99,file='tmels.info',form='formatted',status='old')
      read(99,*) nbv, nbc(1), nbc(2), nk
      close(99)
      if( nk .ne. sys%nkpts ) then
        write(6,*) 'tmels.info mismatch: nkpts'
        ierr = -1
        return
      endif
#endif
      nbv = sys%brange(2)-sys%brange(1) + 1
      nbc(1) = sys%brange(3)
      nbc(2) = sys%brange(4)
      nk = sys%nkpts



      allocate( re_wgt( 0:3, nbv, nbc(2)-nbc(1)+1 ), im_wgt( 0:3, nbv, nbc(2)-nbc(1)+1 ) )
      fh = 99
      open( unit=fh, file='tmels', status='unknown' )
      rewind fh

      ! The user could override nspn=2 with valence_ham_spin=1
      do ispn = 1, min( sys%nspn, sys%valence_ham_spin )  !DAS add spin loop
         ibeta=ispn*ispn     !ibeta maps  to up,up & down,down

         su = 0.0_DP

         do ik = 1, sys%nkpts
            !        do ic = 0, 3
            do j = 1, nbc(2) - nbc(1) + 1
               do i = 1, nbv
                  !              read ( fh, '(2(1x,1e22.15))' ) re_wgt( 0, i, j ), im_wgt( 0, i, j )
                  read ( fh, * ) re_wgt( 0, i, j ), im_wgt( 0, i, j )
               end do
            end do
            !        end do
            do i = 1, sys%cur_run%val_bands
               do j = 1, sys%cur_run%num_bands
                  p%valr( j, i, ik, ibeta, 1 ) = re_wgt( 0, i, j )
                  p%vali( j, i, ik, ibeta, 1 ) = -im_wgt( 0, i, j )
                  su = su + re_wgt( 0, i, j ) * re_wgt( 0, i, j ) + im_wgt( 0, i, j ) * im_wgt( 0, i, j )
               end do
            end do
         end do

         su = sqrt( su )
         write(6,*) 'pnorm=', su, sys%cur_run%val_bands, sys%cur_run%num_bands, ispn, ibeta

         max_psi = max( max_psi, maxval( abs(p%valr(1:sys%cur_run%num_bands,1:sys%cur_run%val_bands,ik,ibeta,1) ) ) )

      end do

      close( unit=fh )
      !
      deallocate( re_wgt, im_wgt )

      do ibeta=1,sys%nbeta
         
         su = 0.0_DP

         do ik = 1, sys%nkpts
            do i = 1, sys%cur_run%val_bands
               do j = 1, sys%cur_run%num_bands
                  su = su + p%valr( j, i, ik, ibeta,1 ) * p%valr( j, i, ik, ibeta,1 ) & 
                          + p%vali( j, i, ik, ibeta,1 ) * p%vali( j, i, ik, ibeta,1 )
               enddo
            enddo
         enddo

         su = sqrt( su )
         write(6,*) 'pnorm=', su, ibeta

      enddo  !ibeta 


    endif
    
#ifdef MPI
    ! BCAST psi for parallel
    call OCEAN_psi_bcast_full( root, p, ierr )
!    if( nproc .gt. 1 ) ierr = -1000
#endif

  
  case default
    if( myid .eq. root ) write(6,*) "Unsupported tmels format requested: ", file_selector
    ierr = -1
    return
  end select

  if( myid .eq. root ) then
    write(6,*) 'Max Psi:', max_psi
!    open( unit=99,file='psi_test',form='formatted')
!    do ik = 1, sys%nkpts
!      do j = 1, sys%cur_run%num_bands
!        do i = 1, sys%cur_run%val_bands
!          write(99,'(E12.5,X)') cmplx( p%valr( j, i, ik, 1 ), p%vali( j, i, ik, 1 ), DP )
!        enddo
!      enddo
!    enddo
!    close( 99 )
  endif

end subroutine OCEAN_read_tmels

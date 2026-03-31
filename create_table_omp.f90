! Write the energy bands and momentum matrix elements
! over a grid of triangles in the iBZ:

program angiolo
! Modules:
use params
use hamiltonian
use tools
use matrix_element
! Libraries:
use hdf5
use omp_lib 

implicit none
integer,parameter :: npt=4393 ! Number of k-points from file 'kgrid'.

integer(hid_t) :: file_id, dataset_id,dataset_id2, dataspace_id,dataspace_id2
integer(hsize_t),dimension(2) :: dims  = [npt,2*dim]           ! For energy bands.
integer(hsize_t),dimension(2) :: dimsp = [npt,2*dim*(2*dim+1)] ! For MME.
                                  ! It has to be real :( so it has
                                  ! 2*dim*(dim+1)/2 columns intead of just dim*(dim+1)/2.
                                  ! We are only calculating the upper triangle, btw.

integer jx,jy,lx,ly,error,n,l,id
real(8) k(2),e(2*dim),pp(2),kp(npt,2)
complex(8) vecs(2*dim,2*dim),auxp(3)
real(8),allocatable    :: En(:,:),pmx(:,:),pmy(:,:)

integer :: start_count, end_count, rate
real(8) :: elapsed_time_seconds
character(len=60) out_file,nn

call system_clock(count=start_count, count_rate=rate)

! Reading the k sampling from file:
open(11,file='trBZgrid',action='read',status='old')
do l=1,npt
  read(11,*) kp(l,:)
end do!l
close(11)

!! =========================
!! Start of mpi environment:

allocate( En(npt,2*dim) )
allocate( pmx(npt,2*dim*(2*dim+1)) , pmy(npt,2*dim*(2*dim+1)) )
En=0d0; Pmx=czero; Pmy=czero

!$omp parallel private(id,k,e,vecs,pp,auxp) shared(kp,En,Pmx,Pmy)

!! Filling up the matrices:
!! pmx --> x components of p
!! pmy --> y components of p

! Loops over k-points:

!$omp do
do l=1,npt
  k=kp(l,:) 
  auxp=(0d0,0d0)
  call eigsSOC(k,vecs,e)
  En(l,:)=e(:)
  id=1
  ! Column-wise filling:
  do ly=1,2*dim
    do lx=1,ly ! Only calculate the upper triangle
      auxp=pijTNN(lx,ly,k,vecs) !pij is a 3-component complex vector

      pp=[ real(auxp(1)),aimag(auxp(1)) ]
         pmx(l,1+2*(id-1) : 2*id) = pp

      pp=[ real(auxp(2)),aimag(auxp(2)) ]
         pmy(l,1+2*(id-1) : 2*id) = pp

      id=id+1
    end do!ly
  end do!lx
end do!l
!$omp end do

! End of parallel environment
!$omp end parallel

! Dump everything into a .h5 file:
out_file='table100_1p0SOC.h5'
call h5open_f(error) ; call check(error)
call h5fcreate_f( out_file , h5f_acc_trunc_f, file_id, error) ; call check(error)

! eset  => energy bands
! xset => momentum matrix elements x
! yset => momentum matrix elements y

call h5screate_simple_f(2, dims , dataspace_id, error) ; call check(error) !dataspace
call h5dcreate_f(file_id, 'eset' ,h5t_native_double, dataspace_id, dataset_id, error) !dataset
call check(error)
call h5dwrite_f(dataset_id,  h5t_native_double,En, dims, error) ; call check(error)
call h5dclose_f(dataset_id,   error)
call h5sclose_f(dataspace_id, error)

! px
call h5screate_simple_f(2, dimsp, dataspace_id, error) ; call check(error)
call h5dcreate_f(file_id, 'xset', H5T_native_double, dataspace_id, dataset_id, error)
call check(error)
call h5dwrite_f(dataset_id, h5t_native_double,pmx,dimsp, error) ; call check(error)
call h5dclose_f(dataset_id, error)
call h5sclose_f(dataspace_id, error)

! py
call h5screate_simple_f(2, dimsp, dataspace_id, error) ; call check(error)
call h5dcreate_f(file_id, 'yset', H5T_native_double, dataspace_id, dataset_id, error)
call check(error)
call h5dwrite_f(dataset_id, h5t_native_double,pmy,dimsp, error) ; call check(error)
call h5dclose_f(dataset_id, error)
call h5sclose_f(dataspace_id, error)

call h5fclose_f(file_id,error); call check(error)
call h5close_f(error); call check(error)

call system_clock(count=end_count)
if (rate > 0) then
  elapsed_time_seconds = real(end_count - start_count) / real(rate)
  print '("Elapsed wall time = ", f18.10, " seconds.")', elapsed_time_seconds
else
  print *, "System clock not available or rate is zero."
end if

end program

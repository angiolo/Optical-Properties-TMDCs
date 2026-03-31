program angiolo
use params
use tools
use utils
use hermite_polynomial
use hdf5
implicit none
integer,parameter :: npt=4393 !n_intervals*(n_intervals+1)/2 ! Number of points in iFBZ
integer(HID_T) :: file_id, dataset_id
integer(HSIZE_T),dimension(2) :: dims  = [npt,2*dim]
integer(HSIZE_T),dimension(2) :: dimsp = [npt,2*dim*(2*dim+1)]
real(8) :: En(npt,2*dim), Pmx(npt,2*dim*(2*dim+1)),&
                          Pmy(npt,2*dim*(2*dim+1)),&
                          Pmz(npt,2*dim*(2*dim+1))
integer :: lx,ly,l, error
complex(8) Mel(npt,2*dim,2*dim,3)
integer ihw,Nhw,vb,cb, Ni,id
integer ii,jj,kk ! Cartesian indices
real(8) hw,hwmin,hwmax, width,dk,ImChiA,ImChiB,ImChil
character(len=60) ist,jst,kst,wst,nintvs, h5_file,out_file
logical fullBZ

! Files:
h5_file  = 'table100_1p0SOC.h5'
out_file =  'data100_SOC'


!! Read hdf5 files with energy bands and matrix elements:
CALL h5open_f(error); call check(error)
call h5fopen_f( h5_file , H5F_ACC_RDONLY_F, file_id, error); call check(error)

call H5dopen_f(file_id, 'eset',dataset_id, error); call check(error)
call H5dread_f(dataset_id, H5T_NATIVE_double, En, dims, error); call check(error)
call H5dclose_f(dataset_id, error)

call h5dopen_f(file_id, 'xset',dataset_id, error); call check(error)
call h5dread_f(dataset_id, H5T_NATIVE_double, Pmx, dimsp, error); call check(error)
call h5dclose_f(dataset_id, error); call check(error)

call h5dopen_f(file_id, 'yset',dataset_id, error); call check(error)
call h5dread_f(dataset_id, H5T_NATIVE_double, Pmy, dimsp, error); call check(error)
call h5dclose_f(dataset_id, error); call check(error)

call h5fclose_f(file_id, error)
call h5close_f(error)
!! Finish reading hdf5 files: En and Pme


do l=1,npt
  id=1
  do ly=1,2*dim
  do lx=1,ly
    Mel(l,lx,ly,1) = Pmx(l,1+2*(id-1)) + ci*Pmx(l,2*id)
    Mel(l,lx,ly,2) = Pmy(l,1+2*(id-1)) + ci*Pmy(l,2*id)
    Mel(l,lx,ly,3) = Pmz(l,1+2*(id-1)) + ci*Pmz(l,2*id)
    id=id+1
  end do!lx
  end do!ly

  ! This part is filled using symmetry:
  do ly=1,2*dim
  do lx=ly+1,2*dim
    Mel(l,lx,ly,1) = -conjg(Mel(l,ly,lx,1))
    Mel(l,lx,ly,2) = -conjg(Mel(l,ly,lx,2))
    Mel(l,lx,ly,3) = -conjg(Mel(l,ly,lx,3))
  end do!lx
  end do!ly
  
end do!l


dk= norm2(b1)*norm2(b2)*sin(2d0*pi/3d0)/npt
dk=dk/12d0

width=0.10d0
write(wst,'(f18.4)') width
Ni=3
ii=1; jj=1; kk=2 ! Tensor components
write(ist,'(i3)') ii; ist=adjustl(ist)
write(jst,'(i3)') jj; jst=adjustl(jst)
write(kst,'(i3)') kk; kst=adjustl(kst)
write(nintvs,'(i3)') n_intervals; nintvs=adjustl(nintvs)

open(7,file=out_file)
hwmin=hwminimum 
hwmax=hwmaximum 
Nhw=numberhw

do ihw=1,Nhw
hw=hwmin+(ihw-1d0)*(hwmax-hwmin)/(Nhw-1d0)! Energy
ImChil=0d0
ImChiA=0d0
ImChiB=0d0

do l=1,npt
  do vb=1,2 ! Two valence bands
    do cb=3,2*dim ! Conduction bands
          
          ImChil=ImChil+6d0*(( Fl(vb,cb,l,1,1) +&
                               Fl(vb,cb,l,2,2)  &
                            ))*deltah((en(l,cb)-en(l,vb)-hw)/width,Ni)
      
          ImChiA=ImChiA+((    3d0*F2w(vb,cb,l,1,1,2)+ &
                            1.5d0*F2w(vb,cb,l,2,1,1)- &
                            1.5d0*F2w(vb,cb,l,2,2,2)  &
                        ))*deltah((en(l,cb)-en(l,vb)-2d0*hw)/width,Ni)/(en(l,cb)-en(l,vb))**3

          ImChiB=ImChiB+((    3d0*F1w(vb,cb,l,1,1,2)+ &
                            1.5d0*F1w(vb,cb,l,2,1,1)- &
                            1.5d0*F1w(vb,cb,l,2,2,2)  &
                        ))*deltah((en(l,cb)-en(l,vb)-1d0*hw)/width,Ni)/(en(l,cb)-en(l,vb))**3

    end do!cb
  end do!vb
end do!l

ImChil=ImChil*dk/(2d0*pi)**2
ImChil=ImChil*Lambda/Bohrs**2
ImChil=ImChil/(a3*width)

ImChiA=ImChiA*dk/(2d0*pi)**2
ImChiA=ImChiA*2d0*Lambda2w/Bohrs**3  ! x2 because of TR
ImChiA=ImChiA/(a3*width)

ImChiB=ImChiB*dk/(2d0*pi)**2
ImChiB=ImChiB*2d0*Lambda2w/Bohrs**3  ! x2 because of TR
ImChiB=ImChiB/(a3*width)

write(7,'(10(e18.10))') hw,ImChil, ImChiA, ImChiB, ImChiA+ImChiB
end do! ihw
close(7)


write(*,'(e18.10)') Lambda2w
print *, 'Data read from: ', h5_file
print *, 'Data written into: ', out_file

contains

function F1w(vb,cb,ind,ii,jj,kk)
integer,intent(in) :: vb,cb,ind,ii,jj,kk
                      ! valence band, conduction band, k-point index, Cartesian tensor indices
real(8) F1w,ei(2*dim)
integer n
complex(8) mii(2*dim,2*dim),mjj(2*dim,2*dim),mkk(2*dim,2*dim)

ei(:)    = En(ind,:)
mii(:,:) = Mel(ind,:,:,ii)
mjj(:,:) = Mel(ind,:,:,jj)
mkk(:,:) = Mel(ind,:,:,kk)

    F1w=0d0

    do n=1,2*dim
      if (n /= cb) then
      F1w=F1w+aimag(( ci*mii(n,cb)*&
            ( mjj(cb,vb)*mkk(vb,n)+mkk(cb,vb)*mjj(vb,n) )/2d0 &
            ))/( (ei(cb)-ei(n))-2*(ei(cb)-ei(vb)) )
      end if
    end do

    do n=1,2*dim
      if (n /= vb) then
      F1w=F1w-aimag(( ci*mii(vb,n)*&
            ( mjj(n,cb)*mkk(cb,vb)+mkk(n,cb)*mjj(cb,vb) )/2d0 &
            ))/( (ei(n)-ei(vb))-2*(ei(cb)-ei(vb)) )
      end if
    end do

F1w=pi*F1w
end function


function F2w(vb,cb,ind,ii,jj,kk)
integer,intent(in) :: vb,cb,ind,ii,jj,kk
                      ! valence band, conduction band, k-point index, Cartesian tensor indices
real(8) F2w,ei(2*dim)
integer vp,cp
complex(8) mii(2*dim,2*dim),mjj(2*dim,2*dim),mkk(2*dim,2*dim)
ei(:)    = En(ind,:)
mii(:,:) = Mel(ind,:,:,ii)
mjj(:,:) = Mel(ind,:,:,jj)
mkk(:,:) = Mel(ind,:,:,kk)

    F2w=0d0

    do vp=1,2
    F2w=F2w+aimag(( ci*mii(vb,cb)*&
            ( mjj(cb,vp)*mkk(vp,vb)+mkk(cb,vp)*mjj(vp,vb) )/2d0&
            ))/( 2*(ei(cb)-ei(vp))-(ei(cb)-ei(vb)) )
    end do

    do cp=3,2*dim
    F2w=F2w-aimag(( ci*mii(vb,cb)*&
            ( mjj(cb,cp)*mkk(cp,vb)+mkk(cb,cp)*mjj(cp,vb) )/2d0 &
            ))/( 2*(ei(cp)-ei(vb))-(ei(cb)-ei(vb)) )
    end do

F2w=16d0*pi*F2w
end function


function Fl(vb,cb,ind,ii,jj) ! For the linear susceptibility:
integer,intent(in) :: vb,cb,ind,ii,jj
                   ! valence band, conduction band, k-point index, Cartesian tensor indices
real(8) Fl,ei(2*dim)
complex(8) mii(2*dim,2*dim),mjj(2*dim,2*dim)
ei(:)    = En(ind,:)
mii(:,:) = Mel(ind,:,:,ii)
mjj(:,:) = Mel(ind,:,:,jj)

Fl=-pi*real( mii(vb,cb)*mjj(cb,vb) )/(ei(cb)-ei(vb))**2
end function


function delt(x,mu)
real(8),intent(in) :: x,mu
real(8) delt
delt=exp(-0.5d0*x**2/mu)/sqrt(2*pi*mu)
end function

function deltaH(u,N) ! Hermite approximation to the Dirac delta
integer,intent(in) ::N
real(8),intent(in) :: u
integer ni,i
real(8) deltah
real(8),allocatable :: x(:),y(:,:)
Ni=2*N ! Make N even
allocate(x(1),y(1,0:Ni)) ! Calculates H_n(x) from n=0 up to n=N.
  call h_polynomial_value(1,Ni, [u], y )
  deltah=0d0
  do i=0,Ni,2
    deltah=deltah+(-1d0)**(i/2)*y(1,i)*exp(-u**2)/(factr(i/2)*4**(i/2)*sqrt(acos(-1d0)))
  end do
end function

function factr(n)
integer,intent(in) :: n
integer factr,l
if (n==0) factr=1
if (n>=1) then
  factr=1
  do l=1,n
    factr=factr*l
  end do
end if
end function

END PROGRAM

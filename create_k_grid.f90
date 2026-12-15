! This program creates a grid over the full BZ
! (the parallelogram defined by b_1 and b_2 in params.f90)
! or its time-reversed portion (tIBZ).
! Angiolo Huaman, PhD

program main
use params
implicit none
integer :: n,n2,n3
integer jx,jy,nk, w,&! 'width of each row'
                  lims(8,2),nc,s
real(8) k(2),dk

!!! Grid over the full BZ:

n=n_intervals
dk= norm2(b1)*norm2(b2)*sin(2d0*pi/3d0)/n**2
open(10,file='BZgrid')
! The TRIBZ is defined by vectors u2iFBZ and u3iFBZ:
do jy=1,n
  do jx=1,n
    k=(jx-1d0)*b1/n+(jy-1d0)*b2/n
     write(10,*) k
  end do!jx
end do!jy

close(10)

!!! Grid over the time-reversed part of the BZ:

n2=n_intervals ! Along u2iFBZ
n3=floor(sqrt(3d0)*n2/2d0) ! Along u3iFBZ
open(11,file='trBZgrid')
! The TRIBZ is defined by vectors u2iFBZ and u3iFBZ:
nk=0 ! Number of points in the trIBZ
do jy=1,n2
  do jx=1,n3
    k=(jy-1d0)*u2iFBZ/n2+(jx-1d0)*u3iFBZ/n3
    if (reg(k) .eqv. .true.) then
      nk=nk+1
      write(11,*) k
    end if
  end do!jx
end do!jy

close(11)





write(*,*) 'b1=',b1
write(*,*) 'b2=',b2
write(*,*) 'Number of k-points:', nk
n=n_intervals
write(*,*) norm2(b1)*norm2(b2)*sin(2d0*pi/3d0)/n**2

write(*,*) 'u2iFBZ=',u2iFBZ
write(*,*) 'u3iFBZ=',u3iFBZ
n=int(n_intervals/sqrt(6d0))
write(*,*) 0.5d0*norm2(u2iFBZ)*norm2(u3iFBZ)*sin(pi/6d0)/n**2

!! ================================================
!! Distribution of the nk points among 8 cpu-cores:
nc=8 ! My macbook air allows 8 cores.
w=nk/8 ! Equal or smaller than the exact division.
if (mod(nk,nc)==0) then
  do jx=1,nc
    lims(jx,1)=1+(jx-1)*w ; lims(jx,2)=jx*w
  end do
else
  do jx=1,mod(nk,nc)
    lims(jx,1)=1+(jx-1)*(w+1)  ; lims(jx,2)= lims(jx,1)+w
  end do
  ! Store the last value: 
  s=lims(mod(nk,nc),2) ! To continue to the next loop
  do jx=mod(nk,nc)+1,nc
    lims(jx,1)=s+1 ; lims(jx,2)=lims(jx,1)+w-1 
    s=lims(jx,2)
  end do 
end if

! Check
do jx=1,nc
  print *, lims(jx,:)
end do


contains
function reg(k)
real(8),intent(in) :: k(2)
logical reg
if ( k(2)<=u2iFBZ(2)+(k(1)-u2iFBZ(1))*(u3iFBZ(2)-u2iFBZ(2))/(u3iFBZ(1)-u2iFBZ(1)) ) then
  reg=.true.
else
  reg=.false.
end if
end function
end program

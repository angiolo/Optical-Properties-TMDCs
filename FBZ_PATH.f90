! CREATES A PATH CONNECTING HIGH SYMMETRY POINTS
! THE IRREDUCIBLE FIRST BRILLOUIN ZONE.
! G-->M-->K (CHECK NOTES)
! Output format:
! kx , ky , length along the path
program angiolo
use params
implicit none
integer l,ni,n
real(8),dimension(2) :: k,Gp,Mp,Kp
real(8) s
Gp=0d0
Mp=(b1+b2)/2
Kp=(b1+2*b2)/3d0

ni=100 ! Number of points from G to M

open(5,file='kpath')
! From G to M:
n=ni
do l=1,n
  s=(l-1d0)/(n-1d0)
  k=s*Mp
  write(5,'(10(f18.10))') k,norm2(k)
end do
write(*,*) 'M',norm2(k)

! From M to K:
n=floor(ni/sq)
do l=2,n
  s=(l-1d0)/(n-1d0)
  k=Mp+s*(Kp-Mp)
  write(5,'(10(f18.10))') k, norm2(Mp)+norm2(k-Mp)
end do
write(*,*) 'K',norm2(Mp)+norm2(k-Mp)

! From K to G:
n=floor(2d0*ni/sq)
do l=2,n-1
  s=(l-1d0)/(n-1d0)
  k=Kp+s*(Gp-Kp)
  write(5,'(10(f18.10))') k, norm2(Mp)+norm2(Kp-Mp)+norm2(k-Kp)
end do

close(5)
end program

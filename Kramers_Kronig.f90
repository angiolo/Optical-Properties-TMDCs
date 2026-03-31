program angiolo
implicit none
real(8) v(800,5),hw,ReChi,h
integer l,j,nhw
character(len=60) :: file

file='data100_zeroSOC'

open(5,file=file,action='read',status='old')
nhw=800
do l=1,nhw ! Should be the same number of lines in file
  read(5,*) v(l,:)
end do
close(5)

h=v(2,1)-v(1,1)
print *,'Energy step=',h

! Integrate ImChi(hw')/(hw-hw')
do l=1,nhw
  hw=v(l,1)   !hwmin+(l-1d0)*(hwmax-hwmin)/(nhw-1d0)
  ReChi=0d0
  do j=1,nhw-1
    if (abs(j-l)>1) ReChi=ReChi+(h/2)*( v(j+1,2)/(v(j+1,1)-hw) + v(j,2)/(v(j,1)-hw) )
  end do
  write(*,*) hw,ReChi/acos(-1d0)
end do

end program

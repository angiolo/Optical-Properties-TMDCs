module matrix_element
use params
use utils
implicit none

contains

! Calculates the matrix element of the derivative operator 
! for Bloch eigenstates v and c up to third nearest neighbors:
! [ in Bohr^{-1} ]
function pijTNN(v,c,k,vecs)
integer,intent(in) :: v,c
real(8),intent(in) :: k(2)
complex(8),intent(in) :: vecs(2*dim,2*dim)
complex(8) aux(3),pijTNN(3) !it stores the three components
real(8) R(2)
integer i,j,j1,j2

if (in(v,1,2*dim) .eqv. .false.  .or. in(c,1,2*dim) .eqv. .false. ) call exit(0)

pijTNN=(0d0,0d0)
do i=1,2*dim
  do j=1,2*dim
    aux=(0d0,0d0)
    do j1=-12,12
      do j2=-12,12
        R=j1*a1+j2*a2 ! Lattice vectors
        aux(1)=aux(1)+exp(-ci*dot_product(k,R))*twocintgTNN(orb(i),orb(j),1,R)
        aux(2)=aux(2)+exp(-ci*dot_product(k,R))*twocintgTNN(orb(i),orb(j),2,R)
        aux(3)=aux(3)+exp(-ci*dot_product(k,R))*twocintgTNN(orb(i),orb(j),3,R)
      end do!j2
    end do!j1 
    pijTNN=pijTNN+conjg(vecs(i,v))*vecs(j,c)*aux
  end do!j
end do!i
end function


!! Two-center momentum integrals up to third nearest neighbors:
function twocintgTNN(i,j,der,R)
integer,intent(in) :: i,j,der
real(8),intent(in) :: R(2)
real(8) twocintgTNN, DD(3,3,3),DD2(3,3,3),DD3(3,3,3)
real(8) x11,x13,x22,x33,y12,y23
real(8) xx11,xx13,xx22,xx33,yy12,yy23
real(8) xxx11,xxx13,xxx22,xxx33,yyy12,yyy23
real(8) atheta,aphi,M(3,3),dt(3,3)
integer j1,j2,j3
x11  =-0.0207114890d0 ! all of them in Bohr^{-1}
x13  = 0.0237762540d0
x22  = 0.0447415341d0
x33  =-0.0481659423d0
y12  =-0.0108995855d0
y23  = 0.0328471606d0

xx11 =-0.0000646375d0
xx13 = 0.0001093677d0
xx22 = 0.0000353993d0
xx33 =-0.0001909245d0
yy12 =-0.0000097876d0
yy23 = 0.0000199407d0

xxx11=-0.0000016847d0
xxx13= 0.0000028829d0
xxx22= 0.0000006578d0
xxx33=-0.0000050136d0
yyy12=-0.0000001841d0
yyy23= 0.0000003592d0

atheta=pi/2 ! Only in-plane rotations.
aphi=atan2(R(2),R(1))

M(1,:)=[ cos(aphi)*sin(atheta) , -sin(aphi) , -cos(aphi)*cos(atheta) ]
M(2,:)=[ sin(aphi)*sin(atheta) ,  cos(aphi) , -sin(aphi)*cos(atheta) ]
M(3,:)=[ cos(atheta)           ,  0d0       ,  sin(atheta)           ]

!======================
DD(1,:,1)=[x11,0d0,x13]
DD(2,:,1)=[0d0,x22,0d0]
DD(3,:,1)=[x13,0d0,x33]

DD(1,:,2)=[0d0,y12,0d0]
DD(2,:,2)=[y12,0d0,y23]
DD(3,:,2)=[0d0,y23,0d0]

DD(:,:,3)=0d0

!======================
DD2(1,:,1)=[xx11,0d0,xx13]
DD2(2,:,1)=[0d0,xx22,0d0]
DD2(3,:,1)=[xx13,0d0,xx33]

DD2(1,:,2)=[0d0,yy12,0d0]
DD2(2,:,2)=[yy12,0d0,yy23]
DD2(3,:,2)=[0d0,yy23,0d0]

DD2(:,:,3)=0d0

!======================
DD3(1,:,1)=[xxx11,0d0,xxx13]
DD3(2,:,1)=[0d0,xxx22,0d0]
DD3(3,:,1)=[xxx13,0d0,xxx33]

DD3(1,:,2)=[0d0,yyy12,0d0]
DD3(2,:,2)=[yyy12,0d0,yyy23]
DD3(3,:,2)=[0d0,yyy23,0d0]

DD3(:,:,3)=0d0


dt=md(aphi)
if ( abs(norm2(R)-a)<1d-5 ) then !only nearest neighbors
  twocintgTNN=0d0
  do j1=1,dim
    do j2=1,dim
      do j3=1,3
      twocintgTNN=twocintgTNN+dt(i,j1)*M(der,j3)*dt(j,j2)*DD(j1,j2,j3)
      enddo
    enddo
  enddo
else if ( abs(norm2(R)-aSNN)<1d-5 ) then !only second nearest neighbors
  twocintgTNN=0d0
  do j1=1,dim
    do j2=1,dim
      do j3=1,3
      twocintgTNN=twocintgTNN+dt(i,j1)*M(der,j3)*dt(j,j2)*DD2(j1,j2,j3)
      enddo
    enddo
  enddo
else if ( abs(norm2(R)-aTNN)<1d-5 ) then !only third nearest neighbors
  twocintgTNN=0d0
  do j1=1,dim
    do j2=1,dim
      do j3=1,3
      twocintgTNN=twocintgTNN+dt(i,j1)*M(der,j3)*dt(j,j2)*DD3(j1,j2,j3)
      enddo
    enddo
  enddo
else
  twocintgTNN=0d0
end if
end function

! A simple function that gives the PAO
! when the band is given (it is important for SOC)
function orb(l)
integer,intent(in) :: l
integer orb
if (l==1 .or. l==4) orb=1
if (l==2 .or. l==5) orb=2
if (l==3 .or. l==6) orb=3
end function

end module

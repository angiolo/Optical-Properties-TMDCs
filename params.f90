module params
implicit none
! Useful combinations of physical constants:
! e0 = vacuum permittivity
! e  = elementary charge
! m  = electron mass
real(8),parameter :: e0e2=55.26349406d-4 ! eV^{-1}*Angs^{-1} = e0/e^2
real(8),parameter :: mc2=0.51099895069d6 ! eV = m*c^2
real(8),parameter :: hc=1.973269804d3    ! eV*Angs = hbar*c      

real(8),parameter :: pi=acos(-1d0),sq=sqrt(3d0)
real(8),parameter :: Bohrs=0.529177210544d0 ! Bohr radius in Angs.
real(8),parameter :: a=3.191d0/0.529177210544d0 ! in Bohr
real(8),parameter :: a3=6.162d0 !Angs, see J. Phys. Chem. C 2015, 119, 13268−13276

real(8),parameter :: Lambda=hc**4/(e0e2*mc2**2) 
                     ! Lambda defined in paper:e^2*hbar^4/(eps_0*m^2*a_3)

real(8),parameter :: Lambda2w=hc**6/(e0e2*mc2**3) 
                              ! eV^5*Angs^7/Volt [e^3*hbar^6/(eps0*m^3)]
complex(8),parameter :: ci=(0d0,1d0),czero=(0d0,0d0)
real(8),parameter,dimension(2) :: a1=a*[1d0,0d0], a2=a*[1d0/2,sq/2]
real(8),parameter,dimension(2) :: b1=4*pi*[sq/2,-1d0/2]/(a*sq), b2=[0d0,1d0]*4*pi/(a*sq)

integer,parameter :: dim=3,n_intervals_along_b1=23,&
                           n_intervals_along_b2=32,&
                           n_intervals=100

real(8),parameter ::  t0=-0.206d0,    t1=0.567d0,& ! Tight-binding parameters
                      t2=0.536d0,    t11=0.286d0,&
                      t12=0.384d0,   t22=-0.061d0,&
                      eps1=1.130d0, eps2=2.275d0,&
                      soc=0.228d0*0d0 ! SOC constant in eV.

real(8),parameter,dimension(2) :: u1iFBZ=(b1+b2)/2,  & ! Vertices of iFBZ
                                  u2iFBZ=(b1+2*b2)/3,&
                                  u3iFBZ=b2/2
real(8),parameter :: aSNN=sq*a, aTNN=2*a 
                     ! second nearest and third nearest neighbor distances.

real(8),parameter :: hwminimum=0.7d0,&
                     hwmaximum=4.5d0
integer,parameter :: numberhw=800
end module

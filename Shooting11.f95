program Shooting
implicit none
real::a,b,t,h,fj,gj,qj,TK,alpha,beta,fy,fyp,fypp,TOL,sb,at,bt,tetai,tetaj,alphat,betat,TKt,mt,tt
integer::n,m,j,i,o,r,z,nt
real,allocatable,dimension(:)::w1
real,allocatable,dimension(:)::w2
real,allocatable,dimension(:)::w3
real,allocatable,dimension(:)::u1
real,allocatable,dimension(:)::u2
real,allocatable,dimension(:)::u3
real,allocatable,dimension(:,:)::k
real,allocatable,dimension(:,:)::kp
real,allocatable,dimension(:)::teta1
real,allocatable,dimension(:)::teta2
real,allocatable,dimension(:)::v1
real,allocatable,dimension(:)::v2
real,allocatable,dimension(:,:)::kt
real,allocatable,dimension(:,:)::kpt
m=3
mt=2
r=500
alpha=1
beta=0.1 !====>landa
TOL=10E-6
print*,'Please enter number of divisions n'
print*,'n:'
read*,n
allocate(w1(n+1))
allocate(w2(n+1))
allocate(w3(n+1))
allocate(u1(n+1))
allocate(u2(n+1))
allocate(u3(n+1))
allocate(k(4,m))
allocate(kp(4,m))
allocate(teta1(n+1))
allocate(teta2(n+1))
allocate(v1(n+1))
allocate(v2(n+1))
allocate(kt(4,mt))
allocate(kpt(4,mt))
z=1
w1=0
w2=0
w3=0
u1=0
u2=0
u3=0
k=0
kp=0
a=0
b=10
bt=10
t=a
teta1=0
teta2=0
v1=0
v2=0
TK=(beta-alpha)/(b-a)
h=(b-a)/(n)
!===============================
do while (z<r)
w1(0)=0
w2(0)=alpha
w3(0)=TK
u1(0)=0
u2(0)=0
u3(0)=1
!===============================
do i=1,n+1
t=a+(i-1)*h
!===============================
k(1,1)=h*(fj(t,w1(i-1),w2(i-1),w3(i-1)))
k(1,2)=h*(gj(t,w1(i-1),w2(i-1),w3(i-1)))
k(1,3)=h*(qj(t,w1(i-1),w2(i-1),w3(i-1)))
!===============================
k(2,1)=h*(fj(t+h/2,w1(i-1)+0.5*k(1,1),w2(i-1)+0.5*k(1,2),w3(i-1)+0.5*k(1,3)))
k(2,2)=h*(gj(t+h/2,w1(i-1)+0.5*k(1,1),w2(i-1)+0.5*k(1,2),w3(i-1)+0.5*k(1,3)))
k(2,3)=h*(qj(t+h/2,w1(i-1)+0.5*k(1,1),w2(i-1)+0.5*k(1,2),w3(i-1)+0.5*k(1,3)))
!===============================
k(3,1)=h*(fj(t+h/2,w1(i-1)+0.5*k(2,1),w2(i-1)+0.5*k(2,2),w3(i-1)+0.5*k(2,3)))
k(3,2)=h*(gj(t+h/2,w1(i-1)+0.5*k(2,1),w2(i-1)+0.5*k(2,2),w3(i-1)+0.5*k(2,3)))
k(3,3)=h*(qj(t+h/2,w1(i-1)+0.5*k(2,1),w2(i-1)+0.5*k(2,2),w3(i-1)+0.5*k(2,3)))
!===============================
k(4,1)=h*(fj(t+h,w1(i-1)+k(3,1),w2(i-1)+k(3,2),w3(i-1)+k(3,3)))
k(4,2)=h*(gj(t+h,w1(i-1)+k(3,1),w2(i-1)+k(3,2),w3(i-1)+k(3,3)))
k(4,3)=h*(qj(t+h,w1(i-1)+k(3,1),w2(i-1)+k(3,2),w3(i-1)+k(3,3)))
!===============================
w1(i)=w1(i-1)+((k(1,1))+(2*k(2,1))+(2*k(3,1))+(k(4,1)))/6
w2(i)=w2(i-1)+((k(1,2))+(2*k(2,2))+(2*k(3,2))+(k(4,2)))/6
w3(i)=w3(i-1)+((k(1,3))+(2*k(2,3))+(2*k(3,3))+(k(4,3)))/6
!===============================
kp(1,1)=h*u2(i-1)
kp(1,2)=h*u3(i-1)
kp(1,3)=h*((fy(t,w1(i-1),w2(i-1),w3(i-1))*u1(i-1))+(fyp(t,w1(i-1),w2(i-1),w3(i-1))*u2(i-1))+&
(fypp(t,w1(i-1),w2(i-1),w3(i-1))*u3(i-1)))
!===============================
kp(2,1)=h*(u2(i-1)+0.5*kp(1,2))
kp(2,2)=h*(u3(i-1)+0.5*kp(1,3))
kp(2,3)=h*((fy(t+0.5*h,w1(i-1),w2(i-1),w3(i-1))*(u1(i-1)+0.5*kp(1,1))+fyp(t+0.5*h,w1(i-1),w2(i-1),w3(i-1))*(u2(i-1)+0.5*kp(1,2))+& 
fypp(t+0.5*h,w1(i-1),w2(i-1),w3(i-1))*(u3(i-1)+0.5*kp(1,3))))
!===============================
kp(3,1)=h*(u2(i-1)+0.5*kp(2,2))
kp(3,2)=h*(u3(i-1)+0.5*kp(2,3))
kp(3,3)=h*((fy(t+0.5*h,w1(i-1),w2(i-1),w3(i-1))*(u1(i-1)+0.5*kp(2,1))+fyp(t+0.5*h,w1(i-1),w2(i-1),w3(i-1))*(u2(i-1)+0.5*kp(2,2))+& 
fypp(t+0.5*h,w1(i-1),w2(i-1),w3(i-1))*(u3(i-1)+0.5*kp(2,3))))
!===============================
kp(4,1)=h*(u2(i-1)+kp(3,2))
kp(4,2)=h*(u3(i-1)+kp(3,3))
kp(4,3)=h*((fy(t+h,w1(i-1),w2(i-1),w3(i-1))*(u1(i-1)+kp(3,1))+fyp(t+h,w1(i-1),w2(i-1),w3(i-1))*(u2(i-1)+kp(3,2))+&
fypp(t,w1(i-1),w2(i-1),w3(i-1))*(u3(i-1)+kp(3,3))))
!===============================
u1(i)=u1(i-1)+((kp(1,1))+(2*kp(2,1))+(2*kp(3,1))+(kp(4,1)))/6
u2(i)=u2(i-1)+((kp(1,2))+(2*kp(2,2))+(2*kp(3,2))+(kp(4,2)))/6
u3(i)=u3(i-1)+((kp(1,3))+(2*kp(2,3))+(2*kp(3,3))+(kp(4,3)))/6
end do
if (abs(w2(n+1)-beta)<TOL) then
do i=1,10
t=a+(i-1)*h
print*, t,w1(i-1),w2(i-1),w3(i-1)
end do
go to 10
end if
TK=TK-((w2(n+1)-beta)/u2(n+1))
z=z+1
end do 
!===============================
10 tt=at
z=0
TKt=(betat-alphat)/(bt-at)
do while (z<r)
teta1(0)=1
teta2(0)=Tkt
v1(0)=0
v2(0)=1
!===============================
do i=1,n+1
tt=at+(i-1)*h
!===============================
kt(1,1)=h*(tetai(t,teta1(i-1),teta2(i-1)))
kt(1,2)=h*(tetaj(t,teta1(i-1),teta2(i-1)*w1(i-1)))
!===============================
kt(2,1)=h*(tetai(t+h/2,teta1(i-1)+0.5*kt(1,1),(teta2(i-1)+0.5*kt(1,2))))
kt(2,2)=h*(tetaj(t+h/2,teta1(i-1)+0.5*kt(1,1),(teta2(i-1)*w1(i-1)+0.5*kt(1,2))))
!===============================
kt(3,1)=h*(tetai(t+h/2,teta1(i-1)+0.5*kt(2,1),(teta2(i-1)+0.5*kt(2,2))))
kt(3,2)=h*(tetaj(t+h/2,teta1(i-1)+0.5*kt(2,1),(teta2(i-1)*w1(i-1)+0.5*kt(2,2))))
!===============================
kt(4,1)=h*(tetai(t+h/2,teta1(i-1)+0.5*kt(3,1),(teta2(i-1)+0.5*kt(3,2))))
kt(4,2)=h*(tetaj(t+h/2,teta1(i-1)+0.5*kt(3,1),(teta2(i-1)*w1(i-1)+0.5*kt(3,2))))
!===============================
teta1(i)=teta1(i-1)+((kt(1,1))+(2*kt(2,1))+(2*kt(3,1))+(kt(4,1)))/6
teta2(i)=teta2(i-1)+((kt(1,2))+(2*kt(2,2))+(2*kt(3,2))+(kt(4,2)))/6
!===============================
kpt(1,1)=h*v2(i-1)
kpt(1,2)=h*(0.01*w1(i-1)*v2(i-1))
!===============================
kpt(2,1)=h*(v2(i-1)+0.5*kpt(1,2))
kpt(2,2)=h*(0.01*w1(i-1)*(v2(i-1)+0.5*kpt(1,2)))
!===============================
kpt(3,1)=h*(v2(i-1)+0.5*kpt(2,2))
kpt(3,2)=h*(0.01*w1(i-1)*(v2(i-1)+0.5*kpt(2,2)))
!===============================
!===============================
kpt(4,1)=h*(v2(i-1)+0.5*kpt(3,2))
kpt(4,2)=h*(0.01*w1(i-1)*(v2(i-1)+kpt(3,2)))
!===============================
v1(i)=v1(i-1)+((kpt(1,1))+(2*kpt(2,1))+(2*kpt(3,1))+(kpt(4,1)))/6
v2(i)=v2(i-1)+((kpt(1,2))+(2*kpt(2,2))+(2*kpt(3,2))+(kpt(4,2)))/6
end do
if (abs(teta1(n+1)-betat)<TOL) then
do i=1,10
tt=a+(i-1)*h
print*, tt,teta1(i-1),teta2(i-1)
end do
stop
end if
TKt=TKt-((teta1(n+1)-betat)/v1(n+1))
z=z+1
end do 

end program Shooting
!=======================================
function fj(t,y,yp,ypp)
real::t,y,yp,ypp
fj=yp
end function fj
!=======================================
function gj(t,y,yp,ypp)
real::t,y,yp,ypp
gj=ypp
end function gj
!======================================
function qj(t,y,yp,ypp)
real::t,y,yp,ypp
qj=(-y*ypp)+(yp**2)-0.01
end function qj
!======================================
function fy(t,y,yp,ypp)
real::t,y,yp,ypp
fy=-ypp
end function fy
!======================================
function fyp(t,y,yp,ypp)
real::t,y,yp,ypp
fyp=(2*yp)
end function fyp
!======================================
function fypp(t,y,yp,ypp)
real::t,y,yp,ypp
fypp=-y
end function fypp
!*******************************************************
!*******************************************************
function tetai(t,y,yp)
real::t,y,yp
tetai=yp
end function tetai
!===================================
function tetaj(t,y,yp)
real::t,y,yp
tetaj=0.01*yp
end function tetaj
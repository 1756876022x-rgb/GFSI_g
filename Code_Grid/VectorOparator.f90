

!矢量叉乘
subroutine CrossProduct(A,B,C)
    implicit none
    real*8, intent (in) :: A(3),B(3)    !定义变量
    real*8 C(3)
    integer i,iA,iB


    do i = 1,3  !三维矢量
        iA = i+1; if(iA > 3) iA = iA-3
        iB = i+2; if(iB > 3) iB = iB-3

        C(i) = C(i)+A(iA)*B(iB)-A(iB)*B(iA)
    enddo
end subroutine CrossProduct



!矢量叉乘
subroutine CrossProduct2(x1,y1,z1,x2,y2,z2,x3,y3,z3)
    implicit none
    real*8, intent (in) :: x1,y1,z1,x2,y2,z2    !定义变量
    real*8 x3,y3,z3


    x3 = y1*z2-z1*y2    !直接计算
    y3 = x2*z1-x1*z2
    z3 = x1*y2-x2*y1
end subroutine CrossProduct2



!计算面积
function area(x1,y1,z1,x2,y2,z2,x3,y3,z3)
    implicit none
    real*8 area    !定义变量
    real*8, intent (in) :: x1,y1,z1,x2,y2,z2,x3,y3,z3
    real*8 a1,b1,c1,a2,b2,c2,a3,b3,c3

    a1 = x2-x1; a2 = y2-y1; a3 = z2-z1   !计算矢量
    b1 = x3-x1; b2 = y3-y1; b3 = z3-z1
    c1 = a2*b3-b2*a3; c2 = b1*a3-a1*b3; c3 = a1*b2-b1*a2
    area = dsqrt(c1*c1+c2*c2+c3*c3)
    area = area/2.
end function area

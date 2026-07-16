

!计算网格格心vctr
subroutine CalCellCenter(m,vctr)
    use MODULE_GRID
    implicit none
    integer, intent (in) :: m   !定义变量
    integer j,jd,nf,n1,n2
    real*8 vctr(2:4),vctr1(2:4),vctr2(2:4)
    real*8 ss,s1,s2


        s1 = 0.; vctr(:) = 0.   !赋初值
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)

            !计算面心坐标vctr1
            s2 = 0.; vctr1(:) = 0.
            do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
                n1 = MSYJD(jd)
                n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

                ss = .slqm. (ZB_JD(:,n1)-ZB_JD(:,n2))  !边长
                s2 = s2+ss
                vctr1(:) = vctr1(:)+ss*(ZB_JD(:,n1)+ZB_JD(:,n2))/2.
            enddo
            vctr1(:) = vctr1(:)/s2

            !计算面积矢量
            vctr2(:) = 0.
            do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
                n1 = MSYJD(jd)
                n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

                call CrossProduct(ZB_JD(:,n1)-vctr1(:),ZB_JD(:,n2)-vctr1(:),vctr2(:))   !矢量叉乘
            enddo
            vctr2(:) = vctr2(:)/2.; ss = .slqm. vctr2(:)
            s1 = s1+ss
            vctr(:) = vctr(:)+vctr1(:)*ss   !求和
        enddo
        vctr(:) = vctr(:)/s1
end subroutine CalCellCenter



!未转换为面格式
function Volm3(m)
    use MODULE_GRID
    implicit none
    real*8 Volm3   !定义变量
    real*8, external :: Volm32
    real*8 s1,s2,ss,vctr(2:4)
    integer, intent (in) :: m
    integer i,j,n1,n2


    !计算体心坐标VECTOR1
    s1 = 0.; VECTOR1(:) = 0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        call FaceNode(m,j)

        !计算面心坐标VECTOR2
        s2 = 0.; VECTOR2(:) = 0.
        do i = 1,MJDZS
            n1 = MJD(i)
            n2 = MJD(1); if(i < MJDZS) n2 = MJD(i+1)

            ss = .slqm. (ZB_JD(:,n1)-ZB_JD(:,n2))  !边长
            s2 = s2+ss
            VECTOR2(:) = VECTOR2(:)+ss*(ZB_JD(:,n1)+ZB_JD(:,n2))/2.
        enddo
        VECTOR2(:) = VECTOR2(:)/s2

        !计算面积矢量
        vctr(:) = 0.
        do i = 1,MJDZS
            n1 = MJD(i)
            n2 = MJD(1); if(i < MJDZS) n2 = MJD(i+1)

            call CrossProduct(ZB_JD(:,n1)-VECTOR2(:),ZB_JD(:,n2)-VECTOR2(:),vctr(:))   !矢量叉乘
        enddo
        vctr(:) = vctr(:)/2.; ss = .slqm. vctr(:)
        s1 = s1+ss
        VECTOR1(:) = VECTOR1(:)+VECTOR2(:)*ss   !求和
    enddo
    VECTOR1(:) = VECTOR1(:)/s1


    !计算体积Volm3
    Volm3 = 0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        call FaceNode(m,j)

        !计算面心坐标VECTOR2
        s2 = 0.; VECTOR2(:) = 0.
        do i = 1,MJDZS
            n1 = MJD(i)
            if(i < MJDZS) n2 = MJD(i+1); if(i == MJDZS) n2 = MJD(1)

            ss = .slqm. (ZB_JD(:,n1)-ZB_JD(:,n2))  !边长
            s2 = s2+ss
            VECTOR2(:) = VECTOR2(:)+ss*(ZB_JD(:,n1)+ZB_JD(:,n2))/2.
        enddo
        VECTOR2(:) = VECTOR2(:)/s2  !面心坐标

         do i = 1,MJDZS
            n1 = MJD(i)
            n2 = MJD(1); if(i < MJDZS) n2 = MJD(i+1)

            Volm3 = Volm3+Volm32(ZB_JD(2,n1),ZB_JD(3,n1),ZB_JD(4,n1),ZB_JD(2,n2),ZB_JD(3,n2),ZB_JD(4,n2),  &    !体积之和
                                                       VECTOR2(2),VECTOR2(3),VECTOR2(4),VECTOR1(2),VECTOR1(3),VECTOR1(4))
        enddo
    enddo
end function Volm3


!已转换为面格式
function Volm31(m)
    use MODULE_GRID
    implicit none
    real*8 Volm31   !定义变量
    real*8, external :: Volm32
    real*8 ss,s1,s2,fh,vctr(2:4)
    integer, intent (in) :: m
    integer j,jd,nf,n1,n2


    !计算体心坐标VECTOR1
    s1 = 0.; VECTOR1(:) = 0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j)

        !计算面心坐标VECTOR2
        s2 = 0.; VECTOR2(:) = 0.
        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
            n1 = MSYJD(jd)
            n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

            ss = .slqm. (ZB_JD(:,n1)-ZB_JD(:,n2))  !边长
            s2 = s2+ss
            VECTOR2(:) = VECTOR2(:)+ss*(ZB_JD(:,n1)+ZB_JD(:,n2))/2.
        enddo
        VECTOR2(:) = VECTOR2(:)/s2

        !计算面积矢量
        vctr(:) = 0.
        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
            n1 = MSYJD(jd)
            n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

            call CrossProduct(ZB_JD(:,n1)-VECTOR2(:),ZB_JD(:,n2)-VECTOR2(:),vctr(:))   !矢量叉乘
        enddo
        vctr(:) = vctr(:)/2.; ss = .slqm. vctr(:)
        s1 = s1+ss
        VECTOR1(:) = VECTOR1(:)+VECTOR2(:)*ss   !求和
    enddo
    VECTOR1(:) = VECTOR1(:)/s1


    !计算体积Volm31
    Volm31 = 0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        nf = WGSYM(j)

        !计算面心坐标VECTOR2
        s2 = 0.; VECTOR2(:) = 0.
        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
            n1 = MSYJD(jd)
            n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

            ss = .slqm. (ZB_JD(:,n1)-ZB_JD(:,n2))  !边长
            s2 = s2+ss
            VECTOR2(:) = VECTOR2(:)+ss*(ZB_JD(:,n1)+ZB_JD(:,n2))/2.
        enddo
        VECTOR2(:) = VECTOR2(:)/s2

        !判断面方向
        !计算面积矢量
        vctr(:) = 0.
        n1 = MSYJD(MSYJDXH(nf-1)+1); n2 = MSYJD(MSYJDXH(nf-1)+2)
        call CrossProduct(ZB_JD(:,n1)-VECTOR2(:),ZB_JD(:,n2)-VECTOR2(:),vctr(:))
        vctr(:) = vctr(:)/2.

        fh = 1. !标记正负
        ss = vctr(2)*(VECTOR1(2)-VECTOR2(2))+vctr(3)*(VECTOR1(3)-VECTOR2(3))+vctr(4)*(VECTOR1(4)-VECTOR2(4))
        if(ss <= 0.) fh = -1.

        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf) !循环面节点
            n1 = MSYJD(jd)
            n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

            s2 = Volm32(ZB_JD(2,n1),ZB_JD(3,n1),ZB_JD(4,n1),ZB_JD(2,n2),ZB_JD(3,n2),ZB_JD(4,n2),  &     !计算体积
                                      VECTOR2(2),VECTOR2(3),VECTOR2(4),VECTOR1(2),VECTOR1(3),VECTOR1(4))

            Volm31 = Volm31+fh*s2
        enddo
    enddo
end function Volm31


!计算体积
function Volm32(x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4)
    implicit none
    real*8 Volm32   !定义变量
    real*8, intent (in) :: x1,y1,z1,x2,y2,z2,x3,y3,z3,x4,y4,z4
    real*8 a1,b1,c1,a2,b2,c2,a3,b3,c3

    a1 = y4-y1; a2 = y4-y2; a3 = y4-y3  !矢量
    b1 = z4-z1; b2 = z4-z2; b3 = z4-z3
    c1 = x4-x1; c2 = x4-x2; c3 = x4-x3
    Volm32 = c1*(a2*b3-a3*b2)+c2*(a3*b1-a1*b3)+c3*(a1*b2-a2*b1)  !矢量叉乘
    Volm32 = Volm32/6.
end function Volm32


!计算体积
function Volm33(n1,n2,n3,n4)
    use MODULE_GRID

    implicit none
    real*8 Volm33  !定义变量
    real*8 a1,b1,c1,a2,b2,c2,a3,b3,c3
    integer, intent (in) :: n1,n2,n3,n4

    a1 = ZB_JD(3,n4)-ZB_JD(3,n1)  !矢量
    b1 = ZB_JD(4,n4)-ZB_JD(4,n1)
    a2 = ZB_JD(3,n4)-ZB_JD(3,n2)
    b2 = ZB_JD(4,n4)-ZB_JD(4,n2)
    a3 = ZB_JD(3,n4)-ZB_JD(3,n3)  !矢量
    b3 = ZB_JD(4,n4)-ZB_JD(4,n3)
    c1 = ZB_JD(2,n4)-ZB_JD(2,n1)
    c2 = ZB_JD(2,n4)-ZB_JD(2,n2)
    c3 = ZB_JD(2,n4)-ZB_JD(2,n3)
    Volm33 = c1*(a2*b3-a3*b2)+c2*(a3*b1-a1*b3)+c3*(a1*b2-a2*b1)  !矢量叉乘
    Volm33 = Volm33/6.
end function Volm33


!计算体积
function Volm2(n1,n2,n3)
    use MODULE_GRID
    implicit none
    integer, intent (in) :: n1,n2,n3  !定义变量
    real*8 Volm2


    Volm2 = ZB_JD(2,n2)*ZB_JD(3,n3)-ZB_JD(3,n2)*ZB_JD(2,n3) &  !矢量叉乘
                   -ZB_JD(2,n1)*ZB_JD(3,n3)+ZB_JD(2,n3)*ZB_JD(3,n1) &
                  +ZB_JD(2,n1)*ZB_JD(3,n2)-ZB_JD(3,n1)*ZB_JD(2,n2)
    Volm2 = Volm2/2.
end function Volm2

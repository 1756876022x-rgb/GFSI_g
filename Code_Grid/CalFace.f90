

!计算面心坐标vctrMX
subroutine CalFaceCenter(nf,vctrMX)
    use MODULE_GRID
    implicit none
    integer, intent (in) :: nf  !定义变量
    integer n1,n2,jd,kj
    real*8 ss,s2,vctrMX(2:4)


    s2 = 0.; vctrMX(:) = 0. !赋初值
    do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
        n1 = MSYJD(jd)
        n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

        ss = .slqm. (ZB_JD(:,n1)-ZB_JD(:,n2))        !边长
        s2 = s2+ss
        do kj = 2,4
            vctrMX(kj) = vctrMX(kj)+ss*(ZB_JD(kj,n1)+ZB_JD(kj,n2))/2.   !求和
        enddo
    enddo
    vctrMX(:) = vctrMX(:)/s2
end subroutine CalFaceCenter



!计算外法向矢量vctrFX
subroutine CalFaceNormal(nf,vctrFX)
    use MODULE_GRID
    implicit none
    integer, intent (in) :: nf  !定义变量
    real*8 vctrFX(2:4),vctrMX(2:4)
    integer jd,n1,n2,iA,iB


    !计算面心坐标vctrMX
    call CalFaceCenter(nf,vctrMX)

    !计算面积矢量vctrFX
    vctrFX(:) = 0.
    do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
	    n1 = MSYJD(jd)
        n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

        call CrossProduct(ZB_JD(:,n1)-vctrMX(:),ZB_JD(:,n2)-vctrMX(:),vctrFX(:))    !矢量叉乘
    enddo
    vctrFX(:) = vctrFX(:)/2.
end subroutine CalFaceNormal


!计算面心坐标vctrMX
subroutine CalFaceCenter_BJ(mb,vctrMX)
    use MODULE_GRID
    implicit none
    integer, intent (in) :: mb  !定义变量
    integer n1,n2,jd,kj
    real*8 ss,s2,vctrMX(2:4)


    s2 = 0.; vctrMX(:) = 0. !面心坐标vctrMX
    do jd = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
	    n1 = WGSYJD_BJ(jd)
        n2 = WGSYJD_BJ(WGSYJDXH_BJ(mb-1)+1); if(jd < WGSYJDXH_BJ(mb)) n2 = WGSYJD_BJ(jd+1)

        ss = .slqm. (ZBJD_BJ(:,n1)-ZBJD_BJ(:,n2))        !边长
        s2 = s2+ss
        do kj = 2,4
            vctrMX(kj) = vctrMX(kj)+ss*(ZBJD_BJ(kj,n1)+ZBJD_BJ(kj,n2))/2.   !求和
        enddo
    enddo
    vctrMX(:) = vctrMX(:)/s2
end subroutine CalFaceCenter_BJ


!计算外法向矢量vctrFX
subroutine CalFaceNormal_BJ(mb,vctrFX)
    use MODULE_GRID
    implicit none
    integer, intent (in) :: mb  !定义变量
    real*8 s2,ss,vctrFX(2:4),vctrMX(2:4)
    integer jd,kj,n1,n2,iA,iB


    !计算面心坐标vctrMX
    call CalFaceCenter_BJ(mb,vctrMX)

    !计算面积矢量
    vctrFX(:) = 0.
    do jd = WGSYJDXH_BJ(mb-1)+1,WGSYJDXH_BJ(mb)
	    n1 = WGSYJD_BJ(jd)
        n2 = WGSYJD_BJ(WGSYJDXH_BJ(mb-1)+1); if(jd < WGSYJDXH_BJ(mb)) n2 = WGSYJD_BJ(jd+1)

        call CrossProduct(ZBJD_BJ(:,n1)-vctrMX(:),ZBJD_BJ(:,n2)-vctrMX(:),vctrFX(:))    !矢量叉乘
    enddo
    vctrFX(:) = vctrFX(:)/2.
end subroutine CalFaceNormal_BJ

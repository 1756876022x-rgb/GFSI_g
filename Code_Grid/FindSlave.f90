

!查找网格m的贡献单元m2
subroutine FindSlave(m,m2)
    use MODULE_GRID
    implicit none
    integer, intent (in) :: m     !定义变量
    integer, external :: LinesegTriangleIntersection
    integer m2,j,jd,nf,iA,iB,iC,nn
    real*8 gx_m(2:4),gx_m2(2:4)


    !网格m的格心坐标
    call CalCellCenter(m,gx_m(:))


    !蛇行查找贡献单元
    nn = 0
    do
        nn = nn+1
        if(nn > WGZS(WGTSZS)) then 
            m2 = -100
            return
        endif

        !查找m和m2的连线与网格m2的哪个面相交
        call CalCellCenter(m2,gx_m2(:))     !网格m2的格心坐标
        do j = WGSYMXH(m2-1)+1,WGSYMXH(m2)
            nf = WGSYM(j)
            iA = MSYJD(MSYJDXH(nf-1)+1)
            do jd = MSYJDXH(nf-1)+2,MSYJDXH(nf)-1 !面所有节点
                iB = MSYJD(jd); iC = MSYJD(jd+1)

                if(LinesegTriangleIntersection(ZB_JD(:,iA),ZB_JD(:,iB),ZB_JD(:,iC),gx_m(:),gx_m2(:),1.E-30) == 1) exit   !判断是否相交
            enddo
            if(jd <= MSYJDXH(nf)-1) exit
        enddo

        if(j > WGSYMXH(m2)) return    !没有面与线段相交,则搜索结束

        m2 = WGSYLJ(j)
        if((m2 < -100000) .and. (m2 > -110000)) then
            m2 = -100001    !标记
            return
        endif
        if((m2 < -100) .and. (m2 > -100000)) then  !未找到物面
            write(*,*) 'Not wall boundary, may be some problem.'
            pause
        endif

        if(m2 < 0) m2 = ZXJLDYWG(m) !如果是物面
    enddo
end subroutine FindSlave


!查找某点的贡献单元m2
subroutine FindSlave2(vctr,m2)
    use MODULE_GRID
    implicit none
    real*8, intent (in) :: vctr(2:4)     !定义变量
    integer, external :: LinesegTriangleIntersection
    integer m2,m2_wm,j,jd,nf,iA,iB,iC,nn
    real*8 gx_m2(2:4)



    m2_wm = m2

    !蛇行查找贡献单元
    nn = 0
    do
        nn = nn+1
        if(nn > WGZS(WGTSZS)) then    !查找完成
            m2 = -100
            return
        endif

        !查找m和m2的连线与网格m2的哪个面相交
        call CalCellCenter(m2,gx_m2(:)) !网格m2的格心坐标
        do j = WGSYMXH(m2-1)+1,WGSYMXH(m2)
            nf = WGSYM(j)
            iA = MSYJD(MSYJDXH(nf-1)+1)
            do jd = MSYJDXH(nf-1)+2,MSYJDXH(nf)-1 !面所有节点
                iB = MSYJD(jd); iC = MSYJD(jd+1)

                if(LinesegTriangleIntersection(ZB_JD(:,iA),ZB_JD(:,iB),ZB_JD(:,iC),vctr(:),gx_m2(:),1.E-30) == 1) exit   !判断是否相交
            enddo
            if(jd <= MSYJDXH(nf)-1) exit
        enddo

        if(j > WGSYMXH(m2)) return    !没有面与线段相交,则搜索结束

        m2 = WGSYLJ(j)    !赋值
        if(m2 > 0) cycle

        if(m2 > -100) m2 = -1
        if(m2 < -100) m2 = -2
        return
    enddo
end subroutine FindSlave2




!判断一条线段是否与一个三角形相交,输入三角形的三个节点iA、iB、iC和线段的端点iP、iQ,以及误差eps
!返回值0表示不相交,1表示交与内部
function LinesegTriangleIntersection(vctrA,vctrB,vctrC,vctrP,vctrQ,eps)
    use MODULE_GRID
    implicit none
    real, intent (in) :: eps   !定义变量
    real*8, intent (in) :: vctrA(2:4),vctrB(2:4),vctrC(2:4),vctrP(2:4),vctrQ(2:4)
    real*8 vctrn(2:4),vctrM(2:4),vctr(2:4),eps1,eps2,eps3,ttem
    integer LinesegTriangleIntersection


    vctrn(:) = 0.   !赋值
    call CrossProduct(vctrA(:)-vctrC(:),vctrB(:)-vctrC(:),vctrn(:))    !法向矢量n

    eps1 = (vctrP(:)-vctrA(:)) .sldj. vctrn(:)
    eps2 = (vctrQ(:)-vctrA(:)) .sldj. vctrn(:)

    LinesegTriangleIntersection = 0   !赋初值
    if(eps1*eps2 > 0.) return

    ttem = dabs(eps1)/(dabs(eps1)+dabs(eps2))
    vctrM(:) = (1.-ttem)*vctrP(:)+ttem*vctrQ(:)

    vctr(:) = 0.   !赋初值
    call CrossProduct(vctrB(:)-vctrA(:),vctrM(:)-vctrA(:),vctr(:))    !vctr=AB X(叉乘) AM
    if((vctr(:) .sldj. vctrn(:)) <= eps) return

    vctr(:) = 0.   !赋初值
    call CrossProduct(vctrC(:)-vctrB(:),vctrM(:)-vctrB(:),vctr(:))    !vctr=BC X BM
    if((vctr(:) .sldj. vctrn(:)) <= eps) return

    vctr(:) = 0.   !赋初值
    call CrossProduct(vctrA(:)-vctrC(:),vctrM(:)-vctrC(:),vctr(:))    !vctr=CA X CM
    if((vctr(:) .sldj. vctrn(:)) <= eps) return

    LinesegTriangleIntersection = 1
end function LinesegTriangleIntersection



    !计算任意网格的几何参数
    !面心坐标：(ZB_MX(2-4,nf),nf=1,MZS)，面法向矢量：(FXSL_MX(2-4,nf),nf=1,MZS)，体网格格心坐标：(ZB_GX(2-4,m),m=1,WGZS)，网格体积：(WGTJ(m),m=1,WGZS)
    subroutine CalGridParameter1
    use MODULE_CFD
    implicit none
    real*8, external :: Area_SJX,Vol_SMT1   !定义变量
    real*8 Axx,Ayy,Azz,Axy,Axz,Ayz,Rx,Ry,Rz,adx,ady,adz,ss,s1,s2
    real*8 vctr(2:4),vctrMX(2:4),gxzb(2:4),Qgx(5)
    integer i,j,j2,m,n,kj,jd,jd2,nf,n1,n2,n3,n4,nn

    !计算法向矢量和体积,面法向总是由面连接网格的1指向2,面节点的顺序也与之对应满足右手法则
    !计算面外法向矢量FXSL_MX
    do nf = 1,MZS(WGTSZS)

        !计算面心坐标ZB_MX
        s2 = 0.; vctrMX(:) = 0.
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
        ZB_MX(:,nf) = vctrMX(:)

        !计算面积矢量
        vctr(:) = 0.
        do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
            n1 = MSYJD(jd)
            n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

            !矢量叉乘
            do kj = 2,4
                n3 = kj+1; if(n3 > 4) n3 = n3-3
                n4 = kj+2; if(n4 > 4) n4 = n4-3

                vctr(kj) = vctr(kj)+(ZB_JD(n3,n2)-vctrMX(n3))*(ZB_JD(n4,n1)-vctrMX(n4))   &         !求和
                -(ZB_JD(n3,n1)-vctrMX(n3))*(ZB_JD(n4,n2)-vctrMX(n4))
            enddo
        enddo

        FXSL_MX(:,nf) = vctr(:)/2.
    enddo

    !计算格心坐标ZB_GX
    do m = 1,WGZS(WGTSZS)
        s1 = 0.; vctr(:) = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)

            ss = .slqm. (FXSL_MX(:,nf)) !求模
            s1 = s1+ss
            do kj = 2,4
                vctr(kj) = vctr(kj)+ss*ZB_MX(kj,nf)
            enddo
        enddo
        ZB_GX(:,m) = vctr(:)/s1   !计算格心坐标ZB_GX
    enddo

    !纠正面方向,法向指向面连接的第二个网格
    do nf = 1,MZS(WGTSZS)
        m = MLJWG(1,nf); n = MLJWG(2,nf); if((m==0) .or. (n == 0)) cycle
        ss = (ZB_GX(:,m)-ZB_MX(:,nf)) .sldj. FXSL_MX(:,nf)
        if(ss <= 0.) cycle
        if(n > 0) then  !如果有邻居
            ss = (ZB_GX(:,n)-ZB_MX(:,nf)) .sldj. FXSL_MX(:,nf)
            if(ss >= 0.) cycle
        endif

        FXSL_MX(:,nf) = -FXSL_MX(:,nf)  !反向

        nn = (MSYJDXH(nf-1)+1+MSYJDXH(nf))/2
        do jd = MSYJDXH(nf-1)+1,nn
            jd2 = MSYJDXH(nf)-jd+MSYJDXH(nf-1)+1
            n = MSYJD(jd); MSYJD(jd) = MSYJD(jd2); MSYJD(jd2) = n   !交换
        enddo
    enddo

    !计算网格体积WGTJ
    do m = 1,WGZS(WGTSZS)
        WGTJ(m) = 0.; if(SFKY_WG(m) == 1) cycle
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)

            vctrMX(:) = ZB_MX(:,nf) !赋初值
            do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
                n1 = MSYJD(jd)
                n2 = MSYJD(MSYJDXH(nf-1)+1); if(jd < MSYJDXH(nf)) n2 = MSYJD(jd+1)

                s2 = Vol_SMT1(ZB_JD(2,n1),ZB_JD(3,n1),ZB_JD(4,n1),ZB_JD(2,n2),ZB_JD(3,n2),ZB_JD(4,n2),  &
                vctrMX(2),vctrMX(3),vctrMX(4),ZB_GX(2,m),ZB_GX(3,m),ZB_GX(4,m))   !四面体的体积
                if(m == MLJWG(2,nf)) s2 = -s2
                WGTJ(m) = WGTJ(m)+s2
            enddo
        enddo
    enddo

    !计算后处理时输出网格的数目
    SCWGZS = 0
    do nf = 1,MZS(WGTSZS)
        nn = 0
        do jd = MSYJDXH(nf-1)+2,MSYJDXH(nf)-1
            nn = nn+1
        enddo

        if(MLJWG(2,nf) > 0) nn = nn*2
        SCWGZS = SCWGZS+nn
    enddo
    end subroutine CalGridParameter1


    !将格心的流场值重构到节点
    !基于距离的节点重构方法
    subroutine RECONSTRNODPARA(mf)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: mf      !定义变量
    real*8 weit,weitSum,fxMax,gxzb(2:4),Qgx(5)
    integer i,j,m,n,kj,jd,nk,j2,nf,ks

    !$OMP PARALLEL NUM_THREADS(JCZS)
    !$OMP DO PRIVATE(m,nf,weit,weitSum,gxzb,Qgx)
    do i = JDZS(WGTSDQ-1)+1,JDZS(WGTSDQ)
        if(WGTSZS > 1) then    !嵌套网格边界处理
            do j = JDLJWGXH(i-1)+1,JDLJWGXH(i)
                m = JDLJWG(j); if(SFKY_WG(m) == 0) exit
            enddo
            if(j > JDLJWGXH(i)) cycle
        endif

        YSBL_JD(:,i) = 0.; weitSum = 0.     !赋初值
        do j = JDLJWGXH(i-1)+1,JDLJWGXH(i)
            m = JDLJWG(j)
            if((SFKY_WG(m) /= 0) .and. (SFKY_WG(m) <= 1)) cycle    !嵌套网格边界处理
            if(SFKY_WG(m) > 1) m = SFKY_WG(m)-1; if(SFKY_WG(m) /= 0) cycle  !如果网格不可用则用贡献单元代替

            weit = 1/(.slqm. (ZB_GX(:,m)-ZB_JD(:,i)))  !距离倒数

            weitSum = weitSum+weit
            do kj = 1,5
                YSBL_JD(kj,i) = YSBL_JD(kj,i)+YSBL(kj,m)*weit   !求和
            enddo
        enddo

        YSBL_JD(:,i) = YSBL_JD(:,i)/weitSum

        !if(YSBL_JD(1,i) > 1.E-20) then
        !    YSBL_JD(:,i) = YSBL_JD(:,i)/weitSum
        !else
        !    YSBL_JD(1,i) = 1.1E+20
        !endif
    enddo
    !$OMP END DO

    !对称面上的法向速度为0, 此处对称面定义为垂直于X轴或Y轴或Z轴的面
    !$OMP DO PRIVATE(n,nf,nk,fxMax)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j); n = WGSYLJ(j); if((n > -200) .or. (n <= -300)) cycle

            !查找对称面
            nk = 2; fxMax = dabs(FXSL_MX(2,nf))
            if(fxMax < dabs(FXSL_MX(3,nf))) then
                nk = 3; fxMax = dabs(FXSL_MX(3,nf))
            endif
            if(fxMax < dabs(FXSL_MX(4,nf))) then
                nk = 4; fxMax = dabs(FXSL_MX(4,nf))
            endif

            if(SSJBS > DCDDCS) then
                do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
                    YSBL_JD(nk,MSYJD(jd)) = VGRDNOD(nk,MSYJD(jd))
                enddo
            else
                do jd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
                    YSBL_JD(nk,MSYJD(jd)) = 0.
                enddo
            endif
        enddo
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !物面边界
    if((NXJSLX > 0) .and. (mf == 0)) then    !粘性计算且不是边界流场输出所用

        if(SSJBS > DCDDCS) then
            !$OMP PARALLEL DO NUM_THREADS(JCZS)
            do i = 1,JDZS_BJ(BJZS_WM)
                YSBL_JD(2:4,JD_BJDYJD(i)) = VGRDNOD(2:4,JD_BJDYJD(i))
            enddo
            !$OMP END PARALLEL DO
        else
            !$OMP PARALLEL DO NUM_THREADS(JCZS)
            do i = 1,JDZS_BJ(BJZS_WM)
                YSBL_JD(2:4,JD_BJDYJD(i)) = 0.
            enddo
            !$OMP END PARALLEL DO
        endif

    endif
    end subroutine RECONSTRNODPARA


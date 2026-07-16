
    !进行面上值的插值重构
    subroutine Reconstruction_CBT()
    use MODULE_CFD
    use Module_CBT
    implicit none

    XZQ(:,:) = 1
    XZQ_CBT(1:ZFGS,1:WGZSZD)= 1.d0

    ! 暂时不考虑 嵌套网格及多套搭接网格
    ! if(WGTSZS > 1) call InnerBoundaryTreat()    !内部边界插值

    ! 下面这个暂时不需要??? 貌似不需要节点处的值(暂时选用单元平均Green-Gauss方法来求梯度)
    call RECONSTRNODPARA_CBT(0)                     !将格心值插值到节点

    call CalGradient_Cell_CBT()                     !求解格心处的梯度QTIDU,TTIDU,STIDU
    !STIDU(:,:,:)=0.d0
    
    if(XZQLX > 0) call SlopeLimiter_CBT()           !限制器
    XZQ(1:5,1:WGZSZD) = XZQ(1:5,1:WGZSZD)*YFPZCGJD
    XZQ_CBT(1:ZFGS,1:WGZSZD) = XZQ_CBT(1:ZFGS,1:WGZSZD)*YFPZCGJD

    end subroutine Reconstruction_CBT


    !面心参数计算,调用返回的是Qf
    !输入每个网格m各个面的编号nf,通过该面nf两侧的网格m和n,通过距离加权平均来计算交界面面心的流场参数
    !返回值为该面nf面心的原始变量流场参数Qf
    subroutine RECONSTRFACPARA_CBT(nf,Qf)
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer, intent (in) :: nf
    real*8 cc,dism,disn,dmin,dddd,djmin,d
    real*8 fxsl(2:4),Qf(5+ZFGS)
    real*8 ATemp(2:4),BTemp(2:4),CTemp(2:4),DTemp(2:4)
    integer i,j,k,m,n,nd,kj,kj2,ng,ng1,ng2
    integer neibSum,neib(200)

    m = MLJWG(1,nf); n = MLJWG(2,nf)

    !边界面
    if(n < 0) then
        call BoundaryTreat_CBT(nf,Qf)
        return
    endif

    dism = .slqm. (ZB_MX(:,nf)-ZB_GX(:,m))
    disn = .slqm. (ZB_MX(:,nf)-ZB_GX(:,n))

    d = 1.d0 /(dism+disn)

    do kj = 1,5
        Qf(kj) = (disn*YSBL(kj,m)+dism*YSBL(kj,n)) * d
    enddo
    do kj = 6,5+ZFGS
        Qf(kj) = (disn*ZFBL(kj-5,m)+dism*ZFBL(kj-5,n)) * d
    end do
    
        ! #**# Su Mod 2015/03/27 保正密度守恒 #**# !
    Qf(5+ZFGS) = Qf(1)-sum(Qf(6:4+ZFGS))
    ! #**# Su Mod 2015/03/27 保正密度守恒 #**# !
    
    end subroutine RECONSTRFACPARA_CBT
    
    
    
    !将格心的流场值重构到节点
    !基于距离的节点重构方法
    !赵承熙添加
    subroutine RECONSTRNODPARA_CBT(mf)
    use Module_CBT
    use Module_Cmp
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

        !赋初值
        YSBL_JD(:,i) = 0.d0
        ZFBL_JD(:,i) = 0.d0
        weitSum = 0.d0
        do j = JDLJWGXH(i-1)+1,JDLJWGXH(i)
            m = JDLJWG(j)
            if((SFKY_WG(m) /= 0) .and. (SFKY_WG(m) <= 1)) cycle    !嵌套网格边界处理
            if(SFKY_WG(m) > 1) m = SFKY_WG(m)-1; if(SFKY_WG(m) /= 0) cycle  !如果网格不可用则用贡献单元代替

            weit = 1/(.slqm. (ZB_GX(:,m)-ZB_JD(:,i)))  !距离倒数

            weitSum = weitSum+weit
            do kj = 1,5
                YSBL_JD(kj,i) = YSBL_JD(kj,i)+YSBL(kj,m)*weit   !求和
            enddo
            do kj = 1,ZFGS
                ZFBL_JD(kj,i) = ZFBL_JD(kj,i)+ZFBL(kj,m)*weit
            enddo
            
        enddo

        YSBL_JD(:,i) = YSBL_JD(:,i)/weitSum
        ZFBL_JD(:,i) = ZFBL_JD(:,i)/weitSum


    enddo
    !$OMP END DO

    !对称面上的法向速度为0, 此处对称面定义为垂直于X轴或Y轴或Z轴的面
    !$OMP DO PRIVATE(n,nf,nk,fxMax)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j); n = WGSYLJ(j)
            if((n > -200) .or. (n <= -300)) cycle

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
    end subroutine RECONSTRNODPARA_CBT

!计算面心处流场值
!输入每个网格m各个面的编号nf，通过该面nf上所有节点流场参数算术平均来计算交界面面心的流场参数
!返回值为该面nf面心的原始变量流场参数Qf
subroutine Qf_Node_CBT(nf,Qf)
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer, intent (in) :: nf  !定义变量
    real*8 Qf(5+ZFGS)
    integer kj,nd


    Qf(1:5+ZFGS) = 0.
    do nd = MSYJDXH(nf-1)+1,MSYJDXH(nf)
        do kj = 1,5
            Qf(kj) = Qf(kj)+YSBL_JD(kj,MSYJD(nd)) !此处用重构的节点上原始变量的值进行加和
        enddo
        do kj = 6,ZFGS
            Qf(kj) = Qf(kj)+ZFBL_JD(kj-5,MSYJD(nd))
        enddo
    enddo

    nd = MSYJDXH(nf)-MSYJDXH(nf-1)
    Qf(1:5+ZFGS) = Qf(1:5+ZFGS)/nd          !取算术平均
end subroutine Qf_Node_CBT
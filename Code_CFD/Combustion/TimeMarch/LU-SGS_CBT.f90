    ! 化学反应计算的LU-SGS算法
    ! Su 2015/03/26
    ! 计算得到守恒变量的变化值，存在CZ_NS中，组分密度的变化之，存在CZ_CBT中
    subroutine LUSGS_CBT()
    use MODULE_CFD
    use Module_CBT
    implicit none
    real*8 sjtzzh,zdtzzSum,PreMatrix1(5,5)  !定义变量
    real*8 fxsl(2:4),VgrdF(2:4),Qf(5),ZFMD(ZFGS),flux(4+ZFGS),JACOBt(4+ZFGS,4+ZFGS)
    integer j,m,n,nf,kj,kj2

    !变量借用,记住上一步的守恒变量
    !$OMP PARALLEL DO NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        ZFBL0(1:ZFGS,m) = ZFBL(1:ZFGS,m)
        call W2U_CBT(YSBL(1:5,m),ZFBL0(1:ZFGS,m),SHBL0(1:5,m))
    enddo
    !$OMP END PARALLEL DO

    GGBL(1:5,1:WGZSZD)    = 0.d0
    GGBL_CBT(1:ZFGS,1:WGZSZD) = 0.d0


    ! 计算源项隐式雅克比矩阵(对角阵)
    !$OMP PARALLEL DO NUM_THREADS(JCZS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        call ImpChemSource(m,YXYKBJZ(1:ZFGS,m))
    enddo
    !$OMP END PARALLEL DO

    !$OMP PARALLEL PRIVATE(n,nf,sjtzzh,zdtzzSum,fxsl,VgrdF,Qf,ZFMD,flux,JACOBt) NUM_THREADS(JCZS)
    !向前扫描
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        flux(:) = 0.; zdtzzSum = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)

            nf = WGSYM(j); n = WGSYLJ(j); if(SFKY_M(nf) /= 0) cycle
            zdtzzSum = zdtzzSum+ZDTZZH_MX(nf)   !特征值之和
            if((n < 0) .or. (n > m)) cycle; if(SFKY_WG(n) /= 0) cycle  !n<m----向前扫描

            !计算通量雅克比矩阵
            Qf(1:5) = YSBL(1:5,n); VgrdF(:) = 0.d0
            ZFMD(1:ZFGS) = ZFBL(1:ZFGS,n)
            fxsl(:) = FXSL_MX(:,nf); if(m == MLJWG(2,nf)) fxsl(:) = -fxsl(:)
            if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)    !网格速度
            call JACOBIAN_PG(nf,fxsl,Qf,ZFMD,JACOBt)

            !雅克比矩阵*残值
            do kj = 1,5     !残值乘以Jacob
                do kj2 = 1,5
                    flux(kj) = flux(kj)+JACOBt(kj2,kj)*GGBL(kj2,n)
                enddo
                do kj2 = 6,4+ZFGS
                    flux(kj) = flux(kj)+JACOBt(kj2,kj)*GGBL_CBT(kj2-5,n)
                enddo
                flux(kj) = flux(kj)-0.5D0*SCYZ_JACOB*ZDTZZH_MX(nf)*GGBL(kj,n)
            enddo
            do kj = 6,4+ZFGS
                do kj2 = 1,4
                    flux(kj) = flux(kj)+JACOBt(kj2,kj)*GGBL(kj2,n)
                enddo
                flux(kj) = flux(kj) + JACOBt(kj,kj)*GGBL_CBT(kj-5,n) - 0.5D0*SCYZ_JACOB*ZDTZZH_MX(nf)*GGBL_CBT(kj-5,n)
            end do
        enddo

        sjtzzh = DDSJBC(m)+0.5d0*SCYZ_JACOB*zdtzzSum   !对角变量
        do kj = 1,5
            GGBL(kj,m) = (CZ_NS(kj,m)-flux(kj))/sjtzzh
        enddo
        do kj = 1,ZFGS-1
            sjtzzh = sjtzzh + YXYKBJZ(kj,m)
            GGBL_CBT(kj,m) = (CZ_CBT(kj,m)-flux(kj+5))/sjtzzh
            sjtzzh = sjtzzh - YXYKBJZ(kj,m)
        end do

    enddo
    !$OMP END DO

    !向后扫描
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        CZ_NS(1:5,m)     = 0.d0
        CZ_CBT(1:ZFGS,m) = 0.d0
    enddo
    !$OMP END DO

    !$OMP DO
    do m = WGZS(WGTSDQ),WGZS(WGTSDQ-1)+1,-1
        if(SFKY_WG(m) /= 0) cycle

        flux(:) = 0.; zdtzzSum = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)

            nf = WGSYM(j); n = WGSYLJ(j); if(SFKY_M(nf) /= 0) cycle
            zdtzzSum = zdtzzSum+ZDTZZH_MX(nf)          !网格速度
            if(n < m) cycle; if(SFKY_WG(n) /= 0) cycle ! 苏注：n>m----下扫

            !计算通量雅克比矩阵
            Qf(1:5) = YSBL(1:5,n); VgrdF(:) = 0.d0
            ZFMD(1:ZFGS) = ZFBL(1:ZFGS,n)
            fxsl(:) = FXSL_MX(:,nf); if(m == MLJWG(2,nf)) fxsl(:) = -fxsl(:)
            if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)
            call JACOBIAN_PG(nf,fxsl,Qf,ZFMD,JACOBt)

            !雅克比矩阵*残值
            do kj = 1,5     !残值乘以Jacob
                do kj2 = 1,5
                    flux(kj) = flux(kj)+JACOBt(kj2,kj)*CZ_NS(kj2,n)
                enddo
                do kj2 = 6,4+ZFGS
                    flux(kj) = flux(kj)+JACOBt(kj2,kj)*CZ_CBT(kj2-5,n)
                enddo
                flux(kj) = flux(kj)-0.5D0*SCYZ_JACOB*ZDTZZH_MX(nf)*CZ_NS(kj,n)
            enddo
            do kj = 6,4+ZFGS
                do kj2 = 1,4
                    flux(kj) = flux(kj)+JACOBt(kj2,kj)*CZ_NS(kj2,n)
                enddo
                flux(kj) = flux(kj) + JACOBt(kj,kj)*CZ_CBT(kj-5,n) - 0.5D0*SCYZ_JACOB*ZDTZZH_MX(nf)*CZ_CBT(kj-5,n)
            end do

        enddo

        sjtzzh = DDSJBC(m)+SCYZ_JACOB*zdtzzSum/2.   !对角变量
        do kj = 1,5
            CZ_NS(kj,m) = GGBL(kj,m)-flux(kj)/sjtzzh
        enddo
        do kj = 1,ZFGS-1
            sjtzzh = sjtzzh + YXYKBJZ(kj,m)
            CZ_CBT(kj,m) = GGBL_CBT(kj,m)-flux(kj+5)/sjtzzh
            sjtzzh = sjtzzh - YXYKBJZ(kj,m)
        end do
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    end subroutine LUSGS_CBT



    ! 完全气体(Perfect Gas) 对流通量Jacob矩阵
    ! 暂时未考虑动网格
    subroutine JACOBIAN_PG(nf,fxsl,Qf,ZFMD,JACOBT)
    use MODULE_CFD
    use Module_CBT
    use Module_CMP
    implicit none
    integer, intent (in) :: nf  !定义变量
    real*8, intent (in) :: fxsl(2:4),Qf(5),ZFMD(ZFGS)
    real*8 T,Rhoi,R,Cv,H,IntnEi(ZFGS),Ci(ZFGS),Cpi(ZFGS),hi(ZFGS)
    real*8 V2,Vn,JACOBT(4+ZFGS,4+ZFGS)
    real*8 Alfa2e,Alfa2u,Alfa2v,Alfa2w,Alfa2Rho,Alfa2Rhoi(ZFGS)
    integer i,j

    !! #**#              Data Definition              #**# !!
    !! V2-速度平方; Vn-逆变速度;   fxsl-网格面法向矢量     !!
    !! T -温度;     Rhoi-密度倒数; R-气体常数; Cv=Cp-R     !!  
    !! H -焓值(H = E + RT, E = e + 0.5V2)                  !!
    !! IntnEi-组分内能; Ci-组分质量分数                    !!
    !! Cpi   -组分Cp;   hi-组分焓值(hi = ei + RT)          !!  
    !! JACOBT-JACOB的转置                                  !!
    !! #**#              Data Definition              #**# !!

    V2 = .yspfh. Qf(2:4)    
    Vn = Qf(2:4) .sldj. fxsl(:)

    Rhoi = 1.d0/Qf(1)
    Ci(1:ZFGS) = ZFMD(1:ZFGS)*Rhoi
    R = Vecdot(Ci,QTCS,ZFGS)
    T = Qf(5)*Rhoi/R
    do i = 1,ZFGS
        call Enthalpy_calc(i,T,hi(i))
        call Cp_calc(i,T,Cpi(i))
    end do
    IntnEi(1:ZFGS) = hi(1:ZFGS) - Qf(5)*Rhoi
    Cv = Vecdot(Ci,Cpi,ZFGS)- R
    H  = Vecdot(Ci,hi,ZFGS) + 0.5D0*V2

    Alfa2e           =  R/Cv
    Alfa2u           = -Qf(2)*Alfa2e
    Alfa2v           = -Qf(3)*Alfa2e
    Alfa2w           = -Qf(4)*Alfa2e
    Alfa2Rho         =  Alfa2e*(0.5d0*V2-IntnEi(ZFGS)) + T*QTCS(ZFGS)
    do i = 1,ZFGS-1
        Alfa2Rhoi(i) = -Alfa2e*(IntnEi(i)-IntnEi(ZFGS)) + T*(QTCS(i)-QTCS(ZFGS))
    end do

    JACOBt(1:4+ZFGS,1:4+ZFGS) = 0.D0
    do j = 2,4
        JACOBt(1,j) = fxsl(j)*Alfa2Rho - Qf(j)*Vn
    end do
    do j = 2,4
        do i = 2,4
            JACOBt(i,j) = fxsl(i)*Qf(j) - Qf(i)*Alfa2e*fxsl(j)
        end do
        JACOBt(j,j) = JACOBt(j,j) + Vn
    end do
    do j = 2,4
        JACOBt(5,j) = fxsl(j)*Alfa2e
    end do
    do j = 2,4
        do i = 6,4+ZFGS
            JACOBt(i,j) = fxsl(j)*Alfa2Rhoi(i-5)
        end do
    end do
    do j = 6,4+ZFGS
        JACOBt(1,j) = -Ci(j-5)*Vn
    end do

    do i = 2,4
        JACOBt(i,1) = fxsl(i)
    end do
    do i = 2,4
        JACOBt(i,5) = H*fxsl(i) - Vn*Alfa2e*Qf(i)
    end do
    do i = 6,4+ZFGS
        JACOBt(i,5) = Vn*Alfa2Rhoi(i-5)
    end do
    do j = 6,4+ZFGS
        do i = 2,4
            JACOBt(i,j) = Ci(j-5)*fxsl(i)
        end do
    end do
    do i = 6,4+ZFGS
        JACOBt(i,i) = Vn
    end do

    JACOBt(1,5) = Vn*(Alfa2Rho-H)
    JACOBt(5,5) = Vn*(1+Alfa2e)

    JACOBt(1:4+ZFGS,1:4+ZFGS) = 0.5D0*JACOBt(1:4+ZFGS,1:4+ZFGS)

    end subroutine JACOBIAN_PG
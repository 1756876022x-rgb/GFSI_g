    ! 苏运德注：本文件为隐式时间推进函数文件，包含LU-SGS和对称赛德尔两种格式
    ! 苏运德注：LU-SGS算法的程序为LUSGS2,对称高斯赛德尔算法的程序为SymGS1_JacobFree和SymGS1_M
    ! 苏运德注：函数JACOBIAN用于计算通量雅克比矩阵。
    ! 苏运德注：Checked on 2014-07-02 

    !LU-SGS算法
    !计算得到守恒变量的更新值，存在CZ_NS中
    subroutine LUSGS2()
    use MODULE_CFD
    implicit none
    real*8 sjtzzh,zdtzzSum,PreMatrix1(5,5)  !定义变量
    real*8 fxsl(2:4),VgrdF(2:4),Qf(5),flux(5),bJACOB(5,5),bJACOB2(5,5)
    integer j,m,n,nf,kj,kj2,kj3,m1,m2,m3,kkk

    ! Caution !
    ! PreMatrix1&bJACOB-------实为转置之后的矩阵

    !对残值项左乘预处理矩阵的逆矩阵
    if(SFYCL == 1) then
        !$OMP PARALLEL DO PRIVATE(Qf,PreMatrix1) NUM_THREADS(JCZS)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle

            call CalPreMatrix1(m,PreMatrix1)   !计算预处理矩阵的逆

            Qf(:) = CZ_NS(:,m); CZ_NS(:,m) = 0
            do kj = 1,5
                do kj2 = 1,5
                    CZ_NS(kj,m) = CZ_NS(kj,m)+PreMatrix1(kj2,kj)*Qf(kj2)    !乘以预处理矩阵
                enddo
            enddo
        enddo
        !$OMP END PARALLEL DO
    endif

    GGBL(:,:) = 0.
    !向前扫描
    !$OMP PARALLEL PRIVATE(n,nf,sjtzzh,zdtzzSum,fxsl,VgrdF,Qf,flux,bJACOB2,bJACOB,PreMatrix1) NUM_THREADS(JCZS)
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        if(SFYCL == 1) call CalPreMatrix1(m,PreMatrix1)   !计算预处理矩阵的逆

        flux(:) = 0.; zdtzzSum = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)

            nf = WGSYM(j); n = WGSYLJ(j); if(SFKY_M(nf) /= 0) cycle
            zdtzzSum = zdtzzSum+ZDTZZH_MX(nf)   !特征值之和
            if((n < 0) .or. (n > m)) cycle; if(SFKY_WG(n) /= 0) cycle  !n<m----向前扫描

            !计算通量雅克比矩阵
            Qf(:) = YSBL(:,n); VgrdF(:) = 0.
            fxsl(:) = FXSL_MX(:,nf); if(m == MLJWG(2,nf)) fxsl(:) = -fxsl(:)
            if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)    !网格速度
            call JACOBIAN(nf,fxsl,Qf,VgrdF,bJACOB)

            !对通量雅克比矩阵左乘预处理矩阵的逆矩阵
            if(SFYCL == 1) then          !计算预处理后的Jacob
                bJACOB2(:,:) = bJACOB(:,:); bJACOB(:,:) = 0
                do kj = 1,5
                    do kj2 = 1,5
                        do kj3 = 1,5
                            bJACOB(kj2,kj) = bJACOB(kj2,kj)+PreMatrix1(kj3,kj)*bJACOB2(kj2,kj3)
                        enddo
                    enddo
                enddo
            endif

            !雅克比矩阵*残值
            do kj = 1,5     !残值乘以Jacob
                do kj2 = 1,5
                    flux(kj) = flux(kj)+bJACOB(kj2,kj)*GGBL(kj2,n)
                enddo
                flux(kj) = flux(kj)-SCYZ_JACOB*ZDTZZH_MX(nf)*GGBL(kj,n)/2.
            enddo
            
        enddo

        sjtzzh = DDSJBC(m)+SCYZ_JACOB*zdtzzSum/2.   !对角变量
        do kj = 1,5
            GGBL(kj,m) = (CZ_NS(kj,m)-flux(kj))/sjtzzh
        enddo
    enddo
    !$OMP END DO

    !向后扫描
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        CZ_NS(:,m) = 0.
    enddo
    !$OMP END DO

    !$OMP DO
    do m = WGZS(WGTSDQ),WGZS(WGTSDQ-1)+1,-1
        if(SFKY_WG(m) /= 0) cycle

        if(SFYCL == 1) call CalPreMatrix1(m,PreMatrix1)   !计算预处理矩阵的逆

        flux(:) = 0.; zdtzzSum = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)

            nf = WGSYM(j); n = WGSYLJ(j); if(SFKY_M(nf) /= 0) cycle
            zdtzzSum = zdtzzSum+ZDTZZH_MX(nf)    !网格速度
            if(n < m) cycle; if(SFKY_WG(n) /= 0) cycle ! 苏注：n>m----下扫

            !计算通量雅克比矩阵
            Qf(:) = YSBL(:,n); VgrdF(:) = 0.
            fxsl(:) = FXSL_MX(:,nf); if(m == MLJWG(2,nf)) fxsl(:) = -fxsl(:)
            if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)
            call JACOBIAN(nf,fxsl,Qf,VgrdF,bJACOB)

            !对通量雅克比矩阵左乘预处理矩阵的逆矩阵
            if(SFYCL == 1) then          !计算预处理后的Jacob
                bJACOB2(:,:) = bJACOB(:,:); bJACOB(:,:) = 0
                do kj = 1,5
                    do kj2 = 1,5
                        do kj3 = 1,5
                            bJACOB(kj2,kj) = bJACOB(kj2,kj)+PreMatrix1(kj3,kj)*bJACOB2(kj2,kj3)
                        enddo
                    enddo
                enddo
            endif

            !通量雅克比矩阵*残值
            do kj = 1,5    !残值乘以Jacob
                do kj2 = 1,5
                    flux(kj) = flux(kj)+bJACOB(kj2,kj)*CZ_NS(kj2,n)
                enddo
                flux(kj) = flux(kj)-SCYZ_JACOB*ZDTZZH_MX(nf)*CZ_NS(kj,n)/2.
            enddo
            
        enddo

        sjtzzh = DDSJBC(m)+SCYZ_JACOB*zdtzzSum/2.   !对角变量
        do kj = 1,5
            CZ_NS(kj,m) = GGBL(kj,m)-flux(kj)/sjtzzh
        enddo
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
    
    end subroutine LUSGS2





    !对称GS迭代方法
    !计算得到守恒变量的更新值，存在CZ_NS中
    subroutine SymGS1_JacobFree()
    use MODULE_CFD
    implicit none
    real*8 bTemp(5),PreMatrix1(5,5)     !定义变量
    integer m,kj,kj2,m1,m2,m3,kkk

    !  Caution !
    ! PreMatrix1&bJACOB-------实为转置之后的矩阵

    !残值做预处理
    if(SFYCL == 1) then
        !$OMP PARALLEL DO PRIVATE(bTemp,PreMatrix1) NUM_THREADS(JCZS)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle

            call CalPreMatrix1(m,PreMatrix1)   !计算预处理矩阵的逆

            bTemp(:) = CZ_NS(:,m); CZ_NS(:,m) = 0
            do kj = 1,5
                do kj2 = 1,5
                    CZ_NS(kj,m) = CZ_NS(kj,m)+PreMatrix1(kj2,kj)*bTemp(kj2) !乘以预处理矩阵
                enddo
            enddo
        enddo
        !$OMP END PARALLEL DO
    endif


    GGBL(:,:) = 0.
    do kkk = 1,GSSMCS
        
        !奇数步向前扫描，偶数步向后扫描

        if(mod(kkk,2) == 1) then	!向前扫描
            m1 = WGZS(WGTSDQ-1)+1; m2 = WGZS(WGTSDQ); m3 = 1
        else            	                        !向后扫描
            m1 = WGZS(WGTSDQ); m2 = WGZS(WGTSDQ-1)+1; m3 = -1
        endif

        !$OMP PARALLEL DO PRIVATE(bTemp) NUM_THREADS(JCZS)
        do m = m1,m2,m3
            if(SFKY_WG(m) /= 0) cycle
            call SymGS1_M(m,bTemp)

            !超松弛迭代
            do kj = 1,5
                GGBL(kj,m) = (1.-SCYZ_GS)*GGBL(kj,m)+SCYZ_GS*bTemp(kj)
            enddo
        enddo
        !$OMP END PARALLEL DO
    enddo


    CZ_NS(:,:) = GGBL(:,:)
    end subroutine SymGS1_JacobFree



    !计算m网格高斯-赛德尔迭代的更新值，用于函数SymGS1_JacobFree
    subroutine SymGS1_M(m,bTemp)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: m   !定义
    real*8 sjtzzh,zdtzzSum
    real*8 fxsl(2:4),VgrdF(2:4),Qf(5),flux(5),bJACOB(5,5),bTemp(5),bJACOB2(5,5),PreMatrix1(5,5)
    integer j,n,nf,kj,kj2,kj3,m1,m2,m3,kkk

    if(SFYCL == 1) call CalPreMatrix1(m,PreMatrix1)   !计算预处理矩阵的逆

    flux(:) = 0.; zdtzzSum = 0.
    do j = WGSYMXH(m-1)+1,WGSYMXH(m)
        
        nf = WGSYM(j); n = WGSYLJ(j); if(SFKY_M(nf) /= 0) cycle
        zdtzzSum = zdtzzSum+ZDTZZH_MX(nf)   !特征值之和
        if(n < 0) cycle; if(SFKY_WG(n) /= 0) cycle

        !计算通量雅克比矩阵
        Qf(:) = YSBL(:,n); VgrdF(:) = 0.
        fxsl(:) = FXSL_MX(:,nf); if(m == MLJWG(2,nf)) fxsl(:) = -fxsl(:)
        if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)    !网格速度
        call JACOBIAN(nf,fxsl,Qf,VgrdF,bJACOB)

        !通量雅克比矩阵左乘预处理矩阵
        if(SFYCL == 1) then     !Jacob的预处理
            bJACOB2(:,:) = bJACOB(:,:); bJACOB(:,:) = 0
            do kj = 1,5
                do kj2 = 1,5
                    do kj3 = 1,5
                        bJACOB(kj2,kj) = bJACOB(kj2,kj)+PreMatrix1(kj3,kj)*bJACOB2(kj2,kj3)
                    enddo
                enddo
            enddo
        endif

        !残值乘以Jacob
        do kj = 1,5
            do kj2 = 1,5
                flux(kj) = flux(kj)+bJACOB(kj2,kj)*GGBL(kj2,n)
            enddo
            flux(kj) = flux(kj)-SCYZ_JACOB*ZDTZZH_MX(nf)*GGBL(kj,n)/2.
        enddo
    enddo

    !计算得到更新值
    sjtzzh = DDSJBC(m)+SCYZ_JACOB*zdtzzSum/2.   !对角变量
    do kj = 1,5
        bTemp(kj) = (CZ_NS(kj,m)-flux(kj))/sjtzzh
    enddo
    end subroutine SymGS1_M

    
    
    
    
    

    !对流通量Jacob矩阵
    subroutine JACOBIAN(nf,fxsl,Qf,VgrdF,bJACOB)
    use MODULE_CFD
    implicit none
    integer, intent (in) :: nf  !定义变量
    real*8, intent (in) :: fxsl(2:4),VgrdF(2:4),Qf(5)
    real*8 V2,Vn,Vt,cc,bJACOB(5,5)
    integer kj,kj2
    
    !*** vip data definition **
    !V2------速度平方
    !cc------T/(Gamma-1)
    !Vn------逆变速度
    !Vt------网格运动速度
    !fxsl----网格面法向矢量
    !bJACOB--JACOB的转置
    !**************************    

    V2 = .yspfh. Qf(2:4)    !速度平方
    cc = GAMMA_NS*Qf(5)/Qf(1)/(GAMMA_NS-1.)
    Vn = Qf(2:4) .sldj. fxsl(:)
    Vt = VgrdF(:) .sldj. fxsl(:)

    bJACOB(:,:) = 0     !赋初值
    bJACOB(1,1) = -Vt
    bJACOB(2:4,1) = fxsl(:)

    do kj = 2,4
        bJACOB(1,kj) = (GAMMA_NS-1.)*V2*fxsl(kj)/2.-Qf(kj)*Vn
    enddo
    do kj = 2,4
        do kj2 = 2,4
            bJACOB(kj2,kj) = Qf(kj)*fxsl(kj2)-(GAMMA_NS-1.)*Qf(kj2)*fxsl(kj)
        enddo
        bJACOB(kj,kj) = bJACOB(kj,kj)+Vn-Vt
    enddo
    do kj = 2,4
        bJACOB(5,kj) = (GAMMA_NS-1.)*fxsl(kj)
    enddo

    bJACOB(1,5) =((GAMMA_NS-2.)*V2/2.-cc)*Vn
    do kj = 2,4
        bJACOB(kj,5) = (V2/2.+cc)*fxsl(kj)-(GAMMA_NS-1.)*Qf(kj)*Vn
    enddo
    bJACOB(5,5) = GAMMA_NS*Vn-Vt

    bJACOB(:,:) = bJACOB(:,:)/2.
    end subroutine JACOBIAN

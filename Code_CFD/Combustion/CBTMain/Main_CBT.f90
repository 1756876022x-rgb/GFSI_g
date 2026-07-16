    !Combustion求解的主程序
    !NS&Species Equations
    !不使用残值光顺(因为燃烧的大部分算例都是超音速的)
    !18/10/2014 04:38 Su Y.D.
    subroutine CBTSolver()
    use MODULE_CFD
    use Module_CBT
    implicit none
    real*8, external :: cvmgt   !定义变量
    real*8 czSum,flux_NS(5),flux_CBT(ZFGS)
    integer i,j,m,n,nf,nf1,nf2,nn,iwg1,kj,kkk


    CZ_NS(:,:)  = 0.D0  !赋初值
    CZ_CBT(:,:) = 0.D0

    !首先对面行循环计算面上通量，并存储于GGBL中，在对网格进行循环，计算网格残差。
    !由于GGBL数组过小，不够保存所有面通量信息，所以对面进行分部求解，每次计算一部分面，再计入格心通量。
    kkk = -1; nn = WGZS(WGTSDQ)-WGZS(WGTSDQ-1)
    do
        kkk  = kkk+1
        nf1  = MZS(WGTSDQ-1)+nn*kkk
        nf2  = MZS(WGTSDQ-1)+nn*(kkk+1); nf2 = min(nf2,MZS(WGTSDQ))  !设定循环
        iwg1 = WGZS(WGTSDQ-1)-nf1

        !$OMP PARALLEL NUM_THREADS(JCZS)
        !$OMP DO PRIVATE(flux_NS,flux_CBT)
        do nf = nf1+1,nf2                                            !每次循环次数总数等于当前体网格总数
            if(SFKY_M(nf) /= 0) cycle
            call SpaceDiscretMain_CBT(nf,flux_NS,flux_CBT)           !空间离散
            GGBL(:,nf+iwg1)     = flux_NS(:)
            GGBL_CBT(:,nf+iwg1) = flux_CBT(:)
        enddo
        !$OMP END DO

        !$OMP DO PRIVATE(nf)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle

            do j = WGSYMXH(m-1)+1,WGSYMXH(m)                        !循环面
                nf = WGSYM(j)
                if((nf <= nf1) .or. (nf > nf2) .or. SFKY_M(nf) /= 0) cycle; 

                if(m == MLJWG(1,nf)) then
                    CZ_NS(:,m)  = CZ_NS(:,m)-GGBL(:,nf+iwg1)        !面连接网格较小编号通量为流出
                    CZ_CBT(:,m) = CZ_CBT(:,m)-GGBL_CBT(:,nf+iwg1)
                endif

                if(m == MLJWG(2,nf)) then
                    CZ_NS(:,m)  = CZ_NS(:,m)+GGBL(:,nf+iwg1)        !面连接网格较大编号通量为流入
                    CZ_CBT(:,m) = CZ_CBT(:,m)+GGBL_CBT(:,nf+iwg1)
                endif

            enddo
        enddo
        !$OMP END DO
        !$OMP END PARALLEL
        if(nf2 == MZS(WGTSDQ)) exit
    enddo

    !$OMP PARALLEL NUM_THREADS(JCZS)
    
    ! 添加源项
    ! &*&*& 注释掉，暂时只考虑温度变化
    if(SFFL==0) then
        !$OMP DO PRIVATE(flux_CBT)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle      
            call SourceTerms_CBT(m,flux_CBT(:))
            CZ_CBT(:,m) = CZ_CBT(:,m) + flux_CBT(:)
        enddo
        !$OMP END DO
    endif
    !! &*&*& 注释掉，暂时只考虑温度变化

    ! 添加轴对称源项
    if(SFZDC==1) then
        !$OMP DO PRIVATE(flux_NS,flux_CBT)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle 
            call AxialSymmFlux_CBT(m,flux_NS,flux_CBT)
            CZ_NS(:,m) = CZ_NS(:,m) + flux_NS(:)
            CZ_NS(3,m) = 0.d0
            CZ_CBT(:,m)= CZ_CBT(:,m) + flux_CBT(:)
        enddo
        !$OMP END DO
    endif
    !$OMP END PARALLEL


    !计算残值
    if(mod(XSJBS,JGBS_CZ) == 0) then
        if(WGTSDQ == 1) then
            ZDCZ_E = 0.; ZDCZ_RU = 0.; PJCZ_RU1 = 0.; PJCZ_RU2 = 0.; PJCZ_E1 = 0.; PJCZ_E2 = 0.
            ZDCZ_ZF(:)  = 0.D0
            PJCZ_ZF1(:) = 0.D0
            PJCZ_ZF2(:) = 0.D0
        endif

        !$OMP PARALLEL NUM_THREADS(JCZS)
        !$OMP DO REDUCTION(max:ZDCZ_E,ZDCZ_RU,ZDCZ_ZF,ZDCZ_SYZF)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle
            ZDCZ_E = max(ZDCZ_E,dabs(CZ_NS(5,m)))           !计算最大值
            ZDCZ_RU = max(ZDCZ_RU,dabs(CZ_NS(1,m)))
            do kj = 1,ZFGS
                ZDCZ_ZF(kj)=max(ZDCZ_ZF(kj),dabs(CZ_CBT(kj,m)))
                ZDCZ_SYZF  =max(ZDCZ_SYZF,ZDCZ_ZF(kj))
            enddo
        enddo
        !$OMP END DO
        !$OMP DO REDUCTION(+:PJCZ_RU1,PJCZ_RU2,PJCZ_E1,PJCZ_E2,PJCZ_ZF1,PJCZ_ZF2)
        do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
            if(SFKY_WG(m) /= 0) cycle
            PJCZ_RU1 = PJCZ_RU1+dabs(CZ_NS(1,m))            !求和以计算平均值
            PJCZ_RU2 = PJCZ_RU2+CZ_NS(1,m)*CZ_NS(1,m)
            PJCZ_E1 = PJCZ_E1+dabs(CZ_NS(5,m))
            PJCZ_E2 = PJCZ_E2+CZ_NS(5,m)*CZ_NS(5,m)
            do kj = 1,ZFGS
                PJCZ_ZF1(kj) = PJCZ_ZF1(kj)+dabs(CZ_CBT(kj,m))
                PJCZ_ZF2(kj) = PJCZ_ZF2(kj)+CZ_CBT(kj,m)*CZ_CBT(kj,m)
            enddo
        enddo
        !$OMP END DO
        !$OMP END PARALLEL

        if(WGTSDQ == WGTSZS) then                           !计算平均值
            n = 0
            do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
                if(SFKY_WG(m) == 0) n = n+1                 !计算可用网格数目
            enddo
            PJCZ_RU1 = PJCZ_RU1/n; PJCZ_RU2 = dsqrt(PJCZ_RU2/n)
            PJCZ_E1 = PJCZ_E1/n; PJCZ_E2 = dsqrt(PJCZ_E2/n)
            do kj = 1,ZFGS
                PJCZ_ZF1(kj) = PJCZ_ZF1(kj)/n
                PJCZ_ZF2(kj) = dsqrt(PJCZ_ZF2(kj)/n)
            enddo
        endif
    endif

    call TimeMarchMain_CBT
    
    end subroutine CBTSolver

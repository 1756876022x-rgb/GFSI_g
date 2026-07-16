! 更新流场变量
    subroutine VarsUpdate()
    use MODULE_CFD
    use Module_CBT
    implicit none
    real*8, external :: cvmgt   !定义变量
    integer m,kj
    real*8 alpq,phiq,betq,t1,t2,Em,flux_NS(5),Den

    !进行流场数据的更新
    alpq = -0.2; phiq = 1./0.5; betq = 1.0 + alpq*phiq


    !更新流场参数

    !$OMP PARALLEL NUM_THREADS(JCZS)
    !$OMP DO PRIVATE(t1,t2,flux_NS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        !对dQ的密度项进行限制
        t1 = CZ_NS(1,m)/YSBL(1,m)
        t2 = CZ_NS(1,m)/( betq + abs(t1)*phiq )
        CZ_NS(1,m) = cvmgt(t2,CZ_NS(1,m),(t1 < alpq))           !连续方程的残值

        !对dQ的能量项进行限制
        t1 = CZ_NS(5,m)/SHBL0(5,m)
        t2 = CZ_NS(5,m)/( betq + abs(t1)*phiq )
        CZ_NS(5,m) = cvmgt(t2,CZ_NS(5,m),(t1 < alpq))           !能量方程的残值

        !对dQ的密度项进行限制
        do kj = 1,ZFGS-1
            t1 = CZ_CBT(kj,m)/max(ZFBL(kj,m),1e-16)
            t2 = CZ_CBT(kj,m)/( betq + abs(t1)*phiq )
            CZ_CBT(kj,m) = cvmgt(t2,CZ_CBT(kj,m),(t1 < alpq))   !连续方程的残值
        enddo

        !Q = Q + dQ(Q为守恒变量)
        flux_NS(:) = SHBL0(:,m)+CZ_NS(:,m)
        do kj = 1,ZFGS-1
            ZFBL(kj,m) = ZFBL0(kj,m) + CZ_CBT(kj,m)
            if(ZFBL(kj,m)<0) then
                ZFBL(kj,m) = 1e-16
            endif
        enddo

        call U2W_CBT(flux_NS(1:5),ZFBL(1:ZFGS,m),YSBL(1:5,m),m)

    enddo
    !$OMP END DO

    !施加流场值限制
    !$OMP DO REDUCTION(+:iMin_Ru,iMax_Ru,iMin_P,iMax_P)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        if(YSBL(1,m) < RUMIN) then  !密度
            ZFBL(:,m) = RUMIN*ZFBL(:,m)/YSBL(1,m)
            YSBL(1,m) = RUMIN
            iMin_Ru = iMin_Ru+1
        endif
        if(YSBL(1,m) > RUMAX) then  !密度
            ZFBL(:,m) = RUMAX*ZFBL(:,m)/YSBL(1,m)
            YSBL(1,m) = RUMAX
            iMax_Ru = iMax_Ru+1
        endif

        if(YSBL(5,m) < PMIN) then  !压强
            YSBL(5,m) = PMIN
            iMin_P = iMin_P+1
        endif
        if(YSBL(5,m) > PMAX) then  !压强
            YSBL(5,m) = PMAX
            iMax_P = iMax_P+1
        endif

    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    end subroutine


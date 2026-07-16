

    !四步Runge-Kutta方法
    !计算得到守恒变量的更新值，存在CZ_NS中
    subroutine RungeKutta4_CBT()
    use MODULE_CFD
    use Module_CBT
    implicit none
    real*8 flux_NS(5),flux_CBT(ZFGS)  !定义变量
    integer j,m,n,nf,kj,kkk
    real*8 Tmp_Cp(2),Tmp_H(2),tmp_T

    real*8 Debug_Tmp

    !$OMP PARALLEL NUM_THREADS(JCZS)

    !变量借用,记住上一步的守恒变量
    !$OMP DO 
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        ZFBL0(1:ZFGS,m) = ZFBL(1:ZFGS,m)
        call W2U_CBT(YSBL(1:5,m),ZFBL0(1:ZFGS,m),SHBL0(1:5,m))

    enddo
    !$OMP END DO



    ! 计算点隐式雅可比矩阵
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        call ImpChemSource(m,YXYKBJZ(1:ZFGS,m))
    enddo
    !$OMP END DO

    !第一步
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        do kj = 1,5
            CZ_NS(kj,m) = CZ_NS(kj,m)/DDSJBC(m)/4.
        enddo
        do kj = 6,5+ZFGS
            CZ_CBT(kj-5,m) = CZ_CBT(kj-5,m)/(4.d0*(DDSJBC(m)+YXYKBJZ(kj-5,m)))
        end do
    enddo
    !$OMP END DO


    !更新流场参数
    !call VarsUpdate()
    !$OMP DO PRIVATE(flux_NS,Debug_Tmp)

    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        flux_NS(:) = SHBL0(:,m)+CZ_NS(:,m)
        do kj = 1,ZFGS
            ZFBL(kj,m) = ZFBL0(kj,m) + CZ_CBT(kj,m)
            if(ZFBL(kj,m)<0) then
                ZFBL(kj,m) = 1e-16
                write(*,*) 'Limit for species at',m
            endif
        enddo

        call U2W_CBT(flux_NS(1:5),ZFBL(1:ZFGS,m),YSBL(1:5,m),m)

    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !write(*,*) 'The first Step of Runge Kutta finished!!!'

    !第二步
    call Reconstruction_CBT()   !进行面上值的插值重构，计算当地时间步长DDSJBC和面上对流项和粘性项的最大特征值和ZDTZZH_MX
    call CalLocalDt_CBT()  !计算湍流模型和NS方程的当地时间步长，并获得Jacob矩阵的最大特征值

    !$OMP PARALLEL NUM_THREADS(JCZS)
    !$OMP DO PRIVATE(nf,flux_NS,flux_CBT)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        CZ_NS(:,m)  = 0.d0
        CZ_CBT(:,m) = 0.d0
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            call SpaceDiscretMain_CBT(nf,flux_NS,flux_CBT)           !空间离散

            if(m == MLJWG(1,nf)) then
                CZ_NS(:,m) = CZ_NS(:,m)-flux_NS(:)
                CZ_CBT(:,m) = CZ_CBT(:,m) - flux_CBT(:)
            endif
            if(m == MLJWG(2,nf)) then
                CZ_NS(:,m) = CZ_NS(:,m)+flux_NS(:)
                CZ_CBT(:,m) = CZ_CBT(:,m) + flux_CBT(:)
            endif
        enddo

        ! 添加源项
        call SourceTerms_CBT(m,flux_CBT)
        CZ_CBT(:,m) = CZ_CBT(:,m) + flux_CBT(:)

        ! 添加轴对称源项
        if(SFZDC==1) then
            call AxialSymmFlux_CBT(m,flux_NS,flux_CBT)
            CZ_NS(:,m) = CZ_NS(:,m) + flux_NS(:)
            CZ_NS(3,m) = 0.d0
            CZ_CBT(:,m)= CZ_CBT(:,m) + flux_CBT(:)
        endif

        do kj = 1,5
            CZ_NS(kj,m) = CZ_NS(kj,m)/DDSJBC(m)/3.
        enddo
        do kj = 6,5+ZFGS
            CZ_CBT(kj-5,m) = CZ_CBT(kj-5,m)/(3.d0*(DDSJBC(m)+YXYKBJZ(kj-5,m)))
        end do
    enddo
    !$OMP END DO


    !更新流场参数
    !call VarsUpdate()
    !$OMP DO PRIVATE(flux_NS,Debug_Tmp)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        flux_NS(:) = SHBL0(:,m)+CZ_NS(:,m)
        do kj = 1,ZFGS
            ZFBL(kj,m) = ZFBL0(kj,m) + CZ_CBT(kj,m)
            if(ZFBL(kj,m)<0) then
                ZFBL(kj,m) = 1e-16
                write(*,*) 'Limit for species at',m
            endif
        enddo
        call U2W_CBT(flux_NS(1:5),ZFBL(1:ZFGS,m),YSBL(1:5,m),m)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL


    !write(*,*) 'The Second Step of Runge Kutta finished!!!'

    !第三步
    call Reconstruction_CBT()   !进行面上值的插值重构，计算当地时间步长DDSJBC和面上对流项和粘性项的最大特征值和ZDTZZH_MX
    call CalLocalDt_CBT()  !计算湍流模型和NS方程的当地时间步长，并获得Jacob矩阵的最大特征值

    !$OMP PARALLEL PRIVATE(nf,flux_NS,flux_CBT) NUM_THREADS(JCZS)
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        CZ_NS(:,m)  = 0.d0
        CZ_CBT(:,m) = 0.d0
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            call SpaceDiscretMain_CBT(nf,flux_NS,flux_CBT)           !空间离散

            if(m == MLJWG(1,nf)) then
                CZ_NS(:,m) = CZ_NS(:,m)-flux_NS(:)
                CZ_CBT(:,m) = CZ_CBT(:,m) - flux_CBT(:)
            endif
            if(m == MLJWG(2,nf)) then
                CZ_NS(:,m) = CZ_NS(:,m)+flux_NS(:)
                CZ_CBT(:,m) = CZ_CBT(:,m) + flux_CBT(:)
            endif
        enddo

        call SourceTerms_CBT(m,flux_CBT)
        CZ_CBT(:,m) = CZ_CBT(:,m) + flux_CBT(:)

        ! 添加轴对称源项
        if(SFZDC==1) then
            call AxialSymmFlux_CBT(m,flux_NS,flux_CBT)
            CZ_NS(:,m) = CZ_NS(:,m) + flux_NS(:)
            CZ_NS(3,m) = 0.d0
            CZ_CBT(:,m)= CZ_CBT(:,m) + flux_CBT(:)
        endif

        do kj = 1,5
            CZ_NS(kj,m) = CZ_NS(kj,m)/DDSJBC(m)/2.D0
        enddo
        do kj = 6,5+ZFGS
            CZ_CBT(kj-5,m) = CZ_CBT(kj-5,m)/(2.d0*(DDSJBC(m)+YXYKBJZ(kj-5,m)))
        end do
    enddo
    !$OMP END DO


    !更新流场参数
    !call VarsUpdate()
    !$OMP DO PRIVATE(flux_NS,Debug_Tmp)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        flux_NS(:) = SHBL0(:,m)+CZ_NS(:,m)
        do kj = 1,ZFGS
            ZFBL(kj,m) = ZFBL0(kj,m) + CZ_CBT(kj,m)
            if(ZFBL(kj,m)<0) then
                ZFBL(kj,m) = 1e-16
                write(*,*) 'Limit for species at',m
            endif
        enddo
        call U2W_CBT(flux_NS(1:5),ZFBL(1:ZFGS,m),YSBL(1:5,m),m)

    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !write(*,*) 'The Third Step of Runge Kutta finished!!!'

    !第四步
    call Reconstruction_CBT()   !进行面上值的插值重构，计算当地时间步长DDSJBC和面上对流项和粘性项的最大特征值和ZDTZZH_MX
    call CalLocalDt_CBT()  !计算湍流模型和NS方程的当地时间步长，并获得Jacob矩阵的最大特征值

    !$OMP PARALLEL PRIVATE(nf,flux_NS,flux_CBT) NUM_THREADS(JCZS)
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        CZ_NS(:,m)  = 0.d0
        CZ_CBT(:,m) = 0.d0
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            call SpaceDiscretMain_CBT(nf,flux_NS,flux_CBT)           !空间离散

            if(m == MLJWG(1,nf)) then
                CZ_NS(:,m) = CZ_NS(:,m)-flux_NS(:)
                CZ_CBT(:,m) = CZ_CBT(:,m) - flux_CBT(:)
            endif
            if(m == MLJWG(2,nf)) then
                CZ_NS(:,m) = CZ_NS(:,m)+flux_NS(:)
                CZ_CBT(:,m) = CZ_CBT(:,m) + flux_CBT(:)
            endif
        enddo

        call SourceTerms_CBT(m,flux_CBT)
        CZ_CBT(:,m) = CZ_CBT(:,m) + flux_CBT(:)

        ! 添加轴对称源项
        if(SFZDC==1) then
            call AxialSymmFlux_CBT(m,flux_NS,flux_CBT)
            CZ_NS(:,m) = CZ_NS(:,m) + flux_NS(:)
            CZ_NS(3,m) = 0.d0
            CZ_CBT(:,m)= CZ_CBT(:,m) + flux_CBT(:)
        endif

        do kj = 1,5
            CZ_NS(kj,m) = CZ_NS(kj,m)/DDSJBC(m)
        enddo
        do kj = 6,5+ZFGS
            CZ_CBT(kj-5,m) = CZ_CBT(kj-5,m)/((DDSJBC(m)+YXYKBJZ(kj-5,m)))
        end do
    enddo
    !$OMP END DO

    !恢复上一步的原始变量值
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        ZFBL(1:ZFGS,m) = ZFBL0(1:ZFGS,m)
        call U2W_CBT(SHBL0(:,m),ZFBL(:,m),YSBL(:,m),m)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL


    end subroutine 

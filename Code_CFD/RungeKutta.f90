

    !四步Runge-Kutta方法
    !计算得到守恒变量的更新值，存在CZ_NS中
    subroutine RungeKutta4()
    use MODULE_CFD
    use Module_CBT
    implicit none
    real*8 flux(5)  !定义变量
    integer j,m,n,nf,kj,kkk

    !$OMP PARALLEL NUM_THREADS(JCZS)

    !变量借用,记住上一步的守恒变量
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        SHBL0(1,m) = YSBL(1,m)
        SHBL0(2:4,m) = YSBL(1,m)*YSBL(2:4,m)
        SHBL0(5,m) = YSBL(5,m)/(GAMMA_NS-1)+YSBL(1,m)*(.yspfh. YSBL(2:4,m))/2
    enddo
    !$OMP END DO


    !第一步
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        do kj = 1,5
            CZ_NS(kj,m) = CZ_NS(kj,m)/DDSJBC(m)/4.
        enddo
    enddo
    !$OMP END DO

    !更新流场参数
    !$OMP DO PRIVATE(flux)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        flux(:) = SHBL0(:,m)+CZ_NS(:,m)
        YSBL(1,m) = flux(1)
        YSBL(2:4,m) = flux(2:4)/flux(1)
        YSBL(5,m) = (GAMMA_NS-1.)*(flux(5)-YSBL(1,m)*(.yspfh. YSBL(2:4,m))/2)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
    
    !!zcx for debug 
    !write(*,*)"龙格库塔第一步！！！！！！！！！！！！！！！！！！！！"
    !write(*,*)

    !第二步
    call Reconstruction()   !进行面上值的插值重构，计算当地时间步长DDSJBC和面上对流项和粘性项的最大特征值和ZDTZZH_MX
    call CalLocalDt()  !计算湍流模型和NS方程的当地时间步长，并获得Jacob矩阵的最大特征值

    !$OMP PARALLEL NUM_THREADS(JCZS)
    !$OMP DO PRIVATE(nf,flux)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        CZ_NS(:,m) = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            call SpaceDiscretMain(nf,flux)           !空间离散

            if(m == MLJWG(1,nf)) CZ_NS(:,m) = CZ_NS(:,m)-flux(:)
            if(m == MLJWG(2,nf)) CZ_NS(:,m) = CZ_NS(:,m)+flux(:)
        enddo


        ! 添加轴对称源项
        ! Mod by Suyd
        if(SFZDC==1) then
            call AxialSymmFlux(m,flux)
            CZ_NS(:,m) = CZ_NS(:,m) + flux(:)
            CZ_NS(3,m) = 0.d0
            
        elseif(SFZDC==2)then
            call AxialSymmFlux_Y(m,flux)
            CZ_NS(:,m) = CZ_NS(:,m) + flux(:)
            CZ_NS(4,m) = 0.d0
            
        endif


        do kj = 1,5
            CZ_NS(kj,m) = CZ_NS(kj,m)/DDSJBC(m)/3.
        enddo
    enddo
    !$OMP END DO


    !更新流场参数
    !$OMP DO PRIVATE(flux)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        flux(:) = SHBL0(:,m)+CZ_NS(:,m)
        YSBL(1,m) = flux(1)
        YSBL(2:4,m) = flux(2:4)/flux(1)
        YSBL(5,m) = (GAMMA_NS-1.)*(flux(5)-YSBL(1,m)*(.yspfh. YSBL(2:4,m))/2)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !!zcx for debug 
    !write(*,*)"龙格库塔第二步！！！！！！！！！！！！！！！！！！！！"
    !write(*,*)
    

    !第三步
    call Reconstruction()   !进行面上值的插值重构，计算当地时间步长DDSJBC和面上对流项和粘性项的最大特征值和ZDTZZH_MX
    call CalLocalDt()  !计算湍流模型和NS方程的当地时间步长，并获得Jacob矩阵的最大特征值

    !$OMP PARALLEL PRIVATE(nf,flux) NUM_THREADS(JCZS)
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        CZ_NS(:,m) = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            call SpaceDiscretMain(nf,flux)           !空间离散

            if(m == MLJWG(1,nf)) CZ_NS(:,m) = CZ_NS(:,m)-flux(:)
            if(m == MLJWG(2,nf)) CZ_NS(:,m) = CZ_NS(:,m)+flux(:)
        enddo

        ! 添加轴对称源项
        ! Mod by Suyd
        if(SFZDC==1) then
            call AxialSymmFlux(m,flux)
            CZ_NS(:,m) = CZ_NS(:,m) + flux(:)
            CZ_NS(3,m) = 0.d0

        elseif(SFZDC==2)then
            call AxialSymmFlux_Y(m,flux)
            CZ_NS(:,m) = CZ_NS(:,m) + flux(:)
            CZ_NS(4,m) = 0.d0

        endif

        do kj = 1,5
            CZ_NS(kj,m) = CZ_NS(kj,m)/DDSJBC(m)/2.
        enddo
    enddo
    !$OMP END DO

    !更新流场参数
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        flux(:) = SHBL0(:,m)+CZ_NS(:,m)
        YSBL(1,m) = flux(1)
        YSBL(2:4,m) = flux(2:4)/flux(1)
        YSBL(5,m) = (GAMMA_NS-1.)*(flux(5)-YSBL(1,m)*(.yspfh. YSBL(2:4,m))/2)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL


    !第四步
    call Reconstruction()   !进行面上值的插值重构，计算当地时间步长DDSJBC和面上对流项和粘性项的最大特征值和ZDTZZH_MX
    call CalLocalDt()  !计算湍流模型和NS方程的当地时间步长，并获得Jacob矩阵的最大特征值

    !$OMP PARALLEL PRIVATE(nf,flux) NUM_THREADS(JCZS)
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        CZ_NS(:,m) = 0.
        do j = WGSYMXH(m-1)+1,WGSYMXH(m)
            nf = WGSYM(j)
            call SpaceDiscretMain(nf,flux)           !空间离散

            if(m == MLJWG(1,nf)) CZ_NS(:,m) = CZ_NS(:,m)-flux(:)
            if(m == MLJWG(2,nf)) CZ_NS(:,m) = CZ_NS(:,m)+flux(:)
        enddo


        ! 添加轴对称源项
        ! Mod by Suyd
        if(SFZDC==1) then
            call AxialSymmFlux(m,flux)
            CZ_NS(:,m) = CZ_NS(:,m) + flux(:)
            CZ_NS(3,m) = 0.d0

        elseif(SFZDC==2)then
            call AxialSymmFlux_Y(m,flux)
            CZ_NS(:,m) = CZ_NS(:,m) + flux(:)
            CZ_NS(4,m) = 0.d0
            
        endif

        do kj = 1,5
            CZ_NS(kj,m) = CZ_NS(kj,m)/DDSJBC(m)
        enddo
    enddo
    !$OMP END DO

    !恢复上一步的原始变量值
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        YSBL(1,m) = SHBL0(1,m)
        YSBL(2:4,m) = SHBL0(2:4,m)/YSBL(1,m)
        YSBL(5,m) = (GAMMA_NS-1.)*(SHBL0(5,m)-YSBL(1,m)*(.yspfh. YSBL(2:4,m))/2)
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
    end subroutine RungeKutta4

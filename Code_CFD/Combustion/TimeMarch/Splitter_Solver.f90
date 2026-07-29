! 分裂解法--化学反应模块
! Su 于2015/03/25 修改了 函数Splitter_Solver、Chemical_Solver，重新处理了密度的不一致性
    subroutine  Splitter_Solver()
    use Module_Basic
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer i,m
    real*8 Tmp_Rho

    ! 计算NS方程&不含源项的组分方程
    call RungeKutta4_CBT_Splitter()

    ! 计算化学反应生成项
    call Chemical_Solver()

    ! #**# 注释掉下面密度不一致的处理程序 2015/03/25 #**# !
    !! 处理密度不一致
    !!$OMP PARALLEL PRIVATE(Tmp_Rho,i) NUM_THREADS(JCZS)
    !!$OMP DO
    !do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
    !    if(SFKY_WG(m) /= 0) cycle
    !    Tmp_Rho = 0.d0
    !    do i = 1,ZFGS
    !        Tmp_Rho = Tmp_Rho + ZFBL(i,m)
    !    end do
    !    if((abs(Tmp_Rho-YSBL(1,m))/Tmp_Rho)>1e-10) then   ! 密度不一致的标准：1e-10
    !        ZFBL(:,m) = ZFBL(:,m)*YSBL(1,m)/Tmp_Rho
    !    end if
    !end do
    !!$OMP END DO
    !!$OMP END PARALLEL
    ! #**# 注释掉上面密度不一致的处理程序 2015/03/25 #**# !
    
    end subroutine

    !化学反应部分的推进使用的是带量纲的量
    subroutine Chemical_Solver()
    use Module_Basic
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    integer i,j,k,m,blp_flag
    real*8 Xp(ZFGS),Xc(ZFGS),X0(ZFGS),Q(ZFGS),L(ZFGS),Q0(ZFGS),L0(ZFGS),L_bar(ZFGS),Q_bar(ZFGS)
    real*8 Rho,RhoR,T0,Tc
    real*8 Dt_Chem,Dt,dT_Inte,alpha,tmp

    !$OMP PARALLEL  NUM_THREADS(JCZS)
    !$OMP DO PRIVATE(Rho,RhoR,T0,Tc, &
    !$OMP           Xc,Xp,X0,Q0,L0,Q,L,Q_bar,L_bar,tmp,alpha, &
    !$OMP           dT,dT_Chem,dT_Inte, &
    !$OMP           i,j,k,blp_flag)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        RhoR = Vecdot(ZFBL(:,m),QTCS(:),ZFGS)
        Tc   = YSBL(5,m) / RhoR                ! 计算 T 
        Tc   = Tc * CKWD                      !计算有量纲的T
        Xc(:)   = 1e-3*ZFBL(:,m)*CKMD         !有量纲的组分密度

        ! 计算时间步长（有量纲）
        dT = WGTJ(m)/DDSJBC(m)*CKCD/CKYS

        ! 时间积分
        k = 0
        dT_Inte  = 0.d0
        do 
            k = k+1
            T0 = Tc
            X0(:) = Xc(:)
            call QL_Calc(T0,X0,Q0,L0)
            
            !计算Qss方法所需要的时间步长
            if(k==1) then                ! 上一步计算正常的时候，才计算dT_Chem
                dT_Chem = dT
                do i = 1,ZFGS
                    tmp = abs(Q0(i)-X0(i)*L0(i))
                    if(tmp>0.d0) then
                        tmp = eps_chem*X0(i)/tmp
                        dT_Chem = min(dT_Chem,tmp)
                    endif
                end do
            endif

            !Qss推进的主体部分
            do j = 1,10
                Xp(:) = Xc(:)
                call QL_Calc(T0,Xp,Q,L)
                do i = 1,ZFGS
                    L_bar(i) = 0.5d0*(L0(i)+L(i))
                    tmp = max(L_bar(i)*dT_Chem,Min_Chem)
                    tmp = 1.d0/tmp                     ! 会不会出现无穷大的情况
                    alpha = (180.d0*tmp*tmp*tmp + 60.d0*tmp*tmp + 11.d0*tmp + 1.d0)/ &
                    (360.d0*tmp*tmp*tmp + 60.d0*tmp*tmp + 12.d0*tmp + 1.d0)
                    Q_bar(i) = alpha*Q(i) + (1-alpha)*Q0(i)
                    Xc(i) = X0(i) + dT_Chem*(Q_bar(i)-X0(i)*L_bar(i))/(1+alpha*dT_Chem*L_bar(i))
                end do
                do i = 1,ZFGS           ! 判断是否收敛
                    if(abs((Xc(i)-Xp(i))/max(Xc(i),Xp(i)))>eps_chem) exit
                end do
                if(i==ZFGS+1.and.j>=2) exit
            end do
            
            ! 判断会不会出现负值，重新计算温度
            if(j==11) then
                Xc(:) = X0(:)
                Tc = T0
                dT_Chem = 1e-2*dT_Chem
            else
                tmp = 1e-3*Min_Chem*CKMD
                do i = 1,ZFGS           ! 限制组分密度
                    if(Xc(i)<tmp) Xc(i) = tmp
                end do
                call T_Calc_splitter(m,Xc,T0,Tc)   ! 重新计算温度
                dT_Inte  = dT_Inte + dT_Chem         ! 化学反应积分时间
                dT_Chem = dT_Chem * dT_ratio
                dT_Chem = min(dT_Chem,dT_max)
                if(dT_Inte>dT) exit     !跳出整个循环
            endif

        end do
        
        ! 
        ! 更新 Rhoi,T,P 2015/03/26
        ZFBL(:,m) = dble(1000)*Xc(:)/CKMD
        ZFBL(ZFGS,m) = YSBL(1,m) - sum(ZFBL(1:ZFGS-1,m))
        Tc  = Tc / CKWD
        RhoR = Vecdot(ZFBL(:,m),QTCS(:),ZFGS)
        YSBL(5,m) = RhoR*Tc
        
    end do
    !$OMP END DO
    !$OMP END PARALLEL

    end subroutine


    ! 分裂算法中的源项计算
    ! 程序中的热力学参数均为有量纲的量
    ! 暂时不考虑三体碰撞
    subroutine QL_Calc(T,ZFMD,Q,L)
    use Module_CBT
    implicit none
    real*8 Kf(FYFCGS),Kb(FYFCGS),Rf(FYFCGS),Rb(FYFCGS),tmp,tmp2,tmp_PZ,T,ZFMD(ZFGS),Q(ZFGS),L(ZFGS)
    integer i,j,pz_type

    do j = 1,FYFCGS

        Kf(j) = ArrXS(1,j,1)*(T**ArrXS(2,j,1))*exp(-ArrXS(3,j,1)/T)
        Kb(j) = ArrXS(1,j,2)*(T**ArrXS(2,j,2))*exp(-ArrXS(3,j,2)/T)

        Rf(j) = Kf(j)
        Rb(j) = Kb(j)
        do i = 1,ZFGS
            tmp = ZFMD(i)/MERZL(i)     ! 摩尔分数 mol/cm3
            if(HXDLXS(i,j,1)>0) then
                Rf(j) = Rf(j) * tmp**(HXDLXS(i,j,1))
            endif
            if(HXDLXS(i,j,2)>0) then
                Rb(j) = Rb(j) * tmp**(HXDLXS(i,j,2))
            endif
        end do 
        ! 考虑三体碰撞
        pz_type = nint(SFSTPZ(j))

        if(pz_type>0) then
            tmp_PZ = 0.D0
            do i = 1,ZFGS
                tmp_PZ = tmp_PZ + ZFPZXS(i,pz_type)*ZFMD(i)/MERZL(i)
            enddo

            Rf(j) = tmp_PZ*Rf(j)
            Rb(j) = tmp_PZ*Rb(j)
        endif  
    end do 

    Q(1:ZFGS) = 0.D0
    L(1:ZFGS) = 0.D0
    tmp2 = 0.d0
    do i = 1,ZFGS
        do j = 1,FYFCGS
            tmp = HXDLXS(i,j,2) - HXDLXS(i,j,1)
            if(tmp>0) then
                Q(i) = Q(i) + tmp*Rf(j)
                L(i) = L(i) + tmp*Rb(j)
            elseif(tmp<0) then
                Q(i) = Q(i) - tmp*Rb(j)
                L(i) = L(i) - tmp*Rf(j)
            endif
        enddo
        tmp2 = tmp2 + MERZL(i)*(Q(i) - L(i))
        Q(i) = Q(i)*MERZL(i)
        L(i) = L(i)*MERZL(i)/max(ZFMD(i),1e-3*Min_Chem*CKMD)   ! 防止出现0值
    end do

    !write(*,*) 'Check for Chemical Reaction11:',tmp2

    end subroutine


     !计算温度
     !认为内能E在化学反应计算中保持不变
     !输入m,ZFMD(有量纲),T_ini(初值，有量纲) 输出:T(计算得到的T,有量纲)
    SUBROUTINE T_Calc_splitter(m,X,T_init,T)
    use MODULE_CFD
    use Module_CBT
    use Module_Cmp
    implicit none
    real*8 U(5),ZFMD(ZFGS),X(ZFGS)
    real*8 F,DifF,Tmp_T1,T_init,T,Tmp_H,Tmp_Cp,RhoR,RhoH,RhoCp,dT,Const
    integer i,k,m
    
    ! 去量纲
    ZFMD(:) = dble(1000)*X(:)/CKMD
    T_init = T_init/CKWD
    T      = T_init
    
    ! 计算化学反应之前的内能
    RhoR   = Vecdot(ZFBL(:,m),QTCS,ZFGS)
    Tmp_T1 = YSBL(5,m) / RhoR
    RhoH = 0.d0
    do k = 1,ZFGS
        call Enthalpy_calc(k,Tmp_T1,Tmp_H)
        RhoH  = RhoH  + ZFBL(k,m)*Tmp_H
    end do
    Const  = RhoH - YSBL(5,m)
    
    ! 计算反应之后的温度
    RhoR   = Vecdot(ZFMD,QTCS,ZFGS)
    do i = 1,1000000
        RhoH  = 0.d0
        RhoCp = 0.d0
    
        do k = 1,ZFGS
            call Enthalpy_calc(k,T_init,Tmp_H)
            call Cp_calc(k,T_init,Tmp_Cp)
            RhoH  = RhoH  + ZFMD(k)*Tmp_H
            RhoCp = RhoCp + ZFMD(k)*Tmp_Cp
        end do
    
        F      =  RhoH - RhoR*T_init - Const
        DifF   = RhoCp - RhoR
        dT     = - F/DifF
        T = T_init + dT
        T_init = T
        
        if(T_init<0.d0/CKWD) then
            write(*,*) 'calculation for T Failed!!!!'
            pause
        endif
        
        if(i>100000) then
            write(*,*) 'Newton Iteration Failed!!!'
            write(*,*)F,difF,DT,T_init,T
            pause
        endif
    
        !zcx修改两种情况：1、如果距1000K较远，直接采用通用标准；2、如果距1000K较近（10e-6以内），采用较低的收敛标准
        if(dabs(T-4.0)<1e-6)then
            if(dabs(dT/T)<1e-6.or.dabs(dT)<1e-16) then
                !call zcx_for_debug(i,m)
                exit
            endif
        else
            if(abs(dT/T)<Newton_iteration_standard.or.dabs(dT)<1e-16) then
               ! call zcx_for_debug(i,m)
                exit
            endif
        endif
    
    end do
      
    ! 恢复量纲
    T = T * CKWD
    
    end subroutine
    

    !四步Runge-Kutta方法
    !计算得到守恒变量的更新值，存在CZ_NS中
    subroutine RungeKutta4_CBT_Splitter()
    use MODULE_CFD
    use Module_CBT
    implicit none
    real*8 flux_NS(5),flux_CBT(ZFGS)  !定义变量
    integer j,m,n,nf,kj,kkk
    real*8 Tmp_Cp(2),Tmp_H(2),tmp_T



    !$OMP PARALLEL NUM_THREADS(JCZS)

    !变量借用,记住上一步的守恒变量
    !$OMP DO 
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        ZFBL0(1:ZFGS,m) = ZFBL(1:ZFGS,m)
        call W2U_CBT(YSBL(1:5,m),ZFBL0(1:ZFGS,m),SHBL0(1:5,m))

    enddo
    !$OMP END DO


    !第一步************************************************************************
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle
        do kj = 1,5
            CZ_NS(kj,m) = CZ_NS(kj,m)/DDSJBC(m)/4.
        enddo
        do kj = 6,5+ZFGS
            CZ_CBT(kj-5,m) = CZ_CBT(kj-5,m)/(4.d0*DDSJBC(m))
        end do
    enddo
    !$OMP END DO

    
    !更新流场参数
    !$OMP DO PRIVATE(flux_NS)

    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle


        flux_NS(:) = SHBL0(:,m)+CZ_NS(:,m)
        !更新组分变量
        do kj = 1,ZFGS
            ZFBL(kj,m) = ZFBL0(kj,m) + CZ_CBT(kj,m)
            if(ZFBL(kj,m)<0) then
                ZFBL(kj,m) = 1e-16
                !write(*,*) 'Limit for species at',m
            endif
        enddo
        call U2W_CBT(flux_NS(1:5),ZFBL(1:ZFGS,m),YSBL(1:5,m),m)

    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !!zcx for debug 
    !write(*,*)"龙格库塔第一步！！！！！！！！！！！！！！！！！！！！"
    !write(*,*)

    !第二步************************************************************************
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
            CZ_CBT(kj-5,m) = CZ_CBT(kj-5,m)/(3.d0*DDSJBC(m))
        end do
    enddo
    !$OMP END DO

    
    !更新流场参数
    !$OMP DO PRIVATE(flux_NS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        flux_NS(:) = SHBL0(:,m)+CZ_NS(:,m)
        do kj = 1,ZFGS
            ZFBL(kj,m) = ZFBL0(kj,m) + CZ_CBT(kj,m)
            if(ZFBL(kj,m)<0) then
                ZFBL(kj,m) = 1e-16
                !write(*,*) 'Limit for species at',m
            endif
        enddo
        call U2W_CBT(flux_NS(1:5),ZFBL(1:ZFGS,m),YSBL(1:5,m),m)
        
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    !!zcx for debug 
    !write(*,*)"龙格库塔第二步！！！！！！！！！！！！！！！！！！！！"
    !write(*,*)

    !第三步************************************************************************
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
            CZ_CBT(kj-5,m) = CZ_CBT(kj-5,m)/(2.d0*DDSJBC(m))
        end do
    enddo
    !$OMP END DO
    
    !更新流场参数
    !$OMP DO PRIVATE(flux_NS)
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        flux_NS(:) = SHBL0(:,m)+CZ_NS(:,m)
        do kj = 1,ZFGS
            ZFBL(kj,m) = ZFBL0(kj,m) + CZ_CBT(kj,m)
            if(ZFBL(kj,m)<0) then
                ZFBL(kj,m) = 1e-16
                !write(*,*) 'Limit for species at',m
            endif
        enddo
        call U2W_CBT(flux_NS(1:5),ZFBL(1:ZFGS,m),YSBL(1:5,m),m)
        
    enddo
    !$OMP END DO
    !$OMP END PARALLEL
    !!zcx for debug 
    !write(*,*)"龙格库塔第三步！！！！！！！！！！！！！！！！！！！！"
    !write(*,*)
    !
    !第四步************************************************************************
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
            CZ_CBT(kj-5,m) = CZ_CBT(kj-5,m)/DDSJBC(m)
        end do
    enddo
    !$OMP END DO

    !恢复上一步的原始变量值
    !$OMP DO
    do m = WGZS(WGTSDQ-1)+1,WGZS(WGTSDQ)
        if(SFKY_WG(m) /= 0) cycle

        ZFBL(1:ZFGS,m) = ZFBL0(1:ZFGS,m)
        call U2W_CBT(SHBL0(:,m),ZFBL(:,m),YSBL(:,m),m)
        YSBL(1,m)=sum(ZFBL(1:ZFGS,m))
        
    enddo
    !$OMP END DO
    !$OMP END PARALLEL

    
    ! 更新流场变量
    call VarsUpdate()

    end subroutine 


    !计算无粘通量项 (NS&组分连续方程)
    !当前只有AUSMDP格式
    !输入为面编号nf，输出为流出该面的无粘通量flux(1-5)
    subroutine InviscidFlux_CBT(nf,flux_NS,flux_CBT)
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer, intent (in) :: nf
    real*8,allocatable:: Qf(:),QfR(:),QfL(:),flux(:) !Qf原始变量(面心)
    real*8 dS,fxsl(2:4),VgrdF(2:4),flux_NS(5),flux_CBT(ZFGS)
    integer m,n,kj

    allocate(flux(5+ZFGS),Qf(5+ZFGS),QfR(5+ZFGS),QfL(5+ZFGS))
    VgrdF(:) = 0.
    if(SSJBS > DCDDCS) call Vgrdf_Node(nf,VgrdF)

    fxsl(:) = FXSL_MX(:,nf)
    dS = .slqm. fxsl(:); fxsl(:) = fxsl(:)/dS       !单位化


    !重构面两侧的流场参数,输入XZQ和QTIDU,调用返回的是QfR和QfL
    call BiasExtapolat_CBT(nf,QfL,QfR)

    if(YFGSLX < 33 .and.YFGSLX >= 30 ) then
        call AUSM_CBT(fxsl,QfL,QfR,VgrdF,flux)  !AUSM+/AUSM+_up ...
    elseif(YFGSLX >= 33 .and.YFGSLX < 40)then
        call AUSMDV_CBT(fxsl,QfL,QfR,VgrdF,flux) 
    elseif(YFGSLX==21) then
        call VanLeer_Hanel_CBT(fxsl,QfL,QfR,VgrdF,flux)  !Vanleer
    else 
        write(*,*) 'Unfinished Definition of YFGSLX for CBT !!!'
        stop -1
    endif

    !千万别忘记乘以面积
    flux(:) = dS*flux(:)
    flux_NS(1:5) = flux(1:5)
    flux_CBT(1:ZFGS) = flux(6:5+ZFGS)

    end subroutine 


    !zcx:添加二阶格式相关
    !面心两侧迎风偏置重构,输入XZQ和QTIDU,调用返回的是QfR、QfL
    subroutine BiasExtapolat_CBT(nf,QfL,QfR)
    use MODULE_CFD
    use Module_CBT
    implicit none
    integer, intent (in) :: nf
    real*8 QfR(5+ZFGS),QfL(5+ZFGS)
    integer m,n,jn,kj,kj2,iLimit_ZFL,iLimit_ZFR
    real*8,allocatable::Qf(:)

    allocate(Qf(5+ZFGS))

    iLimit_ZFL = 0
    iLimit_ZFR = 0
    m = MLJWG(1,nf); n = MLJWG(2,nf)

    !边界面
    if(n < 0) then

        call BoundaryTreat_CBT(nf,Qf)
        QfL(:) = Qf(:); QfR(:) = Qf(:)
        return
    endif

    !嵌套网格边界处理,直接降为一阶
    if((SFKY_WG(m) /= 0) .or. (SFKY_WG(n) /= 0)) then
        QfL(1:5)        = YSBL(:,m)
        QfL(6:5+ZFGS)   = ZFBL(:,m)
        QfR(1:5)        = YSBL(:,n)        !边界上面左、右值相等
        QfR(6:5+ZFGS)   = ZFBL(:,n)
        return
    endif

    !一阶精度
    if(YFPZCG == 1) then    
        QfL(1:5)        = YSBL(:,m)
        QfL(6:5+ZFGS)   = ZFBL(:,m)
        QfR(1:5)        = YSBL(:,n)        !边界上面左、右值相等
        QfR(6:5+ZFGS)   = ZFBL(:,n)
        return
    endif

    !二阶精度
    !计算矢径与梯度的乘积Qf
    if(YFPZCG > 2) then
        do kj = 1,5
            Qf(kj)  = QTIDU(:,kj,m) .sldj. (ZB_MX(:,nf)-ZB_GX(:,m))  !矢量点积
            QfL(kj) = YSBL(kj,m)+XZQ(kj,m)*Qf(kj)                   !面心左值

            Qf(kj)  = QTIDU(:,kj,n) .sldj. (ZB_MX(:,nf)-ZB_GX(:,n))  !矢量点积
            QfR(kj) = YSBL(kj,n)+XZQ(kj,n)*Qf(kj)                   !面心右值           
        enddo



        ! 组分方程的限制器同连续方程密度项
        do kj = 6,5+ZFGS

            Qf(kj)  = STIDU(:,kj-5,m) .sldj. (ZB_MX(:,nf)-ZB_GX(:,m))  !矢量点积
            QfL(kj) = ZFBL(kj-5,m)+XZQ_CBT(kj-5,m)*Qf(kj)                     !面心左值

            Qf(kj)  = STIDU(:,kj-5,n) .sldj. (ZB_MX(:,nf)-ZB_GX(:,n))  !矢量点积
            QfR(kj) = ZFBL(kj-5,n)+XZQ_CBT(kj-5,n)*Qf(kj)                     !面心右值     

            if(QfL(kj) <=0 ) iLimit_ZFL = 1
            if(QfR(kj) <=0 ) iLimit_ZFR = 1

        enddo
        

        if(QfL(1) <= 0 .or. QfL(5) <= 0 .or. iLimit_ZFL ==1 ) then
            QfL(1:5)      = YSBL(1:5,m)
            QfL(6:5+ZFGS) = ZFBL(1:ZFGS,m)
            iLimit_RuP = iLimit_RuP + 1
        endif

        if(QfR(1) <= 0 .or. QfR(5) <= 0 .or. iLimit_ZFR ==1 ) then
            QfR(1:5) = YSBL(1:5,n)
            QfR(6:5+ZFGS) = ZFBL(1:ZFGS,n)
            iLimit_RuP = iLimit_RuP + 1
        endif
        
        !合并组分密度
        if(ZFGS>1) then
            QfL(5+ZFGS)=QfL(1)-sum(QfL(6:4+ZFGS))
            QfR(5+ZFGS)=QfR(1)-sum(QfR(6:4+ZFGS))
        endif
        

    endif
    end subroutine BiasExtapolat_CBT

